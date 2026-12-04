// Simulation checkpoints: the complete state needed to continue a headless run exactly.
//
// What decides the future of a run is the HexCA state (colours, genomes, energy counters,
// move-to-front lists, fired flags, ids, birth ticks), the RNG state, and the one piece of
// Stats state that draws random numbers (RuleSpaceStats._snapCountdown: every
// genomeSampleEvery-th sample shuffles the living cells). Everything else is either
// recomputed at the start of each tick (nextColor, prevColor, globalEncountered) or only
// feeds reported statistics (encounter counts, Pprev for velocity, period accumulators),
// which are saved too so samples after a resume match an uninterrupted run.
//
// The genealogy log is not saved: a resumed simulation starts with the log disabled
// (organism ids keep counting from where the run was), so checkpoints stay small.
//
// File format "hex-ca-checkpoint-v1": "HXCK" | u32 version | u32 headerBytes | header JSON |
// pad to 4 | sections (same layout as the .hxlg format).

const fs = require('fs');
const crypto = require('crypto');

const HEXCA_ARRAYS = ['color', 'ancestorId', 'organismId', 'parentId', 'birthTick', 'genomes', 'counter',
    'genomeSize', 'mtf', 'firedSelf', 'firedParent', 'encounterCount'];

function save(sim, file, meta = {}) {
    const h = sim.hexca, st = sim.stats, rs = st.rs;
    const sections = HEXCA_ARRAYS.map(name => [name, h[name].constructor.name, h[name]]);
    sections.push(['rs.Pprev', rs.Pprev.constructor.name, rs.Pprev]);
    let offset = 0;
    const metaSections = sections.map(([name, type, arr]) => {
        const s = {name, type, length: arr.length, offset};
        offset += arr.byteLength;
        offset = (offset + 3) & ~3;
        return s;
    });
    const header = Object.assign({
        format: 'hex-ca-checkpoint-v1',
        tick: h.tick, n: h.n, ncond: h.ncond, cols: h.cols, rows: h.rows, useHistory: h.useHistory, conditions: h.conditions,
        nextAncestorId: h.nextAncestorId, nextOrganismId: h.nextOrganismId,
        encounterTicks: h.encounterTicks, encounterCellTicks: h.encounterCellTicks,
        rng: sim.rng.get(),
        params: Object.assign({}, sim.P),
        stats: {
            _birthAccum: st._birthAccum, _ruleDeathAccum: st._ruleDeathAccum, _randomDeathAccum: st._randomDeathAccum,
            _periodTicks: st._periodTicks, _ageAccum: st._ageAccum, _mtfSumAccum: st._mtfSumAccum, _transAccum: st._transAccum,
            snapCountdown: rs._snapCountdown, hasPrev: rs.hasPrev,
        },
        sections: metaSections,
    }, meta);
    const headerBytes = Buffer.from(JSON.stringify(header), 'utf8');
    const start = (12 + headerBytes.length + 3) & ~3;
    const buf = Buffer.alloc(start + offset);
    buf.write('HXCK', 0, 'latin1');
    buf.writeUInt32LE(1, 4);
    buf.writeUInt32LE(headerBytes.length, 8);
    headerBytes.copy(buf, 12);
    sections.forEach(([, , arr], i) => Buffer.from(arr.buffer, arr.byteOffset, arr.byteLength).copy(buf, start + metaSections[i].offset));
    fs.writeFileSync(file, buf);
    return header;
}

function read(file) {
    const buf = fs.readFileSync(file);
    if (buf.toString('latin1', 0, 4) !== 'HXCK') throw new Error(file + ' is not a checkpoint (missing HXCK marker)');
    const headerLen = buf.readUInt32LE(8);
    const header = JSON.parse(buf.toString('utf8', 12, 12 + headerLen));
    const start = (12 + headerLen + 3) & ~3;
    const types = {Int8Array, Uint8Array, Int16Array, Int32Array, Float32Array, Float64Array};
    const ab = buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength);
    const arrays = {};
    for (const s of header.sections) arrays[s.name] = new types[s.type](ab, start + s.offset, s.length);
    const sha256 = crypto.createHash('sha256').update(buf).digest('hex');
    return {header, arrays, sha256};
}

// Puts a checkpoint's state into a freshly built sim (createSim with the checkpoint's params).
// rngState: undefined = the checkpoint's own RNG state (exact continuation); a number = reseed.
function restore(sim, ckpt, {rngState} = {}) {
    const {header, arrays} = ckpt;
    const h = sim.hexca, st = sim.stats, rs = st.rs;
    if (h.ncond !== header.ncond || h.N !== header.cols * header.rows) throw new Error('checkpoint does not match the sim (grid or rule space differ)');
    for (const name of HEXCA_ARRAYS) h[name].set(arrays[name]);
    rs.Pprev.set(arrays['rs.Pprev']);
    h.tick = header.tick;
    h.nextAncestorId = header.nextAncestorId;
    h.nextOrganismId = header.nextOrganismId;
    h.encounterTicks = header.encounterTicks;
    h.encounterCellTicks = header.encounterCellTicks;
    h.log.enabled = false;   // the genealogy before the checkpoint is not in the checkpoint
    for (const k of ['_birthAccum', '_ruleDeathAccum', '_randomDeathAccum', '_periodTicks', '_ageAccum', '_mtfSumAccum', '_transAccum']) st[k] = header.stats[k];
    rs._snapCountdown = header.stats.snapCountdown;
    rs.hasPrev = header.stats.hasPrev;
    sim.rng.set(rngState === undefined ? header.rng : rngState);
    return sim;
}

module.exports = {save, read, restore, HEXCA_ARRAYS};
