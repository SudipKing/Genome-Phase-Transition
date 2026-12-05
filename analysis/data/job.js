// Resumable, incremental processing in chunks.
//
// A Job lives in a work directory. It runs named stages; each stage walks a range of records in
// chunks and persists, after every chunk, how far it got plus its running accumulator. If the
// process stops (crash, Ctrl-C, out-of-memory), rerunning the same command resumes each stage
// after its last completed chunk. A finished stage is reused as long as its key is unchanged.
//
// Stage key = hash(stage name, stage version, parameters that affect results, keys of the stages
// and fingerprints of the inputs it depends on). Chunk size is NOT part of the key: results must
// not depend on it (tested), so a stage can even resume with a different chunk size.
//
// Files: <work>/state/<stage>.json (status, recordsDone, key, accumulator file, output summary),
//        <work>/state/<stage>.acc-<records>.bin (accumulator snapshot), plus whatever the stage writes.
// Every state write is atomic (write to .tmp, then rename).

const fs = require('fs');
const path = require('path');
const crypto = require('crypto');

function atomicWrite(file, data) {
    const tmp = file + '.tmp-' + process.pid;
    fs.writeFileSync(tmp, data);
    fs.renameSync(tmp, file);
}
const hash = obj => crypto.createHash('sha256').update(JSON.stringify(obj)).digest('hex').slice(0, 24);

// Accumulators: an object of typed arrays (and plain JSON under `meta`) saved as one binary file.
const TYPES = {Int8Array, Uint8Array, Int16Array, Uint16Array, Int32Array, Uint32Array, Float32Array, Float64Array};
function saveAcc(file, acc) {
    const parts = [], index = [];
    let off = 0;
    for (const [k, v] of Object.entries(acc)) {
        if (k === 'meta') continue;
        const b = Buffer.from(v.buffer, v.byteOffset, v.byteLength);
        index.push({k, type: v.constructor.name, length: v.length, off}); parts.push(b); off += b.length;
        const pad = (8 - (off % 8)) % 8; if (pad) { parts.push(Buffer.alloc(pad)); off += pad; }
    }
    const head = Buffer.from(JSON.stringify({index, meta: acc.meta || null}), 'utf8'), len = Buffer.alloc(4);
    len.writeUInt32LE(head.length);
    const pre = Buffer.concat([len, head]), pad = (8 - (pre.length % 8)) % 8;
    atomicWrite(file, Buffer.concat([pre, Buffer.alloc(pad), ...parts]));
}
function loadAcc(file) {
    const buf = fs.readFileSync(file), hl = buf.readUInt32LE(0), head = JSON.parse(buf.toString('utf8', 4, 4 + hl));
    const start = 4 + hl + (8 - ((4 + hl) % 8)) % 8, acc = {meta: head.meta};
    for (const e of head.index) {
        const T = TYPES[e.type], a = new T(e.length);
        Buffer.from(a.buffer).set(buf.subarray(start + e.off, start + e.off + e.length * T.BYTES_PER_ELEMENT));
        acc[e.k] = a;
    }
    return acc;
}

class Job {
    // inputs: {name: filePath} — fingerprinted (size, mtime, sha256; the hash is cached by size+mtime).
    constructor(workDir, {monitor, inputs = {}, log = msg => process.stderr.write(msg + '\n')} = {}) {
        this.dir = workDir; this.monitor = monitor; this.log = log;
        fs.mkdirSync(path.join(workDir, 'state'), {recursive: true});
        this.fpFile = path.join(workDir, 'state', 'fingerprints.json');
        this.fpCache = fs.existsSync(this.fpFile) ? JSON.parse(fs.readFileSync(this.fpFile, 'utf8')) : {};
        this.inputs = {};
        for (const [k, f] of Object.entries(inputs)) if (f) this.inputs[k] = this.fingerprint(f);
        this.keys = {};
        this.failAfterChunks = process.env.FGEA_FAIL_AFTER_CHUNKS ? parseInt(process.env.FGEA_FAIL_AFTER_CHUNKS) : null;   // test hook
        this._chunksThisProcess = 0;
    }
    fingerprint(file) {
        const st = fs.statSync(file), id = path.resolve(file) + '|' + st.size + '|' + st.mtimeMs;
        if (this.fpCache[id]) return this.fpCache[id];
        const h = crypto.createHash('sha256'), fd = fs.openSync(file, 'r'), buf = Buffer.alloc(4 << 20);
        let pos = 0, k;
        while ((k = fs.readSync(fd, buf, 0, buf.length, pos)) > 0) { h.update(buf.subarray(0, k)); pos += k; }
        fs.closeSync(fd);
        const fp = {file: path.resolve(file), size: st.size, mtimeMs: st.mtimeMs, sha256: h.digest('hex')};
        this.fpCache[id] = fp; atomicWrite(this.fpFile, JSON.stringify(this.fpCache, null, 1));
        return fp;
    }
    statePath(name) { return path.join(this.dir, 'state', name + '.json'); }
    readState(name) { const f = this.statePath(name); return fs.existsSync(f) ? JSON.parse(fs.readFileSync(f, 'utf8')) : null; }

    // spec: {version, params, inputs: [input names], deps: [stage names], total (records),
    //        chunk (records per chunk), init() → acc, resume(recordsDone, acc) (e.g. truncate output
    //        files), runChunk(start, count, acc) (mutates acc), finish(acc) → output summary (JSON),
    //        check(output) → are the finished stage's files still intact? (optional),
    //        snapshot(acc) → what to save when acc is not itself typed arrays + meta (optional),
    //        restore(saved) → acc from a saved snapshot (optional; pairs with snapshot)}
    run(name, spec) {
        const key = hash({name, version: spec.version || 1, params: spec.params || {}, inputs: (spec.inputs || []).map(k => this.inputs[k] && this.inputs[k].sha256),
            deps: (spec.deps || []).map(d => { if (!this.keys[d]) throw new Error(`stage ${name} depends on ${d}, which has not run`); return this.keys[d]; })});
        this.keys[name] = key;
        let st = this.readState(name);
        if (st && st.key === key && st.status === 'done') {
            // spec.check(output) → false when the stage's files were deleted or damaged since: recompute.
            if (!spec.check || spec.check(st.output)) { this.log(`  [${name}] reused (inputs and settings unchanged)`); return st.output; }
            this.log(`  [${name}] finished earlier but its output files are missing or incomplete: recomputing`);
            st = null;
        }
        let acc, done = 0;
        if (st && st.key === key && st.status === 'running' && st.accFile && fs.existsSync(path.join(this.dir, 'state', st.accFile))) {
            acc = loadAcc(path.join(this.dir, 'state', st.accFile)); done = st.recordsDone;
            if (spec.restore) acc = spec.restore(acc);
            this.log(`  [${name}] resuming after ${done.toLocaleString()} of ${spec.total.toLocaleString()} records`);
        } else {
            if (st) this.log(`  [${name}] ${st.key !== key ? 'inputs or settings changed: recomputing' : 'restarting'}`);
            this._clearAcc(name); acc = spec.init ? spec.init() : {};
        }
        if (spec.resume) spec.resume(done, acc);
        const mon = this.monitor;
        if (mon) { mon.begin(name, spec.total); mon.done = done; }
        const save = recordsDone => {
            const accFile = `${name}.acc-${recordsDone}.bin`;
            saveAcc(path.join(this.dir, 'state', accFile), spec.snapshot ? spec.snapshot(acc) : acc);
            const prev = this.readState(name);
            atomicWrite(this.statePath(name), JSON.stringify({stage: name, key, status: 'running', recordsDone, total: spec.total, accFile, updated: new Date().toISOString()}));
            if (prev && prev.accFile && prev.accFile !== accFile) fs.rmSync(path.join(this.dir, 'state', prev.accFile), {force: true});
        };
        if (!st || st.key !== key || st.status !== 'running') save(done);
        while (done < spec.total) {
            const count = Math.min(spec.chunk, spec.total - done);
            spec.runChunk(done, count, acc);
            done += count;
            save(done);
            if (mon) mon.advance(count);
            this._chunksThisProcess++;
            if (this.failAfterChunks !== null && this._chunksThisProcess >= this.failAfterChunks) {
                this.log(`  [${name}] FGEA_FAIL_AFTER_CHUNKS=${this.failAfterChunks}: stopping on purpose (test of resume)`);
                process.exit(75);
            }
        }
        const output = spec.finish ? spec.finish(acc) : null;
        const prev = this.readState(name);
        let measured = null;
        if (mon) { mon.end(); const m = mon.stages[mon.stages.length - 1]; measured = {seconds: m.seconds, peakUsedMB: m.peakUsedMB, resumed: (st && st.key === key && st.recordsDone) || 0}; }
        atomicWrite(this.statePath(name), JSON.stringify({stage: name, key, status: 'done', recordsDone: done, total: spec.total, output, measured, finished: new Date().toISOString()}));
        if (prev && prev.accFile) fs.rmSync(path.join(this.dir, 'state', prev.accFile), {force: true});
        return output;
    }
    _clearAcc(name) {
        const d = path.join(this.dir, 'state');
        for (const f of fs.readdirSync(d)) if (f.startsWith(name + '.acc-')) fs.rmSync(path.join(d, f), {force: true});
    }
}

module.exports = {Job, saveAcc, loadAcc, atomicWrite, hash};
