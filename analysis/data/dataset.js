// Read access to a prepared dataset (built by analysis/prepare.js). Analysis modules use this
// instead of loading the raw history: per-organism columns are streamed in chunks, genomes are
// fetched by id through a bounded cache, and the aggregates are small files read on demand.
//
//   const ds = openDataset(dir, {cacheMB});
//   ds.manifest, ds.dims                          — what the dataset holds
//   for (const c of ds.organisms({chunk})) ...    — {start, count, parent, founder, birth, death, generation}
//   ds.genome(id) → Int8Array(ncond)              — outputs, -1 = no rule
//   for (const ids of ds.aliveAt(T, {chunk})) ... — ids alive at tick T, in chunks
//   ds.inheritance()                              — per-condition / per-window inheritance counts
//   ds.reconstruction()                           — carriers per condition (and output) at sample ticks
//   ds.origins()                                  — allele origins, rule histories, emergence events (null if
//                                                   the dataset was prepared before the origins stage existed)
//   ds.close()

const fs = require('fs');
const path = require('path');
const {HxlgReader, RecordStore} = require('./streams.js');
const {GenomeStore} = require('./genome-store.js');
const R = require('./resources.js');

function openDataset(dir, opts = {}) {
    const cfg = R.loadConfig(opts);
    const mf = path.join(dir, 'manifest.json');
    if (!fs.existsSync(mf)) throw new Error(`${dir} is not a prepared dataset (no manifest.json): run node analysis/prepare.js first`);
    const manifest = JSON.parse(fs.readFileSync(mf, 'utf8'));
    if (manifest.format !== 'fgea-prepared-v1') throw new Error('unknown prepared format ' + manifest.format);
    const dims = manifest.dims, hxlgPath = manifest.source.hxlg.file;
    // The original is referenced, not copied: refuse to mix a dataset with a changed source.
    const st = fs.statSync(hxlgPath);
    if (st.size !== manifest.source.hxlg.size) throw new Error(`source ${hxlgPath} changed size since it was prepared: run prepare.js again`);
    const hx = new HxlgReader(hxlgPath);
    const gen = new RecordStore(path.join(dir, manifest.layers.organisms.file), 4, {cacheBytes: 4 << 20});
    const genomes = new GenomeStore(path.join(dir, manifest.layers.genomes.file), dims.ncond, dims.n, {cacheBytes: cfg.cacheMB << 20});
    if (genomes.records !== dims.organisms || gen.records !== dims.organisms) throw new Error('prepared dataset is incomplete: run prepare.js again (it resumes)');
    let inh = null, ori;
    const colCache = new Map(), colCacheMax = Math.max(8, Math.floor((cfg.cacheMB << 20) / 4 / ((1 << 15) * 4)));
    const ds = {
        dir, manifest, dims, cfg,
        *organisms({chunk = cfg.chunk, columns = ['parent', 'founder', 'birth', 'death', 'generation']} = {}) {
            const bufs = {};
            for (let s = 0; s < dims.organisms; s += chunk) {
                const count = Math.min(chunk, dims.organisms - s), c = {start: s, count};
                for (const k of columns) {
                    if (k === 'generation') { const b = gen.readRange(s, count, bufs.g); bufs.g = b; c.generation = new Int32Array(b.buffer, b.byteOffset, count); }
                    else c[k] = hx.read(k, s, count, bufs[k] && bufs[k].length >= count ? bufs[k] : (bufs[k] = new Int32Array(count)));
                }
                yield c;
            }
        },
        genome(id, into) { return genomes.genome(id, into); },
        // Packed genomes of a contiguous id range (for scans): {buf, bytes, decode(i, into)}.
        genomeRange(start, count, into) {
            const buf = genomes.store.readRange(start, count, into), B = genomes.codec.bytes;
            return {buf, bytes: B, decode: (i, g) => genomes.codec.decode(buf, i * B, g)};
        },
        *aliveAt(T, {chunk = cfg.chunk} = {}) {
            for (const c of ds.organisms({chunk, columns: ['birth', 'death']})) {
                const ids = [];
                for (let i = 0; i < c.count; i++) if (c.birth[i] < T && (c.death[i] < 0 || c.death[i] >= T)) ids.push(c.start + i);
                if (ids.length) yield ids;
            }
        },
        inheritance() { return inh || (inh = JSON.parse(fs.readFileSync(path.join(dir, manifest.layers.aggregates.inheritanceFile), 'utf8'))); },
        origins() {
            if (ori !== undefined) return ori;
            const o = manifest.layers.origins;
            return (ori = o && fs.existsSync(path.join(dir, o.file)) ? JSON.parse(fs.readFileSync(path.join(dir, o.file), 'utf8')) : null);
        },
        reconstruction() {
            const r = ds.inheritance().reconstruction, read = f => { const b = fs.readFileSync(path.join(dir, f)); return new Int32Array(b.buffer, b.byteOffset, b.length / 4); };
            return {ticks: r.ticks, live: r.live, carriers: read(r.carriersFile), carrierOut: read(r.carrierOutFile)};
        },
        // Value of an original column (parent, founder, birth, death) for one organism, through a
        // bounded block cache (random access without loading the column).
        value(name, id) {
            const BL = 1 << 15, b = Math.floor(id / BL), key = name + ':' + b;
            let blk = colCache.get(key);
            if (blk) { colCache.delete(key); colCache.set(key, blk); }
            else {
                blk = hx.read(name, b * BL, Math.min(BL, dims.organisms - b * BL));
                colCache.set(key, blk);
                if (colCache.size > colCacheMax) colCache.delete(colCache.keys().next().value);
            }
            return blk[id - b * BL];
        },
        // Parent, founder and birth of the given organisms and all their ancestors, as sparse
        // id-indexed objects — the shape FGEA.lineageRelation expects of a genealogy.
        lineageView(ids) {
            const parent = {}, founder = {}, birth = {};
            for (const id of ids) for (let x = id; x >= 0 && !(x in parent); x = parent[x]) {
                parent[x] = ds.value('parent', x); founder[x] = ds.value('founder', x); birth[x] = ds.value('birth', x);
            }
            parent.length = dims.organisms;
            return {parent, founder, birth};
        },
        cacheStats() { return {genomeHits: genomes.store.hits, genomeMisses: genomes.store.misses}; },
        close() { hx.close(); gen.close(); genomes.close(); },
    };
    return ds;
}

module.exports = {openDataset};
