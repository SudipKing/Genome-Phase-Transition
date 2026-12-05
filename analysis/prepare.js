#!/usr/bin/env node
// Builds a prepared dataset from a run: processing in bounded memory, separate from analysis.
//
//   node analysis/prepare.js <runDir | file.hxlg> [--work DIR] [--chunk N] [--memory MB]
//        [--cache MB] [--windowTicks N] [--quiet] [--allowConcurrent]
//
// The lineage + genomes file (.hxlg) is read in chunks of organisms (default 200 000) with
// positional reads; nothing holds the whole history. Each stage saves its progress after every
// chunk, so an interrupted run resumes where it stopped, and a finished stage is reused until its
// inputs or settings change. Results do not depend on the chunk size.
//
// Layers written to <work> (default <runDir>/prepared or <file>.prepared):
//   original    — not copied; manifest.json records each source file with size and sha256
//   organisms/  — generation.i32 (generation of every organism id) + summary in the manifest
//   genomes/    — genomes.bin: every organism's full genome, packed (see data/genome-store.js)
//   aggregates/ — inheritance.json (per-condition and per-window transmission counts, carriers alive
//                 at export) and reconstruction (carriers per condition and output at sample ticks);
//                 origins.json (allele origins, persistence, rule histories, emergence events per
//                 window: see FGEA.md "Rule origins and persistence")
// Analysis code opens it with analysis/data/dataset.js and never re-reads the raw history.

const fs = require('fs');
const path = require('path');
const {HxlgReader, RecordStore, TYPES} = require('./data/streams.js');
const {GenomeCodec, GenomeStore} = require('./data/genome-store.js');
const {Job, atomicWrite} = require('./data/job.js');
const R = require('./data/resources.js');
const FGEA = require('./fgea-core.js');

const PREPARED_FORMAT = 'fgea-prepared-v1';
const STAGE_VERSION = {organisms: 1, genomes: 1, aggregates: 1, origins: 1};
const SERIES_KEYS = ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained'];

function parseArgs(argv) {
    const a = {_: []};
    for (let i = 0; i < argv.length; i++) {
        const s = argv[i];
        if (s.startsWith('--')) { const k = s.slice(2), nx = argv[i + 1]; if (nx === undefined || nx.startsWith('--')) a[k] = true; else { a[k] = nx; i++; } }
        else a._.push(s);
    }
    return a;
}

// Finds the inputs of a run directory or a lone .hxlg and the settings that affect results.
function resolveInputs(target, args = {}) {
    target = path.resolve(target);
    const isDir = fs.statSync(target).isDirectory();
    const hxlg = isDir ? path.resolve(target, args.hxlg || 'lineage-genomes.hxlg') : target;
    if (!fs.existsSync(hxlg)) throw new Error(`no lineage + genomes file at ${hxlg} (run with --lineageGenomes, or pass --hxlg FILE)`);
    const samplesFile = isDir && fs.existsSync(path.join(target, 'samples.json')) ? path.join(target, 'samples.json') : null;
    const hx = new HxlgReader(hxlg), H = hx.header; hx.close();
    let params = H.params || null, sampleTicks = [];
    if (samplesFile) {
        // samples.json holds one record per sample; only the ticks and parameters are kept.
        const S = JSON.parse(fs.readFileSync(samplesFile, 'utf8'));
        params = S.params || params; sampleTicks = S.samples.map(s => s.tick);
    } else if (H.series) sampleTicks = H.series.population.map((_, i) => (i + 1) * H.series.reportingPeriod);
    sampleTicks = sampleTicks.filter(t => t <= H.exportedAtTick);
    const windowTicks = parseInt(args.windowTicks || (params && params.reportingPeriod) || 1000);
    const work = path.resolve(args.work || (isDir ? path.join(target, 'prepared') : target + '.prepared'));
    return {target, isDir, hxlg, samplesFile, header: H, params, sampleTicks, windowTicks, work,
        ncond: H.ncond, n: H.n || (params && params.n), exportTick: H.exportedAtTick, organisms: H.organisms};
}

function prepare(target, args = {}) {
    const cfg = R.loadConfig(args), inp = resolveInputs(target, {...args, work: args.work || cfg.work});
    const {ncond, n, exportTick: T, organisms: L, windowTicks: W, sampleTicks: ST} = inp;
    if (!n) throw new Error('number of colours (n) not found in the inputs');
    const release = R.acquireHeavyLock('prepare ' + inp.target, {allowConcurrent: !!args.allowConcurrent});
    const mon = new R.Monitor(cfg, {quiet: !!args.quiet});
    const log = args.quiet ? () => {} : m => process.stderr.write(m + '\n');
    for (const d of ['organisms', 'genomes', 'aggregates']) fs.mkdirSync(path.join(inp.work, d), {recursive: true});
    log(`prepare ${inp.target}\n  → ${inp.work}\n  ${L.toLocaleString()} organisms, ${ncond} conditions, n=${n}, export tick ${T}; chunk ${cfg.chunk.toLocaleString()}, memory target ${cfg.memoryMB} MB, cache ${cfg.cacheMB} MB`);
    const job = new Job(inp.work, {monitor: mon, log, inputs: {hxlg: inp.hxlg, samples: inp.samplesFile}});
    const hx = new HxlgReader(inp.hxlg);
    const cacheBytes = cfg.cacheMB << 20;
    const genFile = path.join(inp.work, 'organisms', 'generation.i32');
    const genomeFile = path.join(inp.work, 'genomes', 'genomes.bin');
    const codec = new GenomeCodec(ncond, n), B = codec.bytes;
    const alive = (birth, death) => birth < T && (death < 0 || death >= T);
    const sizeIs = (f, bytes) => fs.existsSync(f) && fs.statSync(f).size === bytes;
    // Reusable column buffers for one chunk.
    const col = {};
    const read = (name, start, count) => hx.read(name, start, count, col[name] && col[name].length >= count ? col[name] : (col[name] = new TYPES[hx.sections[name].type](count)));

    try {
        // ── organisms: generation of each organism (parents always precede children)
        let gen = null;
        const orgOut = job.run('organisms', {
            version: STAGE_VERSION.organisms, inputs: ['hxlg'], params: {exportTick: T}, total: L, chunk: cfg.chunk,
            check: () => sizeIs(genFile, L * 4),
            init: () => ({stats: new Float64Array(4)}),   // edges, alive at export, max generation, founders
            resume: done => { gen = new RecordStore(genFile, 4, {cacheBytes: Math.min(cacheBytes, 16 << 20)}); gen.truncate(done); },
            runChunk: (start, count, acc) => {
                const parent = read('parent', start, count), birth = read('birth', start, count), death = read('death', start, count);
                const g = col.gen && col.gen.length >= count ? col.gen : (col.gen = new Int32Array(count));
                const s = acc.stats;
                for (let i = 0; i < count; i++) {
                    const p = parent[i];
                    if (p < 0) { g[i] = 0; s[3]++; }
                    else { g[i] = 1 + (p >= start ? g[p - start] : gen.get(p).readInt32LE(0)); s[0]++; }
                    if (g[i] > s[2]) s[2] = g[i];
                    if (alive(birth[i], death[i])) s[1]++;
                }
                gen.append(Buffer.from(g.buffer, 0, count * 4));
            },
            finish: acc => ({edges: acc.stats[0], aliveAtExport: acc.stats[1], maxGeneration: acc.stats[2], founders: acc.stats[3], file: 'organisms/generation.i32'}),
        });
        if (gen) gen.close();

        // ── genomes: every organism's genome = parent's genome + its deltas, packed
        let gs = null;
        const genomeOut = job.run('genomes', {
            version: STAGE_VERSION.genomes, inputs: ['hxlg'], params: {bits: codec.bits}, total: L, chunk: cfg.chunk,
            check: () => sizeIs(genomeFile, L * B),
            resume: done => { gs = new RecordStore(genomeFile, B, {cacheBytes}); gs.truncate(done); },
            runChunk: (start, count) => {
                const c = hx.chunk(start, count);
                const out = col.gout && col.gout.length >= count * B ? col.gout : (col.gout = Buffer.alloc(count * B));
                for (let i = 0; i < count; i++) {
                    const p = c.parent[i], o = i * B;
                    if (p < 0) out.fill(0, o, o + B);
                    else if (p >= start) out.copy(out, o, (p - start) * B, (p - start + 1) * B);
                    else gs.get(p).copy(out, o);
                    for (let d = c.deltaStart[i] - c.deltaBase, e = c.deltaStart[i + 1] - c.deltaBase; d < e; d++) codec.set(out, o, c.deltaCond[d], c.deltaVal[d]);
                }
                gs.append(out.subarray(0, count * B));
            },
            finish: () => ({file: 'genomes/genomes.bin', bits: codec.bits, recordBytes: B, cacheHits: gs.hits, cacheMisses: gs.misses}),
        });
        if (gs) gs.close();

        // ── aggregates: inheritance per condition and window, carriers alive at export, and the
        //    carriers per condition and output at each sample tick (organisms alive at tick t:
        //    birth < t and (death < 0 or death ≥ t), as in run.js snapshots and FGEA).
        const nWin = Math.floor(T / W) + 1, nS = ST.length;
        const firstAbove = x => { let lo = 0, hi = nS; while (lo < hi) { const m = (lo + hi) >> 1; if (ST[m] > x) hi = m; else lo = m + 1; } return lo; };
        let store = null;
        const aggOut = job.run('aggregates', {
            version: STAGE_VERSION.aggregates, deps: ['genomes'], inputs: ['hxlg', 'samples'], params: {windowTicks: W, exportTick: T, sampleTicks: ST}, total: L, chunk: cfg.chunk,
            check: o => o && sizeIs(path.join(inp.work, o.inheritanceFile), o.inheritanceBytes) && sizeIs(path.join(inp.work, o.carrierOutFile), nS * ncond * n * 4),
            init: () => {
                const acc = {carriersAlive: new Float64Array(ncond), aliveByOut: new Float64Array(ncond * n),
                    live: new Int32Array(nS + 1), dOut: new Int32Array((nS + 1) * ncond * n)};
                for (const k of SERIES_KEYS) acc[k] = new Float64Array(nWin * ncond);
                return acc;
            },
            resume: () => { store = new GenomeStore(genomeFile, ncond, n, {cacheBytes}); },
            runChunk: (start, count, acc) => {
                const parent = read('parent', start, count), birth = read('birth', start, count), death = read('death', start, count);
                const buf = store.store.readRange(start, count, col.gin && col.gin.length >= count * B ? col.gin : (col.gin = Buffer.alloc(count * B)));
                const g = col.g || (col.g = new Int8Array(ncond)), pg = col.pg || (col.pg = new Int8Array(ncond));
                const {transmissions: tr, unchanged: un, outputChanged: oc, lost: lo, gained: ga, carriersAlive, aliveByOut, live, dOut} = acc;
                for (let i = 0; i < count; i++) {
                    codec.decode(buf, i * B, g);
                    const p = parent[i];
                    if (p >= 0) {
                        if (p >= start) codec.decode(buf, (p - start) * B, pg); else store.genome(p, pg);
                        const w0 = Math.min(nWin - 1, Math.floor(birth[i] / W)) * ncond;
                        for (let c = 0; c < ncond; c++) {
                            const pv = pg[c], v = g[c], w = w0 + c;
                            if (pv !== -1) { tr[w]++; if (v === pv) un[w]++; else if (v === -1) lo[w]++; else oc[w]++; }
                            else if (v !== -1) ga[w]++;
                        }
                    }
                    if (alive(birth[i], death[i])) for (let c = 0; c < ncond; c++) { const v = g[c]; if (v !== -1) { carriersAlive[c]++; aliveByOut[c * n + v]++; } }
                    if (nS) {
                        const s0 = firstAbove(birth[i]), s1 = death[i] < 0 ? nS : firstAbove(death[i]);
                        if (s1 > s0) {
                            live[s0]++; live[s1]--;
                            const a = s0 * ncond * n, b = s1 * ncond * n;
                            for (let c = 0; c < ncond; c++) { const v = g[c]; if (v !== -1) { dOut[a + c * n + v]++; dOut[b + c * n + v]--; } }
                        }
                    }
                }
            },
            finish: acc => {
                const edges = orgOut.edges, div = (a, b) => b > 0 ? a / b : null;
                const rows = [];
                for (let c = 0; c < ncond; c++) {
                    const t = {};
                    for (const k of SERIES_KEYS) { let s = 0; for (let w = 0; w < nWin; w++) s += acc[k][w * ncond + c]; t[k] = s; }
                    rows.push({c, ...t, unchangedRate: div(t.unchanged, t.transmissions), lossRate: div(t.lost, t.transmissions), gainRate: div(t.gained, edges - t.transmissions),
                        carriersAlive: acc.carriersAlive[c], aliveCarriersByOutput: Array.from(acc.aliveByOut.subarray(c * n, c * n + n))});
                }
                // Reconstruction: running sums over sample ticks.
                const live = [], carriers = new Int32Array(nS * ncond), carrierOut = new Int32Array(nS * ncond * n), run = new Int32Array(ncond * n);
                for (let k = 0, l = 0; k < nS; k++) {
                    l += acc.live[k]; live.push(l);
                    for (let j = 0; j < ncond * n; j++) { run[j] += acc.dOut[k * ncond * n + j]; carrierOut[k * ncond * n + j] = run[j]; }
                    for (let c = 0; c < ncond; c++) { let s = 0; for (let o = 0; o < n; o++) s += run[c * n + o]; carriers[k * ncond + c] = s; }
                }
                fs.writeFileSync(path.join(inp.work, 'aggregates', 'carriers.i32'), Buffer.from(carriers.buffer));
                fs.writeFileSync(path.join(inp.work, 'aggregates', 'carrier-out.i32'), Buffer.from(carrierOut.buffer));
                const inheritance = JSON.stringify({windowTicks: W, nWin, exportTick: T, edges, rows,
                    series: Object.fromEntries(SERIES_KEYS.map(k => [k, Array.from(acc[k])])),
                    reconstruction: {ticks: ST, live, carriersFile: 'aggregates/carriers.i32', carrierOutFile: 'aggregates/carrier-out.i32', layout: 'Int32, [sample][condition] and [sample][condition][output]'}});
                atomicWrite(path.join(inp.work, 'aggregates', 'inheritance.json'), inheritance);
                return {inheritanceFile: 'aggregates/inheritance.json', inheritanceBytes: Buffer.byteLength(inheritance), carrierOutFile: 'aggregates/carrier-out.i32', nWin, samples: nS};
            },
        });
        if (store) store.close();

        // ── origins: where each allele was set (mutation or founder), how far and how long it was
        //    carried, rule histories and emergence events. A GenealogyStream holds only the organisms
        //    alive at the current birth and the origins they carry; its state is the checkpoint.
        //    Genomes come from genomes.bin (sequential reads); parents are always held by the stream.
        const originsFile = path.join(inp.work, 'aggregates', 'origins.json');
        let gstore = null;
        const originsOut = job.run('origins', {
            version: STAGE_VERSION.origins, deps: ['genomes'], inputs: ['hxlg', 'samples'], params: {windowTicks: W, exportTick: T, sampleTicks: ST}, total: L, chunk: cfg.chunk,
            check: o => o && sizeIs(originsFile, o.bytes),
            init: () => ({stream: new FGEA.GenealogyStream({ncond, n, organisms: L, exportTick: T, windowTicks: W, sampleTicks: ST, origins: true})}),
            snapshot: acc => acc.stream.state(),
            restore: saved => ({stream: FGEA.GenealogyStream.fromState(saved)}),
            resume: () => { gstore = new GenomeStore(genomeFile, ncond, n, {cacheBytes: 0}); },
            runChunk: (start, count, acc) => {
                const c = {start, count, parent: read('parent', start, count), founder: read('founder', start, count), birth: read('birth', start, count), death: read('death', start, count)};
                const buf = gstore.store.readRange(start, count, col.gin && col.gin.length >= count * B ? col.gin : (col.gin = Buffer.alloc(count * B)));
                const tmp = col.g || (col.g = new Int8Array(ncond));
                c.decodeGenome = (i, G, o) => { codec.decode(buf, i * B, tmp); G.set(tmp, o); };
                acc.stream.add(c);
            },
            finish: acc => {
                const r = acc.stream.finish();
                const KEYS = ['origins', 'founderOrigins', 'mutationOrigins', 'originsExtinct', 'originsAlive', 'maxSpread', 'persistenceMedian', 'persistenceMean',
                    'alleleAgeGenerations', 'alleleAgeTicks', 'aliveOriginsByOutput', 'aliveFoundersByOutput', 'aliveMutationOriginsByOutput', 'lineagesByOutput',
                    'mutationLineagesByOutput', 'convergent', 'convergentAcrossFounders'];
                const json = JSON.stringify({windowTicks: W, nWin, exportTick: T, minConvergentCarriers: r.minConvergentCarriers,
                    rows: r.rows.map(row => Object.fromEntries([['c', row.c], ...KEYS.map(k => [k, row[k]])])), ...r.origins});
                atomicWrite(originsFile, json);
                return {file: 'aggregates/origins.json', bytes: Buffer.byteLength(json), rules: r.origins.rules.length,
                    peakOrganismsHeld: r.peakSlots, peakOriginsHeld: r.peakOrigins, peakLineages: r.peakLineages};
            },
        });
        if (gstore) gstore.close();

        const usage = mon.summary();
        const manifest = {
            format: PREPARED_FORMAT, created: new Date().toISOString(),
            source: {target: inp.target, hxlg: job.inputs.hxlg, samples: job.inputs.samples || null},
            dims: {organisms: L, ncond, n, exportTick: T, windowTicks: W, sampleTicks: ST.length, conditions: inp.header.conditions, params: inp.params},
            layers: {
                original: {note: 'not copied: the source files above, identified by sha256', hxlg: path.basename(inp.hxlg)},
                organisms: {...orgOut, columnsFromOriginal: ['parent', 'founder', 'birth', 'death']},
                genomes: genomeOut,
                aggregates: aggOut,
                origins: originsOut,
            },
            stageKeys: job.keys,
            settings: {chunk: cfg.chunk, memoryMB: cfg.memoryMB, cacheMB: cfg.cacheMB, note: 'chunk size and memory settings do not change results'},
            // Time and peak memory of each stage when it was computed (a reused stage keeps its numbers).
            measured: Object.fromEntries(['organisms', 'genomes', 'aggregates', 'origins'].map(k => [k, (job.readState(k) || {}).measured || null])),
            lastRun: usage,
        };
        atomicWrite(path.join(inp.work, 'manifest.json'), JSON.stringify(manifest, null, 1));
        log(`  done in ${usage.seconds.toFixed(1)} s; peak memory in use ${usage.peakUsedMB} MB (rss ${usage.peakRssMB} MB)`);
        return manifest;
    } finally { hx.close(); release(); }
}

if (require.main === module) {
    const a = parseArgs(process.argv.slice(2));
    if (!a._[0] || a.help) { console.log(fs.readFileSync(__filename, 'utf8').split('\n').slice(1, 20).map(l => l.replace(/^\/\/ ?/, '')).join('\n')); process.exit(a._[0] ? 0 : 1); }
    try { prepare(a._[0], a); }
    catch (e) {
        if (e instanceof R.MemoryBudgetError || R.isAllocationFailure(e)) {
            console.error(`\nstopped: ${e instanceof R.MemoryBudgetError ? e.message : 'out of memory (' + e.message + '). Completed chunks are saved; rerun with a smaller --chunk or --cache.'}`);
            process.exit(3);
        }
        console.error(e.stack || e.message); process.exit(1);
    }
}

module.exports = {prepare, resolveInputs, PREPARED_FORMAT, SERIES_KEYS};
