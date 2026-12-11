#!/usr/bin/env node
// Phase-resolved genome comparison: batch pipeline (the analysis itself is FGEA.PG in fgea-core.js;
// the page functional-analyzer.html runs the same code, tab 8).
//
//   node analysis/phase-genomes.js analyze <runDir | file.hxlg> [options]   → <runDir>/phase-genomes.json (+ CSVs)
//   node analysis/phase-genomes.js compare <a.json> <b.json> ... [--out phase-cross.json] [--allowParamDiff]
//   (also: node analysis/fgea.js phases … and node analysis/fgea.js phases-compare …)
//
// Inputs it reuses, never modifies:
//   samples.json                  population series (phase evidence), colour shares (operational labels)
//   genome-snapshots.jsonl.gz     exact genome populations at every sample (streamed one line at a time)
//   lineage-genomes.hxlg          family tree: organism, founder, parent and ancestor ids at the checkpoints
//                                 (one streamed, resumable pass; a prepared dataset's genomes.bin is used if present)
//   <work>/aggregates/…           a prepared dataset's reconstruction (carriers by output per sample) when there are no snapshots
//   activity.jsonl.gz             execution counts per condition and output (instrumented or replayed runs)
//
// Options:
//   --ticks T1,T2,…        researcher checkpoints (nearest sample tick)       --ranges A-B,C-D   pooled tick ranges
//   --boundaries TIER      corroborated (default) | candidate | observed | none: which data-driven boundaries define phases
//   --boundaryTicks T,…    researcher-chosen phase boundaries (replaces data-driven ones)
//   --perPhase K (3)       sample ticks pooled per phase                        --perRange K (5)
//   --noTransitions        no checkpoints around boundaries                     --t N (8) cluster threshold (presence distance)
//   --source auto|genealogy|snapshots   where checkpoint populations come from (auto: genealogy if a .hxlg exists)
//   --minSupport S (0.5)   support a boundary family needs to count             --shuffles N (200) boundary-placement null
//   --out FILE --noCsv --force (recompute even if inputs and settings are unchanged)
//   --slim                 leave out the packed populations and per-sample profiles (the page then shows the
//                          stored results only and cannot re-cluster or choose other checkpoints)
//   --chunk N --memory MB --cache MB --work DIR --allowConcurrent   (as prepare.js)

const fs = require('fs');
const path = require('path');
const crypto = require('crypto');
const FGEA = require('./fgea-core.js');
const PG = FGEA.PG;
const storage = require('./storage/local.js');
const R = require('./data/resources.js');
const {HxlgReader, readJsonlStream} = require('./data/streams.js');
const {Job, saveAcc, loadAcc, atomicWrite, hash} = require('./data/job.js');
const {GenomeCodec, GenomeStore} = require('./data/genome-store.js');

function parseArgs(argv) {
    const a = {_: []};
    for (let i = 0; i < argv.length; i++) {
        const s = argv[i];
        if (s.startsWith('--')) { const k = s.slice(2), nx = argv[i + 1]; if (nx === undefined || nx.startsWith('--')) a[k] = true; else { a[k] = nx; i++; } }
        else a._.push(s);
    }
    return a;
}
function sha(file) {
    const h = crypto.createHash('sha256'), fd = fs.openSync(file, 'r'), buf = Buffer.alloc(4 << 20);
    try { let pos = 0, k; while ((k = fs.readSync(fd, buf, 0, buf.length, pos)) > 0) { h.update(buf.subarray(0, k)); pos += k; } } finally { fs.closeSync(fd); }
    return h.digest('hex');
}
const exists = f => f && fs.existsSync(f);
const TIERS = {corroborated: 'corroborated boundary', candidate: 'candidate boundary', observed: 'observed change', none: 'none'};

function resolveRun(target, a) {
    target = path.resolve(target);
    const isDir = fs.statSync(target).isDirectory(), run = {target, isDir, sources: {}};
    if (isDir) {
        run.name = a.name || path.basename(target);
        const sj = path.join(target, 'samples.json'), rj = path.join(target, 'run.json');
        if (!exists(sj)) throw new Error(target + ' has no samples.json');
        const S = JSON.parse(fs.readFileSync(sj, 'utf8'));
        run.samples = S.samples; run.params = S.params; run.conditions = S.conditions; run.seed = S.seed;
        run.meta = exists(rj) ? JSON.parse(fs.readFileSync(rj, 'utf8')) : {};
        run.sources.samples = {file: 'samples.json', sha256: sha(sj)};
        const snap = ['genome-snapshots.jsonl.gz', 'genome-snapshots.jsonl'].map(f => path.join(target, f)).find(exists);
        if (snap) { run.snapshotFile = snap; run.sources.snapshots = {file: path.basename(snap), sha256: sha(snap)}; }
        const act = ['activity.jsonl.gz', 'activity.jsonl'].map(f => path.join(target, f)).find(exists);
        if (act) { run.activityFile = act; run.sources.activity = {file: path.basename(act), sha256: sha(act)}; }
        const hx = a.hxlg ? path.resolve(a.hxlg) : path.join(target, 'lineage-genomes.hxlg');
        if (exists(hx)) { run.hxlg = hx; run.sources.hxlg = {file: path.relative(target, hx), sha256: sha(hx)}; }
        run.work = path.resolve(a.work || path.join(target, 'prepared'));
    } else {
        run.name = a.name || path.basename(target, '.hxlg'); run.hxlg = target; run.sources.hxlg = {file: path.basename(target), sha256: sha(target)};
        run.work = path.resolve(a.work || target + '.prepared');
    }
    if (run.hxlg) {
        const hx = new HxlgReader(run.hxlg); run.header = hx.header; hx.close();
        run.conditions = run.conditions || run.header.conditions; run.params = run.params || run.header.params;
        if (!run.samples && run.header.series) { run.samples = FGEA.samplesFromHxlgSeries(run.header); run.samplesFromHxlg = true; }
    }
    if (!run.conditions || !run.params) throw new Error('no condition table or parameters found');
    return run;
}

// Composition samples (exact profile per sample tick): from snapshots, streamed; else from a prepared
// dataset's reconstruction (carriers by output at each sample tick).
async function compositionSamples(run, n, ncond) {
    if (run.snapshotFile) {
        const out = [];
        for await (const line of readJsonlStream(run.snapshotFile)) {
            const pop = PG.pgFromSnapshot(line);
            out.push({tick: line.tick, N: pop.N, prof: PG.pgProfile(pop, ncond, n), genome: PG.pgGenomeStats(pop, 0)});
        }
        return {samples: out, from: 'genome snapshots (exact genome population at every sample)'};
    }
    const mf = path.join(run.work, 'manifest.json');
    if (!exists(mf)) throw new Error(`no genome snapshots and no prepared dataset at ${run.work}. Prepare the genealogy first (bounded memory, resumable):\n  node analysis/prepare.js ${run.target}`);
    const {openDataset} = require('./data/dataset.js'), ds = openDataset(run.work);
    try {
        const rec = ds.reconstruction(), out = [];
        rec.ticks.forEach((t, k) => out.push({tick: t, N: rec.live[k], prof: PG.pgProfileFromCarriers(rec.carrierOut.subarray(k * ncond * n, (k + 1) * ncond * n), rec.live[k], ncond, n)}));
        return {samples: out.filter(s => s.N > 0), from: 'prepared dataset reconstruction (carriers by output at every sample tick; no exact-genome frequencies)'};
    } finally { ds.close(); }
}

// One resumable pass over the genealogy capturing the populations at the capture ticks.
function captureFromGenealogy(run, ticks, cfg, a, log) {
    const hx = new HxlgReader(run.hxlg), H = hx.header, L = H.organisms, ncond = H.ncond, n = H.n || run.params.n;
    const mon = new R.Monitor(cfg, {quiet: !!a.quiet});
    fs.mkdirSync(path.join(run.work, 'aggregates'), {recursive: true});
    const job = new Job(run.work, {monitor: mon, log, inputs: {hxlg: run.hxlg}});
    const outFile = path.join(run.work, 'aggregates', 'phase-capture.bin');
    // A prepared dataset's packed genomes, if present, replace the delta replay (same genomes; faster).
    const mf = path.join(run.work, 'manifest.json');
    let codec = null, gstore = null;
    if (exists(mf)) { const M = JSON.parse(fs.readFileSync(mf, 'utf8')); const gf = path.join(run.work, 'genomes', 'genomes.bin');
        if (M.layers && M.layers.genomes && exists(gf) && fs.statSync(gf).size === L * new GenomeCodec(ncond, n).bytes) codec = new GenomeCodec(ncond, n); }
    const col = {};
    try {
        const out = job.run('phase-capture', {
            version: 2, inputs: ['hxlg'], params: {ticks}, total: L, chunk: cfg.chunk,
            check: o => o && exists(outFile) && fs.statSync(outFile).size === o.bytes,
            init: () => ({gs: new FGEA.GenealogyStream({ncond, n, organisms: L, exportTick: H.exportedAtTick, windowTicks: run.params.reportingPeriod || 1000, sampleTicks: [], origins: false}),
                cap: new PG.CheckpointCapture({ticks, ncond})}),
            snapshot: acc => { const g = acc.gs.state(), c = acc.cap.state(), st = {meta: {gs: g.meta, cap: c.meta}};
                for (const [k, v] of Object.entries(g)) if (k !== 'meta') st['g_' + k] = v; for (const [k, v] of Object.entries(c)) if (k !== 'meta') st['c_' + k] = v; return st; },
            restore: saved => { const g = {meta: saved.meta.gs}, c = {meta: saved.meta.cap};
                for (const [k, v] of Object.entries(saved)) { if (k.startsWith('g_')) g[k.slice(2)] = v; else if (k.startsWith('c_')) c[k.slice(2)] = v; }
                return {gs: FGEA.GenealogyStream.fromState(g), cap: PG.CheckpointCapture.fromState(c)}; },
            resume: () => { if (codec) gstore = new GenomeStore(path.join(run.work, 'genomes', 'genomes.bin'), ncond, n, {cacheBytes: 0}); },
            runChunk: (start, count, acc) => {
                const c = hx.chunk(start, count);
                if (gstore) { const B = codec.bytes, buf = gstore.store.readRange(start, count, col.gin && col.gin.length >= count * B ? col.gin : (col.gin = Buffer.alloc(count * B))), tmp = col.g || (col.g = new Int8Array(ncond));
                    c.decodeGenome = (i, G, o) => { codec.decode(buf, i * B, tmp); G.set(tmp, o); }; }
                acc.gs.onOrganism = (id, p, f, b, d, g, G, o) => acc.cap.add(id, p, f, b, d, g, G, o);
                acc.gs.add(c);
                mon.check && mon.check();
            },
            finish: acc => { saveAcc(outFile, acc.cap.state()); return {file: 'aggregates/phase-capture.bin', bytes: fs.statSync(outFile).size, ticks, peakLive: acc.cap.peakLive, genomesFrom: codec ? 'prepared genomes.bin' : 'rule changes in the .hxlg'}; },
        });
        if (gstore) gstore.close();
        const res = PG.CheckpointCapture.fromState(loadAcc(outFile)).finish();
        mon.end();
        return {...res, stage: out, usage: mon.summary()};
    } finally { hx.close(); }
}
async function snapshotPopulations(file, ticks) {
    const want = new Set(ticks), pops = new Map();
    for await (const line of readJsonlStream(file)) if (want.has(line.tick)) pops.set(line.tick, PG.pgFromSnapshot(line));
    return pops;
}
// The genealogy and the snapshots must give the same genome population at every checkpoint.
function crossCheck(gen, snap) {
    const rows = [];
    for (const [t, g] of gen) {
        const s = snap.get(t); if (!s) continue;
        const m = new Map(s.keys.map((k, u) => [k, s.counts[u]]));
        let same = g.N === s.N && g.keys.length === s.keys.length;
        if (same) g.keys.forEach((k, u) => { if (m.get(k) !== g.counts[u]) same = false; });
        rows.push({tick: t, organisms: g.N, snapshotOrganisms: s.N, identical: same});
    }
    return rows;
}

async function analyze(target, a) {
    const t0 = Date.now(), cfgR = R.loadConfig(a), log = a.quiet ? () => {} : m => process.stderr.write(m + '\n');
    const run = resolveRun(target, a), n = run.params.n, ncond = run.conditions.length;
    const out = path.resolve(a.out || (run.isDir ? path.join(run.target, 'phase-genomes.json') : run.target.replace(/\.hxlg$/i, '') + '.phase-genomes.json'));
    const source = a.source || 'auto', useGen = source === 'genealogy' || (source === 'auto' && run.hxlg);
    if (source === 'genealogy' && !run.hxlg) throw new Error('--source genealogy needs a .hxlg (run.js --lineageGenomes, or --hxlg FILE)');
    if (!useGen && !run.snapshotFile) throw new Error('no genome snapshots and no .hxlg: nothing to extract populations from');
    const list = (v, f = Number) => v && v !== true ? String(v).split(',').map(x => x.trim()).filter(Boolean).map(f) : [];
    const plan = {cpGrid: a.cpGrid ? JSON.parse(a.cpGrid) : FGEA.DEFAULT_CP_GRID, thresholdGrid: a.thresholdGrid ? JSON.parse(a.thresholdGrid) : FGEA.DEFAULT_THRESHOLD_GRID,
        minSupport: a.minSupport ? +a.minSupport : 0.5, boundaryTier: TIERS[a.boundaries || 'corroborated'] || (() => { throw new Error('--boundaries must be corroborated, candidate, observed or none'); })(),
        boundaryTicks: list(a.boundaryTicks), ticks: list(a.ticks), ranges: list(a.ranges, x => x.split('-').map(Number)),
        perPhase: a.perPhase ? parseInt(a.perPhase) : 3, perRange: a.perRange ? parseInt(a.perRange) : 5, transitions: !a.noTransitions};
    const acfg = {t: a.t ? parseInt(a.t) : 8, theta: a.theta ? +a.theta : 0.5, shuffles: a.shuffles ? parseInt(a.shuffles) : 200, seed: a.seed ? parseInt(a.seed) : 1};
    // Reuse: same inputs, same settings, same analysis version → keep the existing result.
    const key = hash({v: PG.VERSION, sources: run.sources, plan, acfg, useGen: !!useGen, slim: !!a.slim});
    if (!a.force && exists(out)) { try { const prev = JSON.parse(fs.readFileSync(out, 'utf8')); if (prev.inputsKey === key) { log(`reused ${out} (inputs and settings unchanged; --force recomputes)`); return prev; } } catch (e) { /* recompute */ } }
    const release = R.acquireHeavyLock('phase-genomes ' + run.target, {allowConcurrent: !!a.allowConcurrent});
    try {
        log(`phase-genomes ${run.target}`);
        const comp = await compositionSamples(run, n, ncond);
        log(`  composition: ${comp.samples.length} samples (${comp.from})`);
        const activity = run.activityFile ? storage.readJsonl(run.activityFile) : null;
        const gridCells = run.params.gridCols * run.params.gridRows;
        const series = run.samples ? FGEA.fixTurnover(FGEA.buildSeries(run.samples, activity), run.samples, gridCells) : null;
        const P = PG.pgPlan({series, samples: run.samples, compSamples: comp.samples, n, reportingPeriod: run.params.reportingPeriod, cfg: plan});
        const bd = P.boundaries;
        log(`  boundaries: ${bd.boundaries.map(b => `${b.tick} (${b.tier})`).join(', ') || 'none'}; phases defined by: ${bd.chosenTier} → ${bd.chosen.length + 1} segment(s)`);
        log(`  units: ${P.selection.units.length}; capture ticks: ${P.selection.captureTicks.length}`);
        let pops, captureTicks = null, notes = [], populationSource, captureInfo = null;
        if (useGen) {
            const cap = captureFromGenealogy(run, P.selection.captureTicks, cfgR, a, log);
            pops = new Map(cap.pops.map(p => [p.tick, p])); captureTicks = cap.ticks;
            populationSource = 'genealogy (.hxlg): organisms alive at each capture tick with organism, founder, parent and ancestor ids';
            captureInfo = {stage: cap.stage, peakLiveHeld: cap.peakLive, usage: cap.usage};
            if (run.snapshotFile) {
                const snap = await snapshotPopulations(run.snapshotFile, P.selection.captureTicks), chk = crossCheck(pops, snap);
                const bad = chk.filter(r => !r.identical);
                notes.push(`Cross-check: the genealogy and the genome snapshots give ${bad.length ? 'DIFFERENT' : 'identical'} genome populations at ${chk.length} checkpoint(s)` + (bad.length ? ` (differ at ${bad.map(r => r.tick).join(', ')})` : '') + '.');
                captureInfo.crossCheck = chk;
                if (bad.length) log('  WARNING: ' + notes[notes.length - 1]);
            }
        } else {
            pops = await snapshotPopulations(run.snapshotFile, P.selection.captureTicks);
            populationSource = 'genome snapshots: unique genomes with counts at each sample tick (no organism or lineage ids)';
            notes.push('No family tree: lineage, descent and founder analyses are unavailable (run with --lineageGenomes for them).');
        }
        if (!activity) notes.push('No activity file: execution (functional) comparisons are unavailable; presence only. Old runs can be re-measured with analysis/replay.js.');
        if (run.samplesFromHxlg) notes.push('Population series from the .hxlg header (browser export).');
        const info = FGEA.conditionInfo(run.conditions, n, !!run.params.historyRules);
        const res = PG.pgAnalyze({name: run.name, meta: {seed: run.seed ?? (run.meta && run.meta.seed) ?? null, params: run.params, ticks: run.meta && run.meta.ticks, stopReason: run.meta && run.meta.stopReason, reportingPeriod: run.params.reportingPeriod},
            n, ncond, conditions: run.conditions, useHistory: !!run.params.historyRules, prior: Array.from(FGEA.initialPrior(info, run.params), v => +v.toPrecision(6)),
            series: P.series, samples: P.samples, comp: P.comp, compProfiles: P.compProfiles, boundaries: bd, selection: P.selection, pops, captureTicks, activity, reportingPeriod: run.params.reportingPeriod,
            sources: run.sources, populationSource, notes: [`Composition series from ${comp.from}.`, ...notes]}, acfg);
        res.inputsKey = key; res.plan = plan; res.capture = captureInfo;
        if (!a.slim) {
            // Everything needed to re-run the analysis in the page (other t, units, pairs, boundaries) without the raw files.
            res.populations = PG.pgPack([...pops.values()].sort((x, y) => x.tick - y.tick), ncond, n);
            res.captureTicks = captureTicks;
            res.compProfiles = P.compProfiles.map(c => ({tick: c.tick, N: c.N, prof: Array.from(c.prof)}));
            res.samplesLite = P.samples ? P.samples.map(x => ({tick: x.tick, pop: x.pop, colors: x.colors})) : null;
            res.seriesFull = P.series ? PG.roundDeep(P.series) : null;
            res.activityByTick = activity ? PG.pgActivityByTick(activity, P.selection.captureTicks, run.params.reportingPeriod, ncond, n) : null;
        }
        res.software = {analysisVersion: FGEA.VERSION, phaseGenomes: PG.VERSION, node: process.version, seconds: +((Date.now() - t0) / 1000).toFixed(1), peakRssMB: Math.round(process.memoryUsage().rss / 1048576)};
        atomicWrite(out, JSON.stringify(res));
        if (!a.noCsv) writeCsvs(res, out);
        log(`  wrote ${out} (${(fs.statSync(out).size / 1e6).toFixed(1)} MB) in ${res.software.seconds} s`);
        for (const x of res.answers) log(`  · ${x.q}\n      ${x.a}`);
        return res;
    } finally { release(); }
}
function writeCsvs(res, out) {
    const base = out.replace(/\.json$/i, '');
    const units = res.units.map(u => ({id: u.id, kind: u.kind, ticks: u.ticks.join(' '), organisms: u.N, unique: u.unique, effGenomes: u.effGenomes, topGenomeShare: u.topGenomeShare, piFine: u.piFine, piPresence: u.piPresence,
        meanRules: u.meanRules, alleleRichness: u.alleleRichness, clusters: u.clusters.clusters, largestCluster: u.clusters.largestShare, effClusters: u.clusters.effClusters,
        founders: u.lineage ? u.lineage.founders : '', effFounders: u.lineage ? u.lineage.effFounders : '', functionalDiversity: u.activity ? u.activity.functionalDiversity : ''}));
    fs.writeFileSync(base + '.units.csv', FGEA.toCSV(units));
    const m = []; res.units.forEach((a, i) => res.units.forEach((b, j) => { if (j > i) { const c = res.matrix[i][j]; m.push({a: a.id, b: b.id, betweenFine: c.betweenFine, netFine: c.netFine, differentiation: c.differentiation, geneticSimilarity: c.geneticSimilarity, profileSimilarity: c.profileSimilarity, exactJaccard: c.exactJaccard, functionalSimilarity: c.functionalSimilarity ?? ''}); } }));
    fs.writeFileSync(base + '.matrix.csv', FGEA.toCSV(m));
    fs.writeFileSync(base + '.boundaries.csv', FGEA.toCSV(res.boundaries.boundaries.map(b => ({tick: b.tick, tier: b.tier, families: b.families.join(' '), population: b.support.population ?? '', operational: b.support.operational ?? '', genetic: b.support.genetic ?? ''}))));
}

function compare(files, a) {
    const res = files.map(f => { const r = JSON.parse(fs.readFileSync(f, 'utf8')); if (r.format !== 'fgea-phase-genomes-v1') throw new Error(`${f} is not a phase-genomes result (format ${r.format})`); return r; });
    const out = PG.pgCrossRuns(res, {allowParamDiff: !!a.allowParamDiff, theta: a.theta ? +a.theta : 0.5});
    out.inputs = files.map(f => ({file: path.basename(f), sha256: sha(f)}));
    const dest = path.resolve(a.out || 'phase-cross.json');
    atomicWrite(dest, JSON.stringify(PG.roundDeep(out)));
    process.stderr.write(`wrote ${dest}\n`);
    for (const p of out.pairs) process.stderr.write(p.comparable ? `  ${p.a} vs ${p.b}: final similarity raw ${p.rawFinalSimilarity.toFixed(3)}, relabeled (${p.bestPerm}) ${p.relabeledFinalSimilarity.toFixed(3)}; net divergence ${p.finalNetDivergence.toFixed(2)}\n`
        : `  ${p.a} vs ${p.b}: not compared (parameters differ: ${p.paramDiff.map(d => d.param).join(', ')})\n`);
    return out;
}

async function main(argv) {
    const a = parseArgs(argv), cmd = a._.shift();
    if (!cmd || a.help) { console.log(fs.readFileSync(__filename, 'utf8').split('\n').slice(1, 30).map(l => l.replace(/^\/\/ ?/, '')).join('\n')); return cmd ? 0 : 1; }
    try {
        if (cmd === 'analyze') { if (!a._[0]) throw new Error('analyze needs a run directory or .hxlg'); await analyze(a._[0], a); }
        else if (cmd === 'compare') { if (a._.length < 2) throw new Error('compare needs at least two phase-genomes.json files'); compare(a._, a); }
        else throw new Error('unknown command ' + cmd + ' (analyze | compare)');
        return 0;
    } catch (e) {
        if (e instanceof R.MemoryBudgetError || R.isAllocationFailure(e)) { console.error(`\nstopped: ${e.message}. Completed chunks are saved; rerun (it resumes) with a smaller --chunk.`); return 3; }
        console.error(e.stack || e.message); return 1;
    }
}
if (require.main === module) main(process.argv.slice(2)).then(code => process.exit(code));
module.exports = {analyze, compare, main, resolveRun, compositionSamples, captureFromGenealogy, snapshotPopulations, crossCheck};
