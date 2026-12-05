#!/usr/bin/env node
// Re-measures a stored run with rule instrumentation by replaying it, and proves the replay is
// the same simulation before any of its measurements are used.
//
//   node analysis/replay.js <storedRunDir> [--out DIR] [--activityEvery T] [--genBin G]
//        [--lifeEdges a,b,…] [--profileEvery K] [--checkpointEvery T] [--fresh] [--allowConcurrent]
//
// Why this is possible: a run is fully determined by its seed, its parameters and the simulation
// source (analysis/sim.js seeds the RNG; instrumentation never draws random numbers or writes
// simulation state). Historical exports (samples.json, genome snapshots, .hxlg) do not contain
// rule executions, and executions cannot be derived from them; a replay measures them directly.
//
// Why it can be trusted: every sample of the replay is compared with the stored sample
// (population, colours, births, deaths, genome size, mean age, diversity statistics, the full
// per-condition presence table P and encounter frequencies enc), and every genome snapshot (the
// complete multiset of living genomes) is compared by hash. Any difference stops the replay and
// marks it "diverged"; its activity data is then not to be used.
//
// Memory is bounded and does not grow with run length: the genealogy log is off, activity windows
// are appended to disk as they close, and the stored snapshots are hashed while streaming.
// Every --checkpointEvery ticks (default 5000) the simulation, the instrumentation counters and
// the progress are saved; rerunning the same command resumes from the last checkpoint and gives
// byte-identical output. A finished replay with the same inputs and settings is reused.
//
// Writes to <out> (default <storedRunDir>-replay): activity.jsonl.gz, profiles.jsonl.gz (every
// --profileEvery samples, default 10; 0 = none), genome-index.jsonl.gz (the genome list each
// profile row's genomeIndex refers to), samples.json and run.json (copies of the stored run's, so
// the directory loads like an instrumented run), replay.json (verification, timing, memory).

const fs = require('fs');
const path = require('path');
const crypto = require('crypto');
const {createSim, SIM_FILES} = require('./sim.js');
const checkpoint = require('./checkpoint.js');
const storage = require('./storage/local.js');
const {readJsonlStream} = require('./data/streams.js');
const {acquireHeavyLock} = require('./data/resources.js');
const {saveAcc, loadAcc} = require('./data/job.js');

const REPLAY_FORMAT = 'fgea-replay-v1';
const COMPARED = ['pop', 'colors', 'meanGenome', 'births', 'ruleDeaths', 'randomDeaths', 'totalDeaths', 'meanAge',
    'pi', 'entropy', 'fixed', 'selfLoop', 'distinctGenomes', 'P', 'enc'];

function parseArgs(argv) {
    const a = {_: []};
    for (let i = 0; i < argv.length; i++) {
        const s = argv[i];
        if (s.startsWith('--')) { const k = s.slice(2), nx = argv[i + 1]; if (nx === undefined || nx.startsWith('--')) a[k] = true; else { a[k] = nx; i++; } }
        else a._.push(s);
    }
    return a;
}
const sha256File = f => crypto.createHash('sha256').update(fs.readFileSync(f)).digest('hex');
const sha1 = s => crypto.createHash('sha1').update(s).digest('hex');
const atomicWrite = (f, d) => { const t = f + '.tmp-' + process.pid; fs.writeFileSync(t, d); fs.renameSync(t, f); };

async function replay(storedDir, a = {}) {
    storedDir = path.resolve(storedDir);
    const out = path.resolve(a.out || storedDir.replace(/[\\/]+$/, '') + '-replay');
    const runMeta = JSON.parse(fs.readFileSync(path.join(storedDir, 'run.json'), 'utf8'));
    const stored = JSON.parse(fs.readFileSync(path.join(storedDir, 'samples.json'), 'utf8'));
    const snapFile = path.join(storedDir, runMeta.snapshotFile || 'genome-snapshots.jsonl.gz');
    const log = a.quiet ? () => {} : m => process.stderr.write(m + '\n');

    const opts = {
        activityEvery: parseInt(a.activityEvery || runMeta.params.reportingPeriod),
        genBin: parseInt(a.genBin || 10),
        lifeEdges: a.lifeEdges ? String(a.lifeEdges).split(',').map(Number) : [10, 30, 100, 300, 1000, 3000],
        profileEvery: a.profileEvery !== undefined ? parseInt(a.profileEvery) : 10,
    };
    const ckptEvery = parseInt(a.checkpointEvery || 5000);
    const srcHash = (() => { const h = crypto.createHash('sha256'); for (const f of SIM_FILES) h.update(fs.readFileSync(path.join(__dirname, '..', f))); return h.digest('hex'); })();
    const inputs = {runJson: sha256File(path.join(storedDir, 'run.json')), samples: sha256File(path.join(storedDir, 'samples.json')),
        snapshots: fs.existsSync(snapFile) ? sha256File(snapFile) : null};
    const key = sha1(JSON.stringify({REPLAY_FORMAT, inputs, opts, srcHash}));

    fs.mkdirSync(out, {recursive: true});
    const reportFile = path.join(out, 'replay.json'), stateFile = path.join(out, 'replay-state.json');
    if (fs.existsSync(reportFile)) {
        const prev = JSON.parse(fs.readFileSync(reportFile, 'utf8'));
        if (prev.key === key && prev.status === 'verified') { log(`  replay reused (inputs, settings and simulation source unchanged): ${out}`); return prev; }
    }
    let state = fs.existsSync(stateFile) ? JSON.parse(fs.readFileSync(stateFile, 'utf8')) : null;
    if (state && state.key !== key) {
        if (!a.fresh) throw new Error(`${out} holds a replay with other inputs or settings; pass --fresh to discard it, or choose another --out`);
        state = null;
    }
    if (a.fresh) state = null;

    const release = acquireHeavyLock('replay ' + storedDir, {allowConcurrent: !!a.allowConcurrent});
    const t0 = Date.now();
    // Peak heap includes garbage not yet collected. With node --expose-gc and FGEA_MEASURE_RETAINED=1
    // the heap is also measured right after a full collection at every sample: memory actually retained.
    let peakRss = 0, peakHeap = 0, peakRetained = 0;
    const measureRetained = !!(process.env.FGEA_MEASURE_RETAINED && global.gc);
    const sampleMem = (atSample) => {
        const m = process.memoryUsage(); peakRss = Math.max(peakRss, m.rss); peakHeap = Math.max(peakHeap, m.heapUsed);
        if (atSample && measureRetained) { global.gc(); peakRetained = Math.max(peakRetained, process.memoryUsage().heapUsed); }
    };

    // 1. Hash the stored genome snapshots while streaming (one row in memory at a time).
    const storedSnap = new Map();
    if (fs.existsSync(snapFile)) for await (const row of readJsonlStream(snapFile)) { storedSnap.set(row.tick, sha1(JSON.stringify(row.genomes))); sampleMem(); }
    const storedByTick = new Map(stored.samples.map(s => [s.tick, s]));

    // 2. Build the simulation exactly as run.js did, and check the parameters agree.
    const sim = createSim({seed: runMeta.seed, params: runMeta.params, instrument: {genBin: opts.genBin, lifeEdges: opts.lifeEdges}});
    const {hexca, stats, P} = sim, {N, ncond, n} = hexca, instr = sim.instr;
    for (const k of Object.keys(runMeta.params)) if (JSON.stringify(P[k]) !== JSON.stringify(runMeta.params[k])) throw new Error(`parameter ${k} differs: stored ${runMeta.params[k]}, replay ${P[k]}`);
    if (JSON.stringify(hexca.conditions) !== JSON.stringify(runMeta.conditions)) throw new Error('condition table differs from the stored run');
    hexca.log.enabled = false;   // genealogy is not needed and would grow without bound
    const period = P.reportingPeriod, endTick = runMeta.ticks;
    if (opts.activityEvery <= 0) throw new Error('--activityEvery must be positive');

    const activityPath = path.join(out, 'activity.jsonl.gz'), profilePath = path.join(out, 'profiles.jsonl.gz'), gidxPath = path.join(out, 'genome-index.jsonl.gz');
    const ckptDir = path.join(out, 'replay-checkpoints');
    let verifiedSamples = 0, verifiedSnapshots = 0, sampleCount = 0, resumedFrom = null;
    const files = [activityPath, profilePath, gidxPath];
    if (state) {
        // Resume: restore simulation + counters, cut the output files back to the checkpoint.
        checkpoint.restore(sim, checkpoint.read(path.join(out, state.checkpoint)));
        hexca.log.enabled = false;
        instr.restore(loadAcc(path.join(out, state.instrState)));
        files.forEach((f, i) => { if (fs.existsSync(f)) fs.truncateSync(f, state.bytes[i]); else if (state.bytes[i]) throw new Error('missing ' + f); });
        ({verifiedSamples, verifiedSnapshots, sampleCount} = state);
        resumedFrom = hexca.tick;
        log(`  resuming at tick ${hexca.tick} (${verifiedSamples} samples verified so far)`);
    } else {
        for (const f of files) storage.resetFile(f);
        fs.rmSync(ckptDir, {recursive: true, force: true});
    }
    fs.mkdirSync(ckptDir, {recursive: true});

    const genomeKey = i => Buffer.from(hexca.genomes.buffer, hexca.genomes.byteOffset + i * ncond, ncond).toString('latin1');
    const SYM = '.' + 'RGBYCM'.slice(0, n);
    const genomeString = k => { let s = ''; for (let c = 0; c < ncond; c++) { const v = k.charCodeAt(c); s += v === 255 ? '.' : SYM[v + 1]; } return s; };
    const last = x => x.length ? x[x.length - 1] : null;
    const fail = (tick, what) => {
        const rep = {format: REPLAY_FORMAT, key, status: 'diverged', storedRun: storedDir, divergedAt: tick, difference: what, verifiedSamples, verifiedSnapshots,
            note: 'The replay is not the stored simulation (different source, parameters or RNG). Its activity data must not be used for this run.'};
        atomicWrite(reportFile, JSON.stringify(rep, null, 2));
        release();
        throw new Error(`replay diverged from the stored run at tick ${tick}: ${what}`);
    };
    const saveState = () => {
        const tag = 'tick-' + hexca.tick;
        checkpoint.save(sim, path.join(ckptDir, tag + '.hxck'), {sourceRun: storedDir, seed: runMeta.seed});
        saveAcc(path.join(ckptDir, tag + '.instr'), instr.state());
        const next = {key, checkpoint: path.join('replay-checkpoints', tag + '.hxck'), instrState: path.join('replay-checkpoints', tag + '.instr'),
            tick: hexca.tick, bytes: files.map(f => fs.existsSync(f) ? fs.statSync(f).size : 0), verifiedSamples, verifiedSnapshots, sampleCount};
        atomicWrite(stateFile, JSON.stringify(next));
        for (const f of fs.readdirSync(ckptDir)) if (!f.startsWith(tag + '.')) fs.rmSync(path.join(ckptDir, f), {force: true});
    };
    const failAfter = parseInt(process.env.FGEA_REPLAY_FAIL_AT || 0);   // tests: simulate a crash

    while (hexca.tick < endTick) {
        hexca.update();
        stats.update();
        const t = hexca.tick;
        if (t % opts.activityEvery === 0) { const rec = instr.flush(); rec.tick = t; storage.appendJsonl(activityPath, rec, true); }
        if (t % period === 0) {
            sampleCount++;
            const counts = new Map(); let alive = 0;
            for (let i = 0; i < N; i++) { if (hexca.color[i] === -1) continue; alive++; const k = genomeKey(i); counts.set(k, (counts.get(k) || 0) + 1); }
            const gSorted = [...counts.entries()].sort((x, y) => y[1] - x[1]);
            const genomes = gSorted.map(([k, c]) => [genomeString(k), c]);
            const rs = stats.rs, nOut = n + 1, Prow = [];
            for (let c = 0; c < ncond; c++) for (let o = 0; o < nOut; o++) Prow.push(Math.round(rs.P[c * nOut + o] * 1000));
            const enc = last(rs.encFreq);
            const rd = last(stats.ruleDeathSeries) || 0, xd = last(stats.randomDeathSeries) || 0;
            const mine = {pop: alive / N, colors: stats.colorSeries.map(s => last(s)), meanGenome: last(stats.genomeSeries), births: last(stats.birthSeries),
                ruleDeaths: rd, randomDeaths: xd, totalDeaths: rd + xd, meanAge: last(stats.meanAgeSeries), pi: last(rs.piSeries), entropy: last(rs.entropySeries),
                fixed: last(rs.fixedSeries), selfLoop: last(rs.selfLoopSeries), distinctGenomes: counts.size, P: Prow,
                enc: enc ? Array.from(enc, v => +v.toFixed(5)) : null};
            const ref = storedByTick.get(t);
            if (!ref) fail(t, 'the stored run has no sample at this tick');
            for (const k of COMPARED) if (k in ref && JSON.stringify(mine[k]) !== JSON.stringify(ref[k])) fail(t, `sample field ${k} differs`);
            verifiedSamples++;
            if (storedSnap.size) {
                if (!storedSnap.has(t)) fail(t, 'the stored run has no genome snapshot at this tick');
                if (storedSnap.get(t) !== sha1(JSON.stringify(genomes))) fail(t, 'genome snapshot differs');
                verifiedSnapshots++;
            }
            if (opts.profileEvery > 0 && sampleCount % opts.profileEvery === opts.profileEvery - 1) {
                const gIndex = new Map(gSorted.map(([k], idx) => [k, idx]));
                const rows = instr.profiles().map(([cell, pairs, off, cens]) => [hexca.organismId[cell], hexca.ancestorId[cell],
                    hexca.birthTick[cell], gIndex.get(genomeKey(cell)), off, cens, pairs]);
                storage.appendJsonl(profilePath, {tick: t, columns: ['organismId', 'founderId', 'birthTick', 'genomeIndex', 'offspring', 'censored', 'encounters'], rows}, true);
                storage.appendJsonl(gidxPath, {tick: t, population: alive, distinctGenomes: genomes.length, genomes}, true);
            }
            sampleMem(true);
        }
        if (t % ckptEvery === 0 && t < endTick) {
            saveState();
            if (failAfter && t >= failAfter) { release(); throw new Error(`FGEA_REPLAY_FAIL_AT: stopping after the checkpoint at tick ${t}`); }
        }
        if (t % (period * 20) === 0) log(`  tick ${t}/${endTick}: ${verifiedSamples} samples verified, ${((Date.now() - t0) / 1000).toFixed(0)} s, rss ${(process.memoryUsage().rss / 1048576).toFixed(0)} MB`);
    }
    if (verifiedSamples !== stored.samples.filter(s => s.tick <= endTick).length) fail(hexca.tick, `verified ${verifiedSamples} of ${stored.samples.length} stored samples`);

    // Copies that let the directory load as an instrumented run (fgea.js, the analyzer page).
    fs.copyFileSync(path.join(storedDir, 'samples.json'), path.join(out, 'samples.json'));
    const report = {format: REPLAY_FORMAT, key, status: 'verified', storedRun: storedDir, seed: runMeta.seed, ticks: endTick,
        verifiedSamples, verifiedSnapshots, comparedFields: COMPARED, settings: opts, checkpointEvery: ckptEvery,
        inputs, simulationSourceSha256: srcHash, storedSimulationSourceSha256: runMeta.software?.simulationSourceSha256 ?? null,
        resumedFrom, seconds: (Date.now() - t0) / 1000, peakRssMB: +(peakRss / 1048576).toFixed(1), peakHeapMB: +(peakHeap / 1048576).toFixed(1),
        peakRetainedHeapMB: measureRetained ? +(peakRetained / 1048576).toFixed(1) : null,
        bytes: Object.fromEntries(files.map(f => [path.basename(f), fs.existsSync(f) ? fs.statSync(f).size : 0]))};
    const meta = Object.assign({}, runMeta, {instrumented: true, activityFile: 'activity.jsonl.gz', profileFile: opts.profileEvery > 0 ? 'profiles.jsonl.gz' : null,
        profileEvery: opts.profileEvery, activityEvery: opts.activityEvery, instrumentation: {genBin: opts.genBin, lifeEdges: opts.lifeEdges},
        snapshotFile: null, profileGenomeFile: opts.profileEvery > 0 ? 'genome-index.jsonl.gz' : null,
        replayOf: storedDir, replay: {status: 'verified', verifiedSamples, verifiedSnapshots}});
    atomicWrite(path.join(out, 'run.json'), JSON.stringify(meta, null, 2));
    atomicWrite(reportFile, JSON.stringify(report, null, 2));
    fs.rmSync(ckptDir, {recursive: true, force: true}); fs.rmSync(stateFile, {force: true});
    release();
    log(`  replay verified: ${verifiedSamples} samples and ${verifiedSnapshots} genome snapshots identical; ${report.seconds.toFixed(0)} s, peak rss ${report.peakRssMB} MB → ${out}`);
    return report;
}

module.exports = {replay, COMPARED, REPLAY_FORMAT};

if (require.main === module) {
    const a = parseArgs(process.argv.slice(2));
    if (!a._[0]) { console.error('usage: node analysis/replay.js <storedRunDir> [--out DIR] [--activityEvery T] [--genBin G] [--lifeEdges a,b,…] [--profileEvery K] [--checkpointEvery T] [--fresh]'); process.exit(2); }
    replay(a._[0], a).then(r => console.log(JSON.stringify({status: r.status, verifiedSamples: r.verifiedSamples, verifiedSnapshots: r.verifiedSnapshots, seconds: r.seconds, peakRssMB: r.peakRssMB})))
        .catch(e => { console.error(e.message); process.exit(1); });
}
