// Headless runner for Genome-Phase-Transition.
// Loads the repo's real simulation/stat code into a VM context with a seeded RNG,
// steps it without drawing, and writes per-sample metrics plus the genealogy export.
//
// usage: node analysis/run.js --seed 1 --ticks 200000 --out runs/s1 [--genealogy] [--lineageGenomes]
//        [--instrument [--profileEvery K] [--activityEvery T] [--genBin G] [--lifeEdges a,b,…]]
//        [--checkpointEvery T | --checkpointAt t1,t2]

const fs = require('fs');
const path = require('path');
const vm = require('vm');
const runStorage = require('./storage/local.js');

const args = {};
for (let i = 2; i < process.argv.length; i++) {
    const a = process.argv[i];
    if (a.startsWith('--')) {
        const next = process.argv[i + 1];
        if (next === undefined || next.startsWith('--')) args[a.slice(2)] = true;
        else { args[a.slice(2)] = next; i++; }
    }
}
const repo = path.resolve(args.repo || path.join(__dirname, '..'));
const seed = parseInt(args.seed || '1');
const ticks = parseInt(args.ticks || '50000');
const out = path.resolve(args.out || path.join(__dirname, 'runs', 's' + seed));
const overrides = args.params ? JSON.parse(args.params) : {};
fs.mkdirSync(out, {recursive: true});

const {createSim} = require('./sim.js');
const checkpoint = require('./checkpoint.js');
const instrument = !!args.instrument;
// Instrumentation options (read-only counters; they do not change the simulation):
// --genBin G groups executions by organism generation in bins of G generations (default 10);
// --lifeEdges a,b,… sets the lifespan strata for outcome comparisons (default 10,30,100,300,1000,3000).
const instrOpts = instrument ? {genBin: args.genBin ? parseInt(args.genBin) : 10,
    lifeEdges: args.lifeEdges ? String(args.lifeEdges).split(',').map(Number) : undefined} : false;
const sim = createSim({seed, params: overrides, repo, instrument: instrOpts});
const blobs = sim.blobs;
const hexca = sim.hexca, stats = sim.stats, P = sim.P;
const {N, ncond, n} = hexca;
const period = P.reportingPeriod;
const SYM = '.' + 'RGBYCM'.slice(0, n);   // '.' = no rule, else output colour

function genomeKey(i) {
    return Buffer.from(hexca.genomes.buffer, hexca.genomes.byteOffset + i * ncond, ncond).toString('latin1');
}
function genomeString(key) {
    let s = '';
    for (let c = 0; c < ncond; c++) { const v = key.charCodeAt(c); s += v === 255 ? '.' : SYM[v + 1]; }
    return s;
}

// The organism log grows by ~150 records per tick, so long runs can keep genealogy only
// for the first --historyTicks ticks. Founder (ancestorId) counts are unaffected.
const historyTicks = args.historyTicks !== undefined ? parseInt(args.historyTicks) : Infinity;
let historyCapped = false;

const samples = [];
const quietThreshold = Number(args.quietThreshold || 10);
const stableSamples = Number(args.stableSamples || 5);
let quietStreak = 0;
let stopReason = 'max-ticks';
const storedRun = runStorage.createRun(out, {gzip: !args.plainSnapshots});
// --gridEvery T saves the grid's cell colours every T ticks (rounded up to a sample) to grids.json.
// Each frame is one string, one character per cell ('.' empty, else R/G/B...), in the
// simulation's own order: index = col * rows + row, odd columns shifted down half a hex.
const gridEvery = args.gridEvery ? Math.max(period, parseInt(args.gridEvery)) : 0;
const gridFrames = [];
function gridFrame() {
    let s = '';
    for (let i = 0; i < N; i++) s += SYM[hexca.color[i] + 1];
    return {tick: hexca.tick, cells: s};
}
function saveSamples() {
    fs.writeFileSync(path.join(out, 'samples.json'), JSON.stringify({seed, ticks: hexca.tick, params: P, conditions: hexca.conditions, samples, dominantGenomes}));
    if (gridEvery) fs.writeFileSync(path.join(out, 'grids.json'), JSON.stringify({
        seed, cols: hexca.cols, rows: hexca.rows, order: 'col-major, odd columns offset half a hex down',
        symbols: SYM, frames: gridFrames}));
}
const dominantGenomes = {};   // genome string -> first tick seen as dominant
// --instrument: per-sample rule activity (instrumentation.js) to activity.jsonl.gz, and every
// --profileEvery K samples (default 10, 0 = never) each living organism's lifetime encounter
// profile to profiles.jsonl.gz. Instrumentation is read-only: the run is the same simulation.
const profileEvery = args.profileEvery !== undefined ? parseInt(args.profileEvery) : 10;
const activityPath = path.join(out, 'activity.jsonl' + (args.plainSnapshots ? '' : '.gz'));
const profilePath = path.join(out, 'profiles.jsonl' + (args.plainSnapshots ? '' : '.gz'));
// --activityEvery T: activity window length in ticks (default: the reporting period). Windows are
// independent of samples, so finer windows need no change to the simulation's reporting period.
const activityEvery = args.activityEvery ? parseInt(args.activityEvery) : period;
for (const f of [activityPath, profilePath]) if (fs.existsSync(f)) fs.unlinkSync(f);
if (instrument) for (const f of [activityPath, profilePath]) runStorage.resetFile(f);
// --checkpointEvery T / --checkpointAt t1,t2: full resumable state (checkpoint.js) for experiments.
const ckptEvery = args.checkpointEvery ? parseInt(args.checkpointEvery) : 0;
const ckptAt = new Set(String(args.checkpointAt || '').split(',').filter(Boolean).map(Number));
const checkpoints = [];
const t0 = Date.now();
for (let t = 1; t <= ticks; t++) {
    if (!historyCapped && hexca.tick >= historyTicks) {
        hexca.log.enabled = false;
        historyCapped = true;
    }
    hexca.update();
    stats.update();
    if ((ckptEvery && hexca.tick % ckptEvery === 0) || ckptAt.has(hexca.tick)) {
        fs.mkdirSync(path.join(out, 'checkpoints'), {recursive: true});
        const file = path.join('checkpoints', 'tick-' + hexca.tick + '.hxck');
        checkpoint.save(sim, path.join(out, file), {sourceRun: path.basename(out), seed});
        checkpoints.push({tick: hexca.tick, file: file.split(path.sep).join('/')});
    }
    if (instrument && hexca.tick % activityEvery === 0) {
        const rec = sim.instr.flush();
        rec.tick = hexca.tick;
        runStorage.appendJsonl(activityPath, rec, !args.plainSnapshots);
    }
    if (hexca.tick % period !== 0) continue;

    // Extra per-sample metrics the in-browser stats don't compute.
    const genomeCounts = new Map(), founderCounts = new Map();
    let alive = 0;
    for (let i = 0; i < N; i++) {
        if (hexca.color[i] === -1) continue;
        alive++;
        const k = genomeKey(i);
        genomeCounts.set(k, (genomeCounts.get(k) || 0) + 1);
        const f = hexca.ancestorId[i];
        founderCounts.set(f, (founderCounts.get(f) || 0) + 1);
    }
    const gSorted = [...genomeCounts.entries()].sort((a, b) => b[1] - a[1]);
    const genomeSnapshot = gSorted.map(([key, count]) => [genomeString(key), count]);
    const last = a => a.length ? a[a.length - 1] : null;
    const sampleBirths = last(stats.birthSeries) || 0;
    const sampleRuleDeaths = last(stats.ruleDeathSeries) || 0;
    const sampleRandomDeaths = last(stats.randomDeathSeries) || 0;
    const sampleTotalDeaths = sampleRuleDeaths + sampleRandomDeaths;
    runStorage.saveSnapshot(storedRun, {
        tick: hexca.tick, population: alive, distinctGenomes: genomeSnapshot.length,
        genomes: genomeSnapshot
    });
    if (instrument) {
        if (profileEvery > 0 && samples.length % profileEvery === profileEvery - 1) {
            // Genomes are referenced by their index in this tick's genome snapshot (not repeated).
            const gIndex = new Map(gSorted.map(([key], idx) => [key, idx]));
            const rows = sim.instr.profiles().map(([cell, pairs, off, cens]) => [hexca.organismId[cell], hexca.ancestorId[cell],
                hexca.birthTick[cell], gIndex.get(genomeKey(cell)), off, cens, pairs]);
            runStorage.appendJsonl(profilePath, {tick: hexca.tick, columns: ['organismId', 'founderId', 'birthTick', 'genomeIndex', 'offspring', 'censored', 'encounters'], rows}, !args.plainSnapshots);
        }
    }
    const fSorted = [...founderCounts.entries()].sort((a, b) => b[1] - a[1]);
    let founderSimpson = 0;
    for (const [, c] of founderCounts) founderSimpson += (c / alive) ** 2;
    let simpson = 0;
    for (const [, c] of genomeCounts) simpson += (c / alive) ** 2;
    const domStr = gSorted.length ? genomeString(gSorted[0][0]) : '';
    if (domStr && !(domStr in dominantGenomes)) dominantGenomes[domStr] = hexca.tick;

    const rs = stats.rs;

    // Nearly every cell's genome is unique, so describe the population by its consensus:
    // per condition, the most common output (from rs.P, rows of [absent, colour0..]).
    const nOut = n + 1;
    let consensus = '', agree = 0;
    const Prow = [];
    for (let c = 0; c < ncond; c++) {
        let best = 0;
        for (let o = 1; o < nOut; o++) if (rs.P[c * nOut + o] > rs.P[c * nOut + best]) best = o;
        consensus += SYM[best];
        agree += rs.P[c * nOut + best];
        for (let o = 0; o < nOut; o++) Prow.push(Math.round(rs.P[c * nOut + o] * 1000));
    }
    // Mean Hamming distance of living cells from the consensus.
    let hamSum = 0;
    for (let i = 0; i < N; i++) {
        if (hexca.color[i] === -1) continue;
        const base = i * ncond;
        for (let c = 0; c < ncond; c++) if (SYM[hexca.genomes[base + c] + 1] !== consensus[c]) hamSum++;
    }
    const enc = last(rs.encFreq);
    if (gridEvery && hexca.tick % gridEvery === 0) gridFrames.push(gridFrame());
    samples.push({
        tick: hexca.tick,
        pop: alive / N,
        colors: stats.colorSeries.map(s => last(s)),
        meanGenome: last(stats.genomeSeries),
        births: last(stats.birthSeries),
        ruleDeaths: sampleRuleDeaths,
        randomDeaths: sampleRandomDeaths,
        totalDeaths: sampleTotalDeaths,
        cluster: last(stats.clusterSeries),
        meanAge: last(stats.meanAgeSeries),
        velocity: last(rs.velocitySeries),
        pi: last(rs.piSeries),
        entropy: last(rs.entropySeries),
        fixed: last(rs.fixedSeries),
        selfLoop: last(rs.selfLoopSeries),
        transMat: rs.transMat.length ? Array.from(last(rs.transMat), v => +v.toFixed(4)) : null,
        distinctGenomes: genomeCounts.size,
        domGenomeShare: gSorted.length ? gSorted[0][1] / alive : 0,
        top5GenomeShare: gSorted.slice(0, 5).reduce((s, e) => s + e[1], 0) / (alive || 1),
        effGenomes: simpson > 0 ? 1 / simpson : 0,
        domGenomeSize: domStr ? domStr.replace(/\./g, '').length : 0,
        domGenome: domStr,
        foundersAlive: founderCounts.size,
        effFounders: founderSimpson > 0 ? 1 / founderSimpson : 0,
        topFounder: fSorted.length ? fSorted[0][0] : -1,
        topFounderShare: fSorted.length ? fSorted[0][1] / alive : 0,
        top3Founders: fSorted.slice(0, 3).map(([f, c]) => [f, +(c / alive).toFixed(4)]),
        organismsRecorded: hexca.log.length,
        consensus,
        consensusSize: consensus.replace(/\./g, '').length,
        consensusAgreement: agree / ncond,
        meanDistFromConsensus: alive ? hamSum / alive : 0,
        P: Prow,                                              // per-mille, ncond × (n+1)
        enc: enc ? Array.from(enc, v => +v.toFixed(5)) : null, // encounters per cell-tick
    });
    if (alive === 0) { stopReason = 'extinction'; console.log(`seed ${seed}: extinct at tick ${hexca.tick}`); break; }
    // Checkpoint so a stopped run still leaves data behind.
    if (samples.length % 10 === 0) saveSamples();
    // Stop only after births and all deaths stay below the threshold for several samples.
    quietStreak = sampleBirths < quietThreshold && sampleTotalDeaths < quietThreshold ? quietStreak + 1 : 0;
    if (quietStreak >= stableSamples) {
        stopReason = 'births-and-deaths-below-threshold';
        console.log(`seed ${seed}: births and deaths below ${quietThreshold} for ${stableSamples} samples; stopping at tick ${hexca.tick}`);
        break;
    }
    if (hexca.tick % (period * 20) === 0) {
        const s = samples[samples.length - 1];
        console.log(`seed ${seed} t=${hexca.tick} pop=${s.pop.toFixed(2)} genome=${s.meanGenome.toFixed(1)} distinct=${s.distinctGenomes} dom=${s.domGenomeShare.toFixed(2)} founders=${s.foundersAlive} ${((Date.now() - t0) / 1000).toFixed(0)}s`);
    }
}

// Always keep the final grid, whatever tick the run stopped on.
if (gridEvery && (!gridFrames.length || gridFrames[gridFrames.length - 1].tick !== hexca.tick)) gridFrames.push(gridFrame());
saveSamples();
runStorage.completeRun(storedRun, {
    format: 'hex-ca-run-v1', seed, ticks: hexca.tick, stopReason,
    quietThreshold, stableSamples, params: P, conditions: hexca.conditions,
    snapshotFile: storedRun.snapshotFile, sampleCount: samples.length,
    instrumented: instrument, activityFile: instrument ? path.basename(activityPath) : null,
    profileFile: instrument && profileEvery > 0 ? path.basename(profilePath) : null, profileEvery: instrument ? profileEvery : null,
    activityEvery: instrument ? activityEvery : null, instrumentation: instrument ? {genBin: sim.instr.genBin, lifeEdges: sim.instr.lifeEdges} : null,
    checkpoints, historyTicks: Number.isFinite(historyTicks) ? historyTicks : null,
    software: (() => { const crypto = require('crypto'), h = crypto.createHash('sha256');
        for (const f of require('./sim.js').SIM_FILES) h.update(fs.readFileSync(path.join(repo, f)));
        let gitCommit = null; try { gitCommit = require('child_process').execSync('git rev-parse HEAD', {cwd: repo, stdio: ['ignore', 'pipe', 'ignore']}).toString().trim(); } catch (e) { /* not a git checkout */ }
        return {analysisVersion: require('./fgea-core.js').VERSION, node: process.version, gitCommit, simulationSourceSha256: h.digest('hex')}; })(),
});

// Real genealogy export path (hexca.exportGenealogy), captured through the Blob stub.
if (args.genealogy) {
    blobs.length = 0;
    hexca.exportGenealogy();
    fs.writeFileSync(path.join(out, 'genealogy.json'), blobs[0].join(''));
}
// Lineage + genome export (hexca.exportLineageGenomes), the file lineage-explorer.html reads.
if (args.lineageGenomes) {
    blobs.length = 0;
    hexca.exportLineageGenomes(stats);
    fs.writeFileSync(path.join(out, 'lineage-genomes.hxlg'), Buffer.from(blobs[0][0]));
}
// Compact lineage table straight from the organism log (works even when the full export is huge).
const fl = new Map(), L = hexca.log;
for (let id = 0; id < L.length; id++) {
    const f = L.founder[id];
    let r = fl.get(f);
    if (!r) fl.set(f, r = {founder: f, members: 0, alive: 0, lastBirth: 0, lastDeath: 0});
    r.members++;
    if (L.death[id] === -1) r.alive++; else r.lastDeath = Math.max(r.lastDeath, L.death[id]);
    r.lastBirth = Math.max(r.lastBirth, L.birth[id]);
}
fs.writeFileSync(path.join(out, 'lineages.json'), JSON.stringify([...fl.values()]));
console.log(`seed ${seed} done: ${hexca.tick} ticks, ${hexca.log.length} organisms, ${((Date.now() - t0) / 1000).toFixed(0)}s`);
