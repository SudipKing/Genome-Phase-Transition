// Functional Genome Evolution Analyzer — batch pipeline.
//
//   node analysis/fgea.js analyze <runDir | file.hxlg> [--out bundle.json] [options]
//   node analysis/fgea.js compare <bundle.json> <bundle.json> ... [--out cross-run.json]
//
// analyze reads what the run has (see "availability" in the bundle):
//   samples.json + run.json             population, colour, genome-diversity and lineage series (every run.js run)
//   activity.jsonl.gz  (--instrument)   exposure, activation, energy, reproduction triggers, outcomes, mutation mechanisms
//   profiles.jsonl.gz  (--instrument)   per-organism lifetime encounter profiles → functional similarity
//   genome-snapshots.jsonl.gz           unique genomes per sample → genomes carrying each rule
//   lineage-genomes.hxlg (--lineageGenomes, or a browser export given directly)
//                                       inheritance, origins, persistence, lineage distance, tick reconstruction
// and writes one JSON bundle for functional-analyzer.html plus CSV tables next to it.
//
// Options: --hxlg FILE (genealogy for a run dir), --windowTicks N (evolution series bucket, default
// reportingPeriod), --sample N (organisms in the pairwise functional comparison, default 150),
// --minExposure N (default 2), --minShared N (default 3), --minAge N (default 0), --seed N (default 1),
// --profileTick T (default: last profile), --cpGrid JSON, --thresholdGrid JSON, --edges -5000,-2500,2500,5000,
// --halfWidth 1000, --nullReps N (compare), --noCsv.
// Memory: a genealogy larger than the memory target allows (--memory MB, default 768; see
// analysis/data/resources.js) is not parsed whole. Prepare it with analysis/prepare.js and pass
// --prepared [DIR]; --inMemory forces the whole-file path. One analysis runs at a time unless
// --allowConcurrent is given.

const fs = require('fs');
const path = require('path');
const crypto = require('crypto');
const FGEA = require('./fgea-core.js');
const OrganismLog = require('../organismlog.js');
const storage = require('./storage/local.js');
const R = require('./data/resources.js');
const {HxlgReader} = require('./data/streams.js');
const {openDataset} = require('./data/dataset.js');
const {resolveInputs} = require('./prepare.js');

// Rough peak memory of the in-memory genealogy path, from measurements (about 7× the .hxlg size).
const IN_MEMORY_FACTOR = 7;

function parseArgs(argv) {
    const a = {_: []};
    for (let i = 0; i < argv.length; i++) {
        const k = argv[i];
        if (!k.startsWith('--')) { a._.push(k); continue; }
        const v = argv[i + 1]; if (v === undefined || v.startsWith('--') && !/^--?\d/.test(v)) a[k.slice(2)] = true; else { a[k.slice(2)] = v; i++; }
    }
    return a;
}
// Streams the file in 4 MB pieces (never holds a large file in memory).
function sha(file) {
    const h = crypto.createHash('sha256'), fd = fs.openSync(file, 'r'), buf = Buffer.alloc(4 << 20);
    try { let pos = 0, k; while ((k = fs.readSync(fd, buf, 0, buf.length, pos)) > 0) { h.update(buf.subarray(0, k)); pos += k; } } finally { fs.closeSync(fd); }
    return h.digest('hex');
}
const round = (v, d = 6) => v === null || v === undefined || !Number.isFinite(v) ? v : +v.toPrecision(d);
const roundArr = (a, d) => Array.from(a, v => round(v, d));

// Version record: analysis version, git commit of the checkout (if any) and a hash of the simulation sources.
function softwareRecord() {
    let commit = null, dirty = null;
    try { const cp = require('child_process'); const o = {cwd: path.join(__dirname, '..'), stdio: ['ignore', 'pipe', 'ignore']};
        commit = cp.execSync('git rev-parse HEAD', o).toString().trim(); dirty = cp.execSync('git status --porcelain', o).toString().trim() !== ''; } catch (e) { /* not a git checkout */ }
    const {SIM_FILES} = require('./sim.js'), h = crypto.createHash('sha256');
    for (const f of SIM_FILES) h.update(fs.readFileSync(path.join(__dirname, '..', f)));
    return {analysisVersion: FGEA.VERSION, node: process.version, gitCommit: commit, workingTreeDirty: dirty, simulationSourceSha256: h.digest('hex')};
}

function loadRun(target, a) {
    const st = fs.statSync(target);
    const run = {sources: {}, availability: {}};
    if (st.isDirectory()) {
        run.dir = target; run.name = a.name || path.basename(target);
        const rj = path.join(target, 'run.json'), sj = path.join(target, 'samples.json');
        if (!fs.existsSync(sj)) throw new Error(target + ' has no samples.json');
        run.meta = fs.existsSync(rj) ? JSON.parse(fs.readFileSync(rj, 'utf8')) : {};
        const S = JSON.parse(fs.readFileSync(sj, 'utf8'));
        run.samples = S.samples; run.params = S.params; run.conditions = S.conditions; run.seed = S.seed;
        run.sources.samples = {file: 'samples.json', sha256: sha(sj)};
        if (fs.existsSync(rj)) run.sources.run = {file: 'run.json', sha256: sha(rj)};
        const act = path.join(target, 'activity.jsonl.gz'), actPlain = path.join(target, 'activity.jsonl');
        if (fs.existsSync(act) || fs.existsSync(actPlain)) {
            const f = fs.existsSync(act) ? act : actPlain;
            run.activity = storage.readJsonl(f); run.sources.activity = {file: path.basename(f), sha256: sha(f)};
        }
        const pro = path.join(target, 'profiles.jsonl.gz'), proPlain = path.join(target, 'profiles.jsonl');
        if (fs.existsSync(pro) || fs.existsSync(proPlain)) {
            const f = fs.existsSync(pro) ? pro : proPlain;
            run.profiles = storage.readJsonl(f); run.sources.profiles = {file: path.basename(f), sha256: sha(f)};
        }
        try { run.snapshots = storage.readSnapshots(target); { const f = path.join(target, run.meta.snapshotFile || 'genome-snapshots.jsonl.gz'); run.sources.snapshots = {file: path.basename(f), sha256: fs.existsSync(f) ? sha(f) : null}; } } catch (e) { run.snapshots = null; }
        // A replay (analysis/replay.js) keeps only the genome lists its profile rows refer to.
        if (!run.snapshots && run.meta.profileGenomeFile && fs.existsSync(path.join(target, run.meta.profileGenomeFile))) {
            const f = path.join(target, run.meta.profileGenomeFile);
            run.snapshots = storage.readJsonl(f); run.sources.snapshots = {file: path.basename(f), sha256: sha(f)};
        }
        const hx = a.hxlg ? path.resolve(a.hxlg) : path.join(target, 'lineage-genomes.hxlg');
        if (fs.existsSync(hx)) { run.hxlgPath = hx; run.sources.hxlg = {file: path.relative(target, hx), sha256: sha(hx)}; }
    } else {
        // A .hxlg on its own (e.g. a browser export): genealogy + genomes (+ the stats series if exported with them).
        run.hxlgPath = target; run.name = a.name || path.basename(target, '.hxlg');
        run.sources.hxlg = {file: path.basename(target), sha256: sha(target)};
    }
    if (run.hxlgPath) {
        // Genealogy: from a prepared dataset (bounded memory) or, for files that fit, parsed whole.
        const hx = new HxlgReader(run.hxlgPath), H = hx.header, sizeMB = hx.size / 1048576; hx.close();
        const cfg = R.loadConfig(a);
        if (a.prepared) {
            const dir = a.prepared === true ? resolveInputs(st.isDirectory() ? target : run.hxlgPath, {...a, work: cfg.work}).work : path.resolve(a.prepared);
            run.dataset = openDataset(dir, a);
            if (run.dataset.manifest.source.hxlg.sha256 !== run.sources.hxlg.sha256) throw new Error(`prepared dataset ${dir} was built from a different ${path.basename(run.hxlgPath)}: run prepare.js again`);
        } else if (sizeMB * IN_MEMORY_FACTOR > cfg.memoryMB && !a.inMemory) {
            throw new Error(`the genealogy ${run.hxlgPath} (${sizeMB.toFixed(0)} MB) needs about ${(sizeMB * IN_MEMORY_FACTOR).toFixed(0)} MB to analyse in memory, over the memory target of ${cfg.memoryMB} MB.
` +
                `  Prepare it first (bounded memory, resumable):  node analysis/prepare.js ${st.isDirectory() ? target : run.hxlgPath}
` +
                `  then analyse with:                             node analysis/fgea.js analyze ${target} --prepared
` +
                '  (or pass --inMemory to parse it whole, if the machine has the memory; --memory MB raises the target).');
        } else {
            const buf = fs.readFileSync(run.hxlgPath);
            run.log = OrganismLog.parse(buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength));
        }
        run.header = H;
        run.conditions = run.conditions || H.conditions; run.params = run.params || H.params;
        run.exportTick = H.exportedAtTick;
        if (!run.samples && H.series) {
            // Browser export: reconstruct a samples-like series from the exported stats.
            const ser = H.series, per = ser.reportingPeriod;
            run.samples = ser.population.map((p, i) => ({tick: (i + 1) * per, pop: p, colors: ser.colors.map(c => c[i]), meanGenome: ser.meanGenomeSize[i],
                births: ser.births[i], ruleDeaths: ser.ruleDeaths[i], randomDeaths: null, velocity: ser.velocity[i]}));
            run.samplesFromHxlgSeries = true;
        }
    }
    return run;
}

function analyze(target, a) {
    const run = loadRun(path.resolve(target), a);
    const n = run.params.n, useHistory = !!run.params.historyRules, conds = run.conditions, ncond = conds.length;
    const info = FGEA.conditionInfo(conds, n, useHistory), prior = FGEA.initialPrior(info, run.params);
    const cfg = {
        windowTicks: parseInt(a.windowTicks || run.params.reportingPeriod || 1000), sample: parseInt(a.sample || '150'),
        minExposure: parseInt(a.minExposure || '2'), minShared: parseInt(a.minShared || '3'), minAge: parseInt(a.minAge || '0'),
        seed: parseInt(a.seed || '1'), cpGrid: a.cpGrid ? JSON.parse(a.cpGrid) : FGEA.DEFAULT_CP_GRID,
        thresholdGrid: a.thresholdGrid ? JSON.parse(a.thresholdGrid) : FGEA.DEFAULT_THRESHOLD_GRID,
        edges: a.edges ? String(a.edges).split(',').map(Number) : null, halfWidth: a.halfWidth ? parseInt(a.halfWidth) : null,
        distanceMetrics: 'genetic: presence/output/fine Hamming; behaviour: share of jointly-observed conditions with different outputs',
    };
    const bundle = {
        format: 'fgea-bundle-v1', name: run.name,
        meta: {
            runId: run.name, seed: run.seed ?? run.header?.params?.seed ?? null, params: run.params, ticks: run.meta?.ticks ?? run.exportTick ?? null,
            stopReason: run.meta?.stopReason ?? null, instrumented: !!run.activity, sources: run.sources,
            ...(run.meta?.replay ? {replay: {...run.meta.replay, of: path.basename(String(run.meta.replayOf || ""))}} : {}),
            analysisConfig: cfg, software: softwareRecord(),
            reportingPeriod: run.params.reportingPeriod, gridCells: run.params.gridCols * run.params.gridRows,
            notes: [],
        },
        n, ncond, useHistory, conditions: conds, ruleLabels: info.map(i => i.label), prior: roundArr(prior),
        availability: {
            populationSeries: !!run.samples, activation: !!run.activity, outcomes: !!run.activity, mutationMechanisms: !!run.activity,
            profiles: !!(run.profiles && run.profiles.length), genealogy: !!(run.log || run.dataset), snapshots: !!(run.snapshots && run.snapshots.length),
            presenceSeries: !!(run.activity || (run.samples && run.samples[0] && run.samples[0].P) || run.log || run.dataset),
            exposureSeries: !!(run.activity || (run.samples && run.samples[0] && run.samples[0].enc)),
        },
    };
    const notes = bundle.meta.notes;
    if (!run.activity) notes.push('Not instrumented: exposure-by-carrier, activation, outcomes and mutation mechanisms are unavailable. Rerun with run.js --instrument.');
    if ((run.log || run.dataset) && run.meta?.historyTicks) notes.push(`Genealogy recorded only for the first ${run.meta.historyTicks} ticks; inheritance statistics cover those ticks only.`);
    if (run.samplesFromHxlgSeries) notes.push('Population series taken from the .hxlg header (browser export); random deaths and genome-diversity series are not in it.');

    // ── series (phases)
    if (run.samples) {
        const series = FGEA.fixTurnover(FGEA.buildSeries(run.samples, run.activity), run.samples, bundle.meta.gridCells);
        bundle.series = Object.fromEntries(Object.entries(series).map(([k, v]) => [k, roundArr(v, 6)]));
    }

    // ── activity (columnar)
    if (run.activity) {
        const A = run.activity, S = A.length;
        const col = {ticks: A.map(r => r.tick), tickStart: A.map(r => r.tickStart), liveEnd: A.map(r => r.liveEnd), scalars: {}, fields: {}};
        for (const f of Object.keys(A[0].scalars)) col.scalars[f] = A.map(r => r.scalars[f]);
        for (const f of Object.keys(A[0].fields)) { const flat = new Array(S * ncond); A.forEach((r, s) => { for (let c = 0; c < ncond; c++) flat[s * ncond + c] = r.fields[f][c]; }); col.fields[f] = flat; }
        col.output = [].concat(...A.map(r => r.output)); col.carriers = [].concat(...A.map(r => r.carriers)); col.carrierOut = [].concat(...A.map(r => r.carrierOut));
        // Instrumentation v2 extras (executions by generation, genome share used, lifespan strata), per window.
        if (A[0].ext) col.ext = A.map(r => r.ext);
        bundle.activity = col;
        // Whole-run rule table (B-side persistence merged below).
        const agg = FGEA.aggregateActivity(A);
        let uniqueGenomes = null;
        if (run.snapshots && run.snapshots.length) {
            const last = run.snapshots[run.snapshots.length - 1]; uniqueGenomes = new Array(ncond).fill(0);
            for (const [g] of last.genomes) for (let c = 0; c < ncond; c++) if (g[c] !== '.') uniqueGenomes[c]++;
            bundle.uniqueGenomesTick = last.tick;
        }
        bundle.ruleTable = FGEA.ruleActivityTable(agg, {info, prior, uniqueGenomes});
    } else if (run.samples && run.samples[0] && run.samples[0].P) {
        // Legacy run: presence (per-mille output shares) and exposure rates from samples.json only.
        const last = run.samples[run.samples.length - 1], nO = n + 1;
        bundle.ruleTable = info.map(ci => ({c: ci.c, rule: ci.label, self: ci.self, nDead: ci.nDead, initialPrior: prior[ci.c],
            carrierShareEnd: 1 - last.P[ci.c * nO] / 1000, exposureRate: last.enc ? last.enc[ci.c] : null}));
        bundle.legacyPresence = {ticks: run.samples.map(s => s.tick), P: run.samples.map(s => s.P), enc: run.samples.map(s => s.enc)};
    }

    // ── evolution (genealogy)
    if (run.log) {
        const t0 = Date.now(), L = run.log, H = L.header;
        const sampleTicks = run.samples ? run.samples.map(s => s.tick).filter(t => t <= H.exportedAtTick) : [];
        const evo = FGEA.evolutionFromLog(L, {ncond, n, windowTicks: cfg.windowTicks, exportTick: H.exportedAtTick, sampleTicks});
        const patterns = FGEA.evolutionPatterns(evo, run.samples);
        // Divergence within vs between founders among organisms alive at export.
        const alive = FGEA.aliveAt(L, H.exportedAtTick), r = FGEA.mulberry32(cfg.seed);
        const pick = alive.slice(); for (let i = pick.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [pick[i], pick[j]] = [pick[j], pick[i]]; }
        const sub = pick.slice(0, 400), genomes = sub.map(id => FGEA.genomeOf(L, id, ncond)), founders = sub.map(id => L.founder[id]);
        patterns.founderDivergence = FGEA.founderDivergence(genomes, founders, {seed: cfg.seed});
        bundle.evolution = {
            rows: evo.rows.map(r => Object.fromEntries(Object.entries(r).map(([k, v]) => [k, typeof v === 'number' ? round(v) : v]))),
            series: Object.fromEntries(Object.entries(evo.series).map(([k, v]) => [k, Array.from(v)])), nWin: evo.nWin, windowTicks: evo.windowTicks,
            organisms: evo.organisms, edges: evo.edges, aliveAtExport: evo.alive, exportTick: H.exportedAtTick, maxGeneration: evo.maxGeneration,
            reconstruction: evo.reconstruction ? {ticks: evo.reconstruction.ticks, live: evo.reconstruction.live, carriers: Array.from(evo.reconstruction.carriers)} : null,
            patterns, seconds: (Date.now() - t0) / 1000,
        };
        // Rule histories, emergence events, persistence distributions and carriers per output at the
        // sample ticks: the same streaming pass the prepared dataset and the page use, fed from the log.
        const gs = new FGEA.GenealogyStream({ncond, n, organisms: H.organisms, exportTick: H.exportedAtTick, windowTicks: cfg.windowTicks, sampleTicks});
        gs.add({start: 0, count: H.organisms, parent: L.parent, founder: L.founder, birth: L.birth, death: L.death, deltaStart: L.deltaStart, deltaBase: 0, deltaCond: L.deltaCond, deltaVal: L.deltaVal});
        const st = gs.finish();
        bundle.evolution.origins = FGEA.roundOrigins(st.origins); bundle.evolution.minConvergentCarriers = st.minConvergentCarriers;
        if (bundle.evolution.reconstruction) bundle.evolution.reconstruction.carrierOut = Array.from(st.reconstruction.carrierOut);
        bundle.evolution.seconds = (Date.now() - t0) / 1000;
        if (bundle.ruleTable) for (const row of bundle.ruleTable) {
            const e = evo.rows[row.c];
            Object.assign(row, {origins: e.origins, mutationOrigins: e.mutationOrigins, originsAlive: e.originsAlive, persistenceMedian: e.persistenceMedian,
                alleleAgeGenerations: e.alleleAgeGenerations, convergentAcrossFounders: e.convergentAcrossFounders,
                fidelityGenealogy: e.unchangedRate});
        }
    } else if (run.dataset) {
        // Same counts from the prepared dataset (built chunk by chunk; identical to the in-memory pass).
        const t0 = Date.now(), ds = run.dataset, inh = ds.inheritance(), org = ds.manifest.layers.organisms, ori = ds.origins();
        const aliveIds = []; for (const ids of ds.aliveAt(ds.dims.exportTick)) for (const id of ids) aliveIds.push(id);
        // Allele-origin columns and rule histories come from the origins stage when the dataset has it
        // (datasets prepared before that stage existed are used as they are, without them).
        let rows = inh.rows, origins = null, minConvergentCarriers;
        if (ori) {
            const {rows: oRows, windowTicks: _w, nWin: _n, exportTick: _t, minConvergentCarriers: mc, ...summary} = ori;
            rows = inh.rows.map((r, c) => ({...r, ...oRows[c]})); origins = summary; minConvergentCarriers = mc;
        }
        bundle.evolution = FGEA.evolutionFromStream({rows, series: inh.series, nWin: inh.nWin, windowTicks: inh.windowTicks,
            organisms: ds.dims.organisms, edges: org.edges, maxGeneration: org.maxGeneration, exportTick: ds.dims.exportTick, reconstruction: ds.reconstruction(),
            aliveIds, genome: id => ds.genome(id), founder: id => ds.value('founder', id), origins, minConvergentCarriers}, run.samples, cfg);
        Object.assign(bundle.evolution, {seconds: (Date.now() - t0) / 1000, source: 'prepared', preparedDir: ds.dir});
        if (bundle.ruleTable) for (const row of bundle.ruleTable) {
            const e = rows[row.c];
            row.fidelityGenealogy = e.unchangedRate;
            if (ori) Object.assign(row, {origins: e.origins, mutationOrigins: e.mutationOrigins, originsAlive: e.originsAlive, persistenceMedian: e.persistenceMedian,
                alleleAgeGenerations: e.alleleAgeGenerations, convergentAcrossFounders: e.convergentAcrossFounders});
        }
        notes.push('Genealogy read from a prepared dataset: ' + (ori ? FGEA.PREPARED_ORIGINS_NOTE : FGEA.PREPARED_NOTE + ' (rerun prepare.js to add the origins stage, or use --inMemory where memory allows)') + '.');
    }

    // ── functional similarity (profiles)
    if (run.profiles && run.profiles.length && run.snapshots) {
        const snapByTick = new Map(run.snapshots.map(s => [s.tick, s]));
        const timeline = [];
        for (const pr of run.profiles) {
            const snap = snapByTick.get(pr.tick); if (!snap) continue;
            const orgs = FGEA.organismsFromProfile(pr, snap);
            const red = FGEA.functionalRedundancy(orgs, {minExposure: cfg.minExposure, minAge: cfg.minAge, tick: pr.tick});
            timeline.push({tick: pr.tick, organisms: red.organisms, distinctGenomes: red.distinctGenomes, distinctSignatures: red.distinctSignatures,
                effectiveGenomes: round(red.effectiveGenomes), effectiveSignatures: round(red.effectiveSignatures), multiGenomeSignatures: red.multiGenomeSignatures});
        }
        const ptick = a.profileTick ? parseInt(a.profileTick) : run.profiles[run.profiles.length - 1].tick;
        const pr = run.profiles.find(p => p.tick === ptick) || run.profiles[run.profiles.length - 1];
        const snap = snapByTick.get(pr.tick);
        const orgs = FGEA.organismsFromProfile(pr, snap);
        const lineageLog = run.log || (run.dataset && orgs.every(o => o.id < run.dataset.dims.organisms) ? run.dataset.lineageView(orgs.map(o => o.id)) : null);
        const logOk = lineageLog && orgs.every(o => o.id < lineageLog.parent.length);
        const cmp = FGEA.functionalComparison(orgs, {sample: cfg.sample, seed: cfg.seed, minExposure: cfg.minExposure, minShared: cfg.minShared, minAge: cfg.minAge, tick: pr.tick, log: logOk ? lineageLog : null});
        const red = FGEA.functionalRedundancy(orgs, {minExposure: cfg.minExposure, minAge: cfg.minAge, tick: pr.tick});
        // Sampled organisms' genomes and observed behaviour, so the page can recompute with other thresholds.
        const sampled = new Set(cmp.sampled);
        const organisms = orgs.filter(o => sampled.has(o.id)).map(o => ({id: o.id, founder: o.founder, birth: o.birth, offspring: o.offspring,
            genome: FGEA.encodeGenome(o.genome), enc: [].concat(...o.enc.entries())}));
        // Lineage parents for the sample (ancestor chains up to the root) so the page can compute relations.
        let ancestry = null;
        if (logOk) {
            const keep = new Map();
            for (const o of organisms) for (let x = o.id; x >= 0 && !keep.has(x); x = lineageLog.parent[x]) keep.set(x, [lineageLog.parent[x], lineageLog.birth[x]]);
            ancestry = Object.fromEntries(keep);
        }
        const lineages = FGEA.lineageActiveSets(pr.rows, row => snap.genomes[row[3]] ? FGEA.decodeGenome(snap.genomes[row[3]][0]) : null, ncond);
        bundle.functional = {tick: pr.tick, timeline, redundancy: red, lineages, comparison: {...cmp, pairs: cmp.pairs.map(p => Object.fromEntries(Object.entries(p).map(([k, v]) => [k, typeof v === 'number' ? round(v, 5) : v])))},
            organisms, ancestry, lineageAvailable: !!logOk};
        if (lineageLog && !logOk) notes.push('Profile organisms are not all in the genealogy (history capped?): lineage distances omitted.');
    }

    // ── phases
    if (bundle.series) bundle.phases = FGEA.phasesFromSeries(bundle.series, run.samples, run.activity, info, run.params, cfg);
    return bundle;
}

// Profile + labels for cross-run comparison from a bundle (end of run, or a phase window).
function runEntry(bundle, {fromTick, toTick} = {}) {
    const info = FGEA.conditionInfo(bundle.conditions, bundle.n, bundle.useHistory);
    const records = activityRecords(bundle);
    let profile = null;
    if (records) {
        const lastTick = records[records.length - 1].tickEnd;
        const from = fromTick ?? Math.max(0, lastTick - 5 * bundle.meta.reportingPeriod), to = toTick ?? lastTick;
        const agg = FGEA.aggregateActivity(records, {fromTick: from, toTick: to});
        profile = FGEA.runProfile(agg);
    }
    const s = bundle.series, last = s ? s.tick.length - 1 : -1;
    const colours = s ? ['colorR', 'colorG', 'colorB', 'colorY', 'colorC', 'colorM'].slice(0, bundle.n).map(k => s[k][last]) : null;
    const order = colours ? colours.map((f, k) => [f, k]).filter(x => x[0] > 0.08).sort((a, b) => b[0] - a[0]).map(x => x[1]) : null;
    const label = s ? (s.pop[last] < 0.01 ? 'extinct' : order.map(k => FGEA.SYM[k]).join('') + (s.pop[last] >= 0.95 ? ' full' : '')) : null;
    const shape = label ? (label === 'extinct' ? 'extinct' : order.length + ' colour' + (order.length > 1 ? 's' : '') + (s.pop[last] >= 0.95 ? ' full' : '')) : null;
    return {name: bundle.name, profile, info, conditions: bundle.conditions, n: bundle.n, useHistory: bundle.useHistory, colourOrder: order, phaseLabel: shape, rawLabel: label};
}
function activityRecords(bundle) {
    const A = bundle.activity; if (!A) return null;
    const S = A.ticks.length, ncond = bundle.ncond, n = bundle.n, recs = [];
    for (let s = 0; s < S; s++) {
        const fields = {}; for (const f in A.fields) fields[f] = A.fields[f].slice(s * ncond, (s + 1) * ncond);
        const scalars = {}; for (const f in A.scalars) scalars[f] = A.scalars[f][s];
        recs.push({tick: A.ticks[s], tickStart: A.tickStart[s], tickEnd: A.ticks[s], liveEnd: A.liveEnd[s], fields, scalars,
            output: A.output.slice(s * ncond * n, (s + 1) * ncond * n), carriers: A.carriers.slice(s * ncond, (s + 1) * ncond), carrierOut: A.carrierOut.slice(s * ncond * n, (s + 1) * ncond * n),
            ext: A.ext ? A.ext[s] : undefined});
    }
    return recs;
}

function compare(files, a) {
    const bundles = files.map(f => JSON.parse(fs.readFileSync(f, 'utf8')));
    const entries = bundles.map(b => runEntry(b));
    const usable = entries.filter(e => e.profile);
    const per = bundles.map((b, i) => {
        const rt = b.ruleTable || [], e = entries[i];
        const top = (k, m = 10) => rt.filter(r => r[k] !== null && r[k] !== undefined).sort((x, y) => y[k] - x[k]).slice(0, m).map(r => ({c: r.c, rule: r.rule, value: round(r[k], 4)}));
        const tr = b.phases ? b.phases.changePoints.transitions.filter(t => t.support >= 0.5).map(t => ({tick: t.tick, support: round(t.support, 3)})) : [];
        return {name: b.name, seed: b.meta.seed, ticks: b.meta.ticks, instrumented: b.meta.instrumented, finalLabel: e.rawLabel, phaseShape: e.phaseLabel,
            thresholdSequence: b.phases?.defaultThresholdPhases?.map(p => p.label).join(' → ') ?? null, robustTransitions: tr,
            mostPrevalent: top('prevalence'), mostActive: top('activationShare'), topEnergy: top('energyShare'),
            effGenomesEnd: b.series ? b.series.effGenomes[b.series.effGenomes.length - 1] : null,
            foundersAliveEnd: b.series ? b.series.foundersAlive[b.series.foundersAlive.length - 1] : null,
            functionalDiversityEnd: b.series?.functionalDiversity ? b.series.functionalDiversity[b.series.functionalDiversity.length - 1] : null,
            redundancy: b.functional ? {distinctGenomes: b.functional.redundancy.distinctGenomes, distinctSignatures: b.functional.redundancy.distinctSignatures} : null,
            conservationTrend: b.evolution?.patterns?.conservationTrend ?? null};
    });
    const out = {format: 'fgea-cross-run-v1', software: {analysisVersion: FGEA.VERSION}, inputs: files.map(f => ({file: path.basename(f), sha256: sha(f)})), runs: per};
    if (usable.length >= 2) {
        const prior = FGEA.initialPrior(usable[0].info, bundles[0].meta.params);
        out.comparison = FGEA.compareRuns(usable, {nullReps: parseInt(a.nullReps || '50'), seed: parseInt(a.seed || '1'), prior});
        // Same phase shape only.
        const groups = new Map(); usable.forEach(e => { if (!groups.has(e.phaseLabel)) groups.set(e.phaseLabel, []); groups.get(e.phaseLabel).push(e); });
        out.byPhase = [...groups.entries()].filter(([, g]) => g.length >= 2).map(([label, g]) => ({phase: label, runs: g.map(e => e.name), comparison: FGEA.compareRuns(g, {nullReps: parseInt(a.nullReps || '50'), seed: parseInt(a.seed || '1'), prior})}));
        for (const p of out.comparison.pairs) delete p.allRelabelings;
    } else out.note = 'Cross-run similarity needs at least two instrumented runs (activity profiles).';
    return out;
}

function writeCsvs(bundle, outFile) {
    const base = outFile.replace(/\.json$/, '');
    if (bundle.ruleTable) fs.writeFileSync(base + '.rules.csv', FGEA.toCSV(bundle.ruleTable.map(r => ({...r, outputs: r.outputs ? r.outputs.join('|') : null}))));
    if (bundle.evolution) fs.writeFileSync(base + '.evolution.csv', FGEA.toCSV(bundle.evolution.rows.map(r => ({...r, aliveOriginsByOutput: r.aliveOriginsByOutput ? r.aliveOriginsByOutput.join('|') : null, aliveFoundersByOutput: r.aliveFoundersByOutput ? r.aliveFoundersByOutput.join('|') : null, aliveCarriersByOutput: r.aliveCarriersByOutput.join('|')}))));
    if (bundle.series) { const keys = Object.keys(bundle.series); fs.writeFileSync(base + '.series.csv', FGEA.toCSV(bundle.series.tick.map((_, i) => Object.fromEntries(keys.map(k => [k, bundle.series[k][i]]))), keys)); }
    if (bundle.phases) fs.writeFileSync(base + '.transitions.csv', FGEA.toCSV(bundle.phases.changePoints.transitions.map(t => ({tick: t.tick, support: t.support, configurations: t.configurations, spreadFrom: t.spread[0], spreadTo: t.spread[1], metricsShifting: t.metricShifts.map(m => m.metric).join('|')}))));
    if (bundle.functional) fs.writeFileSync(base + '.pairs.csv', FGEA.toCSV(bundle.functional.comparison.pairs));
    if (bundle.activity) {
        const fa = FGEA.functionalActivity(activityRecords(bundle), {info: FGEA.conditionInfo(bundle.conditions, bundle.n, bundle.useHistory)});
        if (fa) fs.writeFileSync(base + '.activity.csv', FGEA.toCSV(fa.rows));
    }
}

if (require.main === module) {
    const [cmd, ...rest] = process.argv.slice(2);
    // Phase-resolved genome comparison lives in phase-genomes.js: `fgea.js phases <run>` = `phase-genomes.js analyze <run>`,
    // `fgea.js phases-compare <a.json> <b.json> …` = `phase-genomes.js compare …`.
    if (cmd === 'phases' || cmd === 'phases-compare') require('./phase-genomes.js').main([cmd === 'phases' ? 'analyze' : 'compare', ...rest]).then(code => process.exit(code));
    else {
    const a = parseArgs(rest);
    const t0 = Date.now();
    if (cmd === 'analyze') {
        if (!a._[0]) { console.error('usage: node analysis/fgea.js analyze <runDir|file.hxlg> [--out bundle.json]'); process.exit(2); }
        let bundle, release = () => {};
        try { release = R.acquireHeavyLock('fgea analyze ' + a._[0], {allowConcurrent: !!a.allowConcurrent}); bundle = analyze(a._[0], a); }
        catch (e) {
            if (/needs about \d+ MB|prepared dataset|not a prepared dataset|another resource-intensive/.test(e.message)) { console.error(e.message); process.exit(3); }
            if (R.isAllocationFailure(e)) { console.error(`out of memory (${e.message}). Prepare the genealogy with analysis/prepare.js and pass --prepared.`); process.exit(3); }
            throw e;
        }
        release();
        const out = path.resolve(a.out || (fs.statSync(a._[0]).isDirectory() ? path.join(a._[0], 'fgea-bundle.json') : a._[0].replace(/\.hxlg$/, '') + '.fgea-bundle.json'));
        fs.writeFileSync(out, JSON.stringify(bundle));
        if (!a.noCsv) writeCsvs(bundle, out);
        const av = Object.entries(bundle.availability).filter(([, v]) => v).map(([k]) => k).join(', ');
        console.error(`${bundle.name}: wrote ${out} (${(fs.statSync(out).size / 1e6).toFixed(1)} MB, ${((Date.now() - t0) / 1000).toFixed(1)} s). Available: ${av}.`);
        if (bundle.phases) console.error(`  change points (support ≥ 0.5): ${bundle.phases.changePoints.transitions.filter(t => t.support >= 0.5).map(t => t.tick + ' (' + (t.support * 100).toFixed(0) + '%)').join(', ') || 'none'}`);
        for (const note of bundle.meta.notes) console.error('  note: ' + note);
    } else if (cmd === 'compare') {
        const out = compare(a._, a);
        const file = path.resolve(a.out || 'fgea-cross-run.json');
        fs.writeFileSync(file, JSON.stringify(out));
        if (out.comparison) for (const p of out.comparison.pairs) console.error(`  ${p.a} vs ${p.b}: presence ${p.rawPresence.toFixed(3)} raw, ${p.relabeledPresence.toFixed(3)} relabeled (${p.bestPerm}), null ${p.nullMean.toFixed(3)}±${(p.nullSD || 0).toFixed(3)}, z ${p.z === null ? 'n/a' : p.z.toFixed(1)}; activity ${p.rawActivity.toFixed(3)} → ${p.relabeledActivity.toFixed(3)}`);
        console.error(`wrote ${file}`);
    } else {
        console.error('usage: node analysis/fgea.js analyze <runDir|file.hxlg> | compare <bundles...> | phases <runDir|file.hxlg> | phases-compare <phase-genomes.json...>'); process.exit(2);
    }
    }
}

module.exports = {analyze, compare, runEntry, activityRecords, loadRun};
