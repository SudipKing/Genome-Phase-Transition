// Checks for functional rule activity: the instrumentation v2 counters (executions by generation,
// first executions, genome share used, lifespan strata, inheritance split by parent execution),
// the analyses built on them (fgea-core.js functionalActivity, stageComparison, …) and the
// verified replay of stored runs (replay.js).
//
// The counters are compared with an independent shadow recount: before every tick the test
// computes each living cell's condition itself (from the colours and the hexca.js neighbour
// offsets), looks the rule up in the genome, follows births and deaths through the genealogy
// log, and counts everything again with plain JavaScript data structures.
// usage: node analysis/test-activity.js
const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const {execFileSync} = require('child_process');
const {createSim} = require('./sim.js');
const FGEA = require('./fgea-core.js');
const storage = require('./storage/local.js');
const {replay} = require('./replay.js');

const T0 = Date.now();
let passed = 0;
const ok = name => { passed++; console.log('ok  ' + name); };
const sum = a => { let s = 0; for (const v of a) s += v; return s; };
const J = x => JSON.parse(JSON.stringify(x));

// Neighbour offsets and condition index exactly as defined in hexca.js (offsets) and
// _buildConditions (enumeration order); see test-fgea.js for the derivation of condIndex.
const EVEN = [[0, -1], [1, -1], [1, 0], [0, 1], [-1, 0], [-1, -1]];
const ODD = [[0, -1], [1, 0], [1, 1], [0, 1], [-1, 1], [-1, 0]];
function binom(a, b) { let r = 1; for (let i = 1; i <= b; i++) r = r * (a - b + i) / i; return Math.round(r); }
function condIndex(n, self, counts) {
    const T = binom(6 + n, n);
    let rank = 0, rem = 6;
    for (let d = 0; d < n; d++) { const L = n - d - 1; for (let v = 0; v < counts[d]; v++) rank += binom(rem - v + L, L); rem -= counts[d]; }
    return self * T + rank;
}
{
    const src = fs.readFileSync(path.join(__dirname, '..', 'hexca.js'), 'utf8');
    const grab = name => [...src.split(name + ' = [')[1].split('];')[0].matchAll(/dc:\s*([+-]?\d+),\s*dr:\s*([+-]?\d+)/g)].map(m => [+m[1], +m[2]]);
    assert.deepStrictEqual(grab('EVEN_NEIGHBORS'), EVEN, 'neighbour offsets in hexca.js changed');
    assert.deepStrictEqual(grab('ODD_NEIGHBORS'), ODD, 'neighbour offsets in hexca.js changed');
}

// ================================================================ 1. counters = shadow recount
const PARAMS = {gridCols: 40, gridRows: 30};
const WIN = 100, TICKS = 800, GENBIN = 3, EDGES = [5, 20, 60];
{
    const sim = createSim({seed: 31, params: PARAMS, instrument: {genBin: GENBIN, lifeEdges: EDGES}});
    const h = sim.hexca, I = sim.instr, {N, ncond, n, cols, rows} = h, log = h.log;
    assert.strictEqual(h.conditions.length, ncond);
    // shadow state, keyed by organism id
    const gen = new Map(), executed = new Map(), offspring = new Map(), births = new Map();
    for (let i = 0; i < N; i++) if (h.color[i] !== -1) { gen.set(h.organismId[i], 0); executed.set(h.organismId[i], new Set()); offspring.set(h.organismId[i], 0); births.set(h.organismId[i], h.birthTick[i]); }
    const lifeBin = life => { let b = 0; while (b < EDGES.length && life >= EDGES[b]) b++; return b; };
    const fresh = () => ({exposure: new Float64Array(ncond), activation: new Float64Array(ncond), newActivators: new Float64Array(ncond), execGenSum: new Float64Array(ncond),
        distinct: new Set(), gen: new Map(), transmissions: new Float64Array(ncond), transFired: new Float64Array(ncond), unchanged: new Float64Array(ncond), unchangedFired: new Float64Array(ncond),
        usedRulesDead: 0, genomeSizeDead: 0, deaths: 0, usedHist: new Float64Array(11), strat: new Float64Array((EDGES.length + 1) * ncond * 6)});
    let W = fresh();
    const recs = [], shadows = [], pairsByWindow = [];
    const counts = new Int32Array(n);
    for (let t = 1; t <= TICKS; t++) {
        // --- before the tick: who is alive, where, with which genome; their conditions
        const before = new Map();   // id → {cell, genome, birth}
        for (let i = 0; i < N; i++) {
            if (h.color[i] === -1) continue;
            const id = h.organismId[i], col = Math.floor(i / rows), row = i % rows;
            counts.fill(0);
            for (const [dc, dr] of col % 2 === 0 ? EVEN : ODD) { const v = h.color[((col + dc + cols) % cols) * rows + (row + dr + rows) % rows]; if (v >= 0) counts[v]++; }
            const c = condIndex(n, h.color[i], counts), g = h.genomes.slice(i * ncond, (i + 1) * ncond);
            before.set(id, {cell: i, genome: g, birth: h.birthTick[i]});
            W.exposure[c]++;
            if (g[c] !== -1) {
                W.activation[c]++;
                const ex = executed.get(id);
                if (!ex.has(c)) { ex.add(c); W.newActivators[c]++; }
                const gg = gen.get(id); W.execGenSum[c] += gg;
                const b = Math.floor(gg / GENBIN); if (!W.gen.has(b)) W.gen.set(b, new Float64Array(ncond)); W.gen.get(b)[c]++;
                W.distinct.add(id * ncond + c);
            }
        }
        const tickBefore = h.tick, logLen = log.length;
        sim.step();
        // --- births: new log entries (parent, genome now in the child's cell)
        const cellOf = new Map(); for (let i = 0; i < N; i++) if (h.color[i] !== -1) cellOf.set(h.organismId[i], i);
        for (let id = logLen; id < log.length; id++) {
            const p = log.parent[id], pb = before.get(p); assert.ok(pb, 'parent alive before the tick');
            gen.set(id, gen.get(p) + 1); executed.set(id, new Set()); offspring.set(id, 0); births.set(id, tickBefore);
            offspring.set(p, offspring.get(p) + 1);
            const ci = cellOf.get(id); assert.ok(ci !== undefined, 'child placed');
            const pe = executed.get(p);
            for (let c = 0; c < ncond; c++) {
                if (pb.genome[c] === -1) continue;
                const fired = pe.has(c), same = h.genomes[ci * ncond + c] === pb.genome[c];
                W.transmissions[c]++; if (fired) W.transFired[c]++;
                if (same) { W.unchanged[c]++; if (fired) W.unchangedFired[c]++; }
            }
        }
        // --- deaths: alive before, gone now (a cell can be reused by a newborn: compare ids)
        for (const [id, b] of before) {
            if (h.color[b.cell] !== -1 && h.organismId[b.cell] === id) continue;
            const life = tickBefore - b.birth, off = offspring.get(id), rep = off > 0 ? 1 : 0, ex = executed.get(id);
            let carried = 0, used = 0;
            const lb = lifeBin(life);
            for (let c = 0; c < ncond; c++) {
                if (b.genome[c] === -1) continue;
                carried++; const f = ex.has(c); if (f) used++;
                const q = (lb * ncond + c) * 6 + (f ? 0 : 3); W.strat[q]++; W.strat[q + 1] += rep; W.strat[q + 2] += off;
            }
            W.deaths++; W.usedRulesDead += used; W.genomeSizeDead += carried;
            if (carried > 0) W.usedHist[Math.min(10, Math.floor(10 * used / carried))]++;
            gen.delete(id); executed.delete(id); offspring.delete(id);
        }
        if (t % WIN === 0) {
            const rec = J(I.flush()); rec.tick = h.tick; recs.push(rec);
            shadows.push(W); pairsByWindow.push(W.distinct); W = fresh();
        }
    }
    assert.ok(h.currentStats.liveCount > 0, 'population survived');
    let checked = 0;
    recs.forEach((r, w) => {
        const s = shadows[w], F = r.fields;
        for (const k of ['exposure', 'activation', 'newActivators', 'execGenSum', 'transmissions', 'transFired', 'unchanged', 'unchangedFired'])
            assert.deepStrictEqual(F[k], Array.from(s[k]), `window ${w}: ${k}`);
        const dAct = new Float64Array(ncond); for (const x of s.distinct) dAct[x % ncond]++;
        assert.deepStrictEqual(F.distinctActivators, Array.from(dAct), `window ${w}: distinctActivators`);
        const gs = new Map(r.ext.gen.map(([b, pairs]) => { const a = new Float64Array(ncond); for (let q = 0; q < pairs.length; q += 2) a[pairs[q]] = pairs[q + 1]; return [b, Array.from(a)]; }));
        assert.deepStrictEqual([...gs.keys()].sort((a, b) => a - b), [...s.gen.keys()].sort((a, b) => a - b), `window ${w}: generation bins`);
        for (const [b, a] of s.gen) assert.deepStrictEqual(gs.get(b), Array.from(a), `window ${w}: generation bin ${b}`);
        assert.strictEqual(r.scalars.deaths, s.deaths, `window ${w}: deaths`);
        assert.strictEqual(r.scalars.usedRulesDead, s.usedRulesDead, `window ${w}: usedRulesDead`);
        assert.strictEqual(r.scalars.genomeSizeDead, s.genomeSizeDead, `window ${w}: genomeSizeDead`);
        assert.deepStrictEqual(r.ext.usedHist, Array.from(s.usedHist), `window ${w}: usedHist`);
        const dense = new Float64Array(s.strat.length); for (let q = 0; q < r.ext.strat.length; q += 2) dense[r.ext.strat[q]] = r.ext.strat[q + 1];
        assert.deepStrictEqual(Array.from(dense), Array.from(s.strat), `window ${w}: lifespan strata`);
        assert.strictEqual(r.scalars.execGenUnknown, 0);
        checked++;
    });
    // generation per living cell = generation from the genealogy log
    for (let i = 0; i < N; i++) if (h.color[i] !== -1) assert.strictEqual(I.gen[i], gen.get(h.organismId[i]), 'generation of a living organism');
    // newActivators summed from tick 0 = organisms that ever executed the rule (dead: firedDeaths; living: fired flags)
    const everExec = new Float64Array(ncond);
    recs.forEach(r => r.fields.firedDeaths.forEach((v, c) => { everExec[c] += v; }));
    for (let i = 0; i < N; i++) if (h.color[i] !== -1) for (let c = 0; c < ncond; c++) if (h.firedSelf[i * ncond + c]) everExec[c]++;
    const newSum = new Float64Array(ncond); recs.forEach(r => r.fields.newActivators.forEach((v, c) => { newSum[c] += v; }));
    assert.deepStrictEqual(Array.from(newSum), Array.from(everExec), 'Σ first executions = organisms that ever executed');
    const totalExec = sum(recs.map(r => sum(r.fields.activation)));
    ok(`counters = independent recount over ${checked} windows × ${WIN} ticks (${totalExec.toLocaleString()} executions): exposure, executions, first executions, generation sums and bins, distinct executors, inheritance split, genome share, lifespan strata; generation = genealogy; Σ first executions = organisms that ever executed`);

    // ============================================================ 2. analyses = direct calculation from the shadow
    const info = FGEA.conditionInfo(h.conditions, n, false);
    for (const [a, b] of [[0, 800], [100, 400], [300, 700], [200, 300]]) {
        const fa = FGEA.functionalActivity(recs, {fromTick: a, toTick: b, info});
        const ws = shadows.filter((_, w) => recs[w].tickStart >= a && recs[w].tickEnd <= b);
        const exec = new Float64Array(ncond); ws.forEach(s => s.activation.forEach((v, c) => { exec[c] += v; }));
        assert.deepStrictEqual(fa.rows.map(r => r.executions), Array.from(exec), `executions over ${a}–${b}`);
        assert.strictEqual(fa.totalExecutions, sum(exec));
        // exact distinct executors over the range, from the shadow's per-window sets
        const union = new Set(); ws.forEach(s => s.distinct.forEach(x => union.add(x)));
        const exact = new Float64Array(ncond); for (const x of union) exact[x % ncond]++;
        fa.rows.forEach(r => { assert.ok(r.distinctLower <= exact[r.c] && exact[r.c] <= r.distinctUpper, `distinct bounds for #${r.c} over ${a}–${b}: ${r.distinctLower} ≤ ${exact[r.c]} ≤ ${r.distinctUpper}`); });
        if (ws.length === 1) fa.rows.forEach(r => assert.strictEqual(r.distinctLower, exact[r.c], 'single window: exact'));
        // genome share = Σ used / Σ carried; diversity = counts from executions and carrier-ticks
        close(fa.diversity.genomeShareUsed, sum(ws.map(s => s.usedRulesDead)) / sum(ws.map(s => s.genomeSizeDead)), 'genome share');
        assert.strictEqual(fa.diversity.activeRules, Array.from(exec).filter(v => v > 0).length);
        // executions by generation: Σ over bins = executions
        if (fa.generation) assert.strictEqual(sum(fa.generation.bins.map(x => x.executions)), sum(exec));
    }
    ok('functionalActivity = direct calculation over 4 ranges: executions, totals, active rules, genome share, generation totals; distinct-executor bounds contain the exact count (exact for one window)');

    // ============================================================ 3. organisms are not executions
    const fa = FGEA.functionalActivity(recs, {info});
    const busy = fa.rows.filter(r => r.executions > 0);
    assert.ok(busy.every(r => r.distinctUpper <= r.executions), 'distinct executors never exceed executions');
    assert.ok(busy.some(r => r.executions > 2 * r.distinctUpper), 'some rules are executed many times per organism (counts are not organism counts)');
    assert.ok(fa.rows.some(r => r.present && !r.active), 'some carried rules were never executed (presence is not activity)');
    ok(`executions ≠ organisms ≠ carriers: ${busy.filter(r => r.executions > 2 * r.distinctUpper).length} rules executed > 2× per executing organism; ${fa.diversity.presentInactive} rules carried but never executed`);
}
function close(a, b, msg, eps = 1e-12) { assert.ok(Math.abs(a - b) <= eps, `${msg}: ${a} != ${b}`); }

// ================================================================ 4. window size does not change additive results
{
    const runWith = win => {
        const sim = createSim({seed: 32, params: PARAMS, instrument: {genBin: 4}}), recs = [];
        for (let t = 1; t <= 1000; t++) { sim.step(); if (t % win === 0) { const r = J(sim.instr.flush()); r.tick = sim.hexca.tick; recs.push(r); } }
        return {recs, info: FGEA.conditionInfo(sim.hexca.conditions, sim.hexca.n, false)};
    };
    const a = runWith(50), b = runWith(500), c = runWith(1000);
    const additive = ['exposure', 'activation', 'newActivators', 'execGenSum', 'transFired', 'unchangedFired', 'transmissions', 'firedDeaths', 'carriedDeaths', 'energy'];
    for (const [from, to] of [[0, 1000], [0, 500], [500, 1000]]) {
        const fa = FGEA.functionalActivity(a.recs, {fromTick: from, toTick: to, info: a.info}), fb = FGEA.functionalActivity(b.recs, {fromTick: from, toTick: to, info: b.info});
        const ga = FGEA.aggregateActivity(a.recs, {fromTick: from, toTick: to}), gb = FGEA.aggregateActivity(b.recs, {fromTick: from, toTick: to});
        for (const k of additive) assert.deepStrictEqual(Array.from(ga.fields[k]), Array.from(gb.fields[k]), `${k} over ${from}–${to}`);
        for (const k of ['executions', 'relFrequency', 'stratRepro', 'stratOffspring', 'fidelityExecuted', 'meanExecGeneration', 'distinctFirstInRange'])
            fa.rows.forEach((r, i) => assert.deepStrictEqual(r[k], fb.rows[i][k], `${k} #${r.c} over ${from}–${to}`));
        assert.deepStrictEqual(fa.diversity.usedHist, fb.diversity.usedHist);
        assert.deepStrictEqual(J(fa.generation), J(fb.generation));
        // bounds stay valid; the coarser windows give tighter or equal upper bounds
        fa.rows.forEach((r, i) => assert.ok(fb.rows[i].distinctUpper <= r.distinctUpper));
    }
    const whole = FGEA.functionalActivity(c.recs, {info: c.info});
    whole.rows.forEach(r => assert.strictEqual(r.distinctLower, r.distinctUpper, 'one window: lower = upper'));
    ok('results do not depend on the recording window: 50-, 500- and 1000-tick windows give identical executions, first executions, generation bins, strata, genome share and associations over 3 ranges; distinct bounds tighten with coarser windows');
}

// ================================================================ 5. statistics on hand-made inputs
{
    // Two strata with identical within-stratum difference 0.1 → MH difference 0.1 regardless of weights.
    const mh = FGEA.mhRiskDiff([{n1: 100, k1: 60, n0: 100, k0: 50}, {n1: 10, k1: 9, n0: 1000, k0: 800}]);
    close(mh.diff, 0.1, 'MH constant difference', 1e-12);
    assert.ok(mh.lo < 0.1 && mh.hi > 0.1 && mh.strata === 2);
    // Simpson-type confounding: no difference within strata, large crude difference.
    const st = [{n1: 900, k1: 810, n0: 100, k0: 90}, {n1: 100, k1: 10, n0: 900, k0: 90}];
    close(FGEA.mhRiskDiff(st).diff, 0, 'MH removes the confounder');
    const crude = (810 + 10) / 1000 - (90 + 90) / 1000; assert.ok(crude > 0.6);
    // A stratum without one of the two groups contributes nothing.
    close(FGEA.mhRiskDiff([{n1: 5, k1: 5, n0: 0, k0: 0}, {n1: 10, k1: 5, n0: 10, k0: 2}]).diff, 0.3, 'empty arm skipped');
    close(FGEA.mhMeanDiff([{n1: 10, m1: 2, n0: 10, m0: 1}, {n1: 30, m1: 4, n0: 30, m0: 3}]), 1, 'MH mean difference');
    // rangeSimilarity: identical → 1; disjoint executions → functional 0; prevalence 1 vs 0 everywhere → genetic 0.
    const mk = (act, out, car, live) => ({ncond: act.length, n: out.length / act.length, output: out, fields: {activation: act, carrierTicks: car}, scalars: {liveTicks: live}});
    const A1 = mk([5, 0], [5, 0, 0, 0], [10, 10], 10), B1 = mk([0, 7], [0, 0, 0, 7], [0, 0], 10);
    assert.deepStrictEqual(FGEA.rangeSimilarity(A1, A1), {functional: 1, genetic: 1, activeJaccard: 1, presentJaccard: 1});
    const s = FGEA.rangeSimilarity(A1, B1); close(s.functional, 0, 'disjoint'); close(s.genetic, 0, 'opposite prevalence'); assert.strictEqual(s.activeJaccard, 0);
    ok('statistics on hand-made inputs: Mantel–Haenszel difference (constant effect 0.1, confounded crude +0.64 → 0, empty arm), MH mean difference, functional/genetic similarity and Jaccard limits');
}

// ================================================================ 6. verified replay of a stored run
{
    const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'fgea-replay-'));
    const stored = path.join(tmp, 'stored'), direct = path.join(tmp, 'direct');
    const runJs = path.join(__dirname, 'run.js'), params = JSON.stringify(PARAMS);
    execFileSync(process.execPath, [runJs, '--seed', '33', '--ticks', '3000', '--out', stored, '--params', params], {stdio: 'ignore'});
    execFileSync(process.execPath, [runJs, '--seed', '33', '--ticks', '3000', '--out', direct, '--params', params, '--instrument', '--profileEvery', '0', '--activityEvery', '250'], {stdio: 'ignore'});
    const quiet = {quiet: true, profileEvery: 0, activityEvery: 250};
    (async () => {
        const full = await replay(stored, {...quiet, out: path.join(tmp, 'full'), checkpointEvery: 700});
        assert.strictEqual(full.status, 'verified'); assert.strictEqual(full.verifiedSamples, 3); assert.strictEqual(full.verifiedSnapshots, 3);
        // the replay measures exactly what an instrumented run of the same seed records
        const ra = storage.readJsonl(path.join(tmp, 'full', 'activity.jsonl.gz')), da = storage.readJsonl(path.join(direct, 'activity.jsonl.gz'));
        assert.deepStrictEqual(ra, da, 'replay activity = activity of an instrumented run with the same seed');
        // crash after the checkpoint at tick 1400, resume: byte-identical output
        process.env.FGEA_REPLAY_FAIL_AT = '1400';
        await assert.rejects(replay(stored, {...quiet, out: path.join(tmp, 'crash'), checkpointEvery: 700}), /FGEA_REPLAY_FAIL_AT/);
        delete process.env.FGEA_REPLAY_FAIL_AT;
        const resumed = await replay(stored, {...quiet, out: path.join(tmp, 'crash'), checkpointEvery: 700});
        assert.strictEqual(resumed.resumedFrom, 1400);
        assert.ok(fs.readFileSync(path.join(tmp, 'crash', 'activity.jsonl.gz')).equals(fs.readFileSync(path.join(tmp, 'full', 'activity.jsonl.gz'))), 'resumed output identical');
        // reuse
        const again = await replay(stored, {...quiet, out: path.join(tmp, 'full'), checkpointEvery: 700});
        assert.strictEqual(again.seconds, full.seconds, 'finished replay reused');
        // divergence is detected: a stored sample altered by one birth, or another seed
        const bad = path.join(tmp, 'bad'); fs.cpSync(stored, bad, {recursive: true});
        const S = JSON.parse(fs.readFileSync(path.join(bad, 'samples.json'), 'utf8')); S.samples[1].births += 1; fs.writeFileSync(path.join(bad, 'samples.json'), JSON.stringify(S));
        await assert.rejects(replay(bad, {...quiet, out: path.join(tmp, 'bad-replay')}), /diverged from the stored run at tick 2000: sample field births/);
        assert.strictEqual(JSON.parse(fs.readFileSync(path.join(tmp, 'bad-replay', 'replay.json'), 'utf8')).status, 'diverged');
        const bad2 = path.join(tmp, 'bad2'); fs.cpSync(stored, bad2, {recursive: true});
        const M = JSON.parse(fs.readFileSync(path.join(bad2, 'run.json'), 'utf8')); M.seed = 34; fs.writeFileSync(path.join(bad2, 'run.json'), JSON.stringify(M));
        await assert.rejects(replay(bad2, {...quiet, out: path.join(tmp, 'bad2-replay')}), /diverged from the stored run at tick 1000/);
        ok('replay: verified against 3 samples and 3 genome snapshots; activity identical to an instrumented run of the same seed; crash at tick 1400 + resume = byte-identical; finished replay reused; an altered sample or another seed is detected as divergence');

        // ======================================================== 7. memory does not grow with run length
        // Retained heap (measured after a full collection at every sample, node --expose-gc) at 3000
        // and 15000 ticks. Peak heap without collection mostly measures garbage and is not compared.
        const retained = ticks => {
            const dir = path.join(tmp, 'mem' + ticks);
            execFileSync(process.execPath, [runJs, '--seed', '33', '--ticks', String(ticks), '--out', dir, '--params', params, '--quietThreshold', '0'], {stdio: 'ignore'});
            execFileSync(process.execPath, ['--expose-gc', path.join(__dirname, 'replay.js'), dir, '--out', dir + '-r', '--profileEvery', '0', '--quiet'], {stdio: 'ignore', env: {...process.env, FGEA_MEASURE_RETAINED: '1'}});
            return JSON.parse(fs.readFileSync(path.join(dir + '-r', 'replay.json'), 'utf8'));
        };
        const m3 = retained(3000), m15 = retained(15000);
        assert.ok(m3.status === 'verified' && m15.status === 'verified' && m15.verifiedSamples === 15);
        assert.ok(m15.peakRetainedHeapMB - m3.peakRetainedHeapMB < 3, `retained heap grew ${m15.peakRetainedHeapMB - m3.peakRetainedHeapMB} MB from 3000 to 15000 ticks`);
        ok(`memory bounded: replay retained heap ${m3.peakRetainedHeapMB} MB at 3000 ticks, ${m15.peakRetainedHeapMB} MB at 15000 ticks (rss ${m3.peakRssMB} / ${m15.peakRssMB} MB)`);
        fs.rmSync(tmp, {recursive: true, force: true});
        console.log(`\n${passed} checks passed (${((Date.now() - T0) / 1000).toFixed(1)}s)`);
    })().catch(e => { console.error(e); process.exit(1); });
}
