// Tests for the phase-resolved genome comparison (FGEA.PG in fgea-core.js, analysis/phase-genomes.js).
//
//   node analysis/test-phase-genomes.js [runDir]
//
// Part 1 uses synthetic genealogies and populations, checked against brute force: checkpoint
// populations and ancestor ids, genome and rule frequencies, exact mean pairwise distances, gained and
// lost rules, descent flows, chunking and checkpoint/restore, packing, boundary tiers, the lag contrast
// and cross-run relabeling. Part 2 needs a run directory with genome snapshots and a .hxlg (default: a
// small run made on the fly in the OS temp folder, about 30 s): the pipeline's populations must equal the
// snapshots, clustering must equal analysis/genome-clusters.js, and results must not depend on chunk
// size or on an interrupted, resumed capture.

const fs = require('fs');
const os = require('os');
const path = require('path');
const cp = require('child_process');
const FGEA = require('./fgea-core.js');
const PG = FGEA.PG;
const GC = require('./genome-clusters.js');

let failed = 0, passed = 0;
const ok = (cond, msg) => { if (cond) passed++; else { failed++; console.log('  FAIL ' + msg); } };
const close = (a, b, tol = 1e-9) => a === b || Math.abs(a - b) <= tol * Math.max(1, Math.abs(a), Math.abs(b));
const SYM = FGEA.SYM;

// ── synthetic genealogy: births in id order, parents alive (death > child's birth) at the child's birth
function synthGenealogy({organisms = 3000, ncond = 24, n = 3, seed = 7, founders = 40}) {
    const r = FGEA.mulberry32(seed), G = [], parent = [], founder = [], birth = [], death = [], gen = [];
    let tick = 0;
    for (let id = 0; id < organisms; id++) {
        if (id >= founders && r() < 0.3) tick++;
        const g = new Int8Array(ncond);
        let p = -1;
        if (id >= founders) {
            const cand = []; for (let x = Math.max(0, id - 400); x < id; x++) if (birth[x] <= tick && (death[x] < 0 || death[x] > tick)) cand.push(x);
            p = cand.length ? cand[Math.floor(r() * cand.length)] : -1;
        }
        if (p < 0) { for (let c = 0; c < ncond; c++) g[c] = r() < 0.4 ? Math.floor(r() * n) : -1; founder.push(id); gen.push(0); }
        else { g.set(G[p]); for (let c = 0; c < ncond; c++) if (r() < 0.06) g[c] = r() < 0.3 ? -1 : Math.floor(r() * n); founder.push(founder[p]); gen.push(gen[p] + 1); }
        G.push(g); parent.push(p); birth.push(id < founders ? 0 : tick);
        death.push(r() < 0.1 ? -1 : (id < founders ? 0 : tick) + 1 + Math.floor(r() * 60));
    }
    return {G, parent, founder, birth, death, gen, ncond, n, organisms};
}
const keyOf = g => Array.from(g, v => v < 0 ? '.' : SYM[v]).join('');
const aliveAt = (S, id, T) => S.birth[id] < T && (S.death[id] < 0 || S.death[id] >= T);
function bruteAncestor(S, id, T) { let x = id; while (x >= 0 && S.birth[x] >= T) x = S.parent[x]; return x >= 0 && aliveAt(S, x, T) ? x : -1; }
function feed(cap, S, from, to) { for (let id = from; id < to; id++) cap.add(id, S.parent[id], S.founder[id], S.birth[id], S.death[id], S.gen[id], S.G[id], 0); }

console.log('1. checkpoint capture vs brute force');
{
    const S = synthGenealogy({});
    const maxT = S.birth[S.organisms - 1], ticks = [5, Math.floor(maxT / 3), Math.floor(maxT / 2), maxT - 2];
    const cap = new PG.CheckpointCapture({ticks, ncond: S.ncond}); feed(cap, S, 0, S.organisms);
    const res = cap.finish();
    // the same with a checkpoint/restore in the middle (as a resumed job does)
    const cap2 = new PG.CheckpointCapture({ticks, ncond: S.ncond}); feed(cap2, S, 0, 1234);
    const {saveAcc, loadAcc} = require('./data/job.js'), stFile = path.join(os.tmpdir(), 'pg-test-capture-state.bin');
    saveAcc(stFile, cap2.state());   // what a resumable job writes after a chunk
    const cap4 = PG.CheckpointCapture.fromState(loadAcc(stFile)); fs.rmSync(stFile, {force: true}); feed(cap4, S, 1234, S.organisms);
    const res4 = cap4.finish();
    res.pops.forEach((P, k) => {
        const T = ticks[k], ids = []; for (let id = 0; id < S.organisms; id++) if (aliveAt(S, id, T)) ids.push(id);
        ok(P.N === ids.length && ids.every((id, j) => P.org.id[j] === id), `alive set at tick ${T}`);
        ok(ids.every((id, j) => P.keys[P.org.genome[j]] === keyOf(S.G[id])), `genomes at tick ${T}`);
        ok(ids.every((id, j) => P.org.founder[j] === S.founder[id] && P.org.gen[j] === S.gen[id]), `founder and generation at tick ${T}`);
        let ancOK = true; ids.forEach((id, j) => { for (let x = 0; x < ticks.length; x++) if (P.org.anc[j * ticks.length + x] !== bruteAncestor(S, id, ticks[x])) ancOK = false; });
        ok(ancOK, `ancestor ids at every earlier capture tick (tick ${T})`);
        const Q = res4.pops[k]; ok(Q.N === P.N && Q.keys.join() === P.keys.join() && Q.org.anc.join() === P.org.anc.join(), `checkpoint/restore mid-stream gives identical capture (tick ${T})`);
        const m = new Map(); ids.forEach(id => { const g = keyOf(S.G[id]); m.set(g, (m.get(g) || 0) + 1); });
        ok(P.keys.every((g, u) => m.get(g) === P.counts[u]) && m.size === P.keys.length, `genome frequencies at tick ${T}`);
    });
    ok(cap.peakLive < S.organisms / 2, `live set bounded (held at most ${cap.peakLive} of ${S.organisms})`);

    console.log('2. exact distances, profiles and rule frequencies vs brute force');
    const P = res.pops[2], Q = res.pops[3], n = S.n, nc = S.ncond;
    const orgs = P2 => { const o = []; P2.keys.forEach((g, u) => { for (let k = 0; k < P2.counts[u]; k++) o.push(g); }); return o; };
    const dF = (a, b) => { let d = 0; for (let c = 0; c < nc; c++) if (a[c] !== b[c]) d++; return d; }, dP = (a, b) => { let d = 0; for (let c = 0; c < nc; c++) if ((a[c] === '.') !== (b[c] === '.')) d++; return d; };
    const A = orgs(P), B = orgs(Q);
    let wF = 0, wP = 0, k = 0; for (let i = 0; i < A.length; i++) for (let j = 0; j < A.length; j++) if (i !== j) { wF += dF(A[i], A[j]); wP += dP(A[i], A[j]); k++; }
    let bF = 0, bP = 0; for (const a of A) for (const b of B) { bF += dF(a, b); bP += dP(a, b); }
    const pA = PG.pgProfile(P, nc, n), pB = PG.pgProfile(Q, nc, n), w = PG.pgWithin(pA, P.N, n), bt = PG.pgBetween(pA, P.N, pB, Q.N, n);
    ok(close(w.fine, wF / k) && close(w.presence, wP / k), `within-population mean distance (fine ${w.fine.toFixed(4)} = ${(wF / k).toFixed(4)})`);
    ok(close(bt.fine, bF / (A.length * B.length)) && close(bt.presence, bP / (A.length * B.length)), 'between-population mean distance');
    let freqOK = true; for (let c = 0; c < nc; c++) for (let o = 0; o < n; o++) { const want = A.filter(g => g[c] === SYM[o]).length; if (pA[c * (n + 1) + 1 + o] !== want) freqOK = false; }
    ok(freqOK, 'rule (allele) frequencies');
    const self = PG.pgCompare(pA, P.N, pA, P.N, n);
    ok(Math.abs(self.netFine) < 0.5 && self.profileSimilarity === 1, 'a population compared with itself has ~0 net divergence and profile similarity 1');

    console.log('3. gained / lost rules vs brute force');
    const info = Array.from({length: nc}, (_, c) => ({label: 'c' + c}));
    const UA = {N: P.N, profile: Array.from(pA)}, UB = {N: Q.N, profile: Array.from(pB)}, rc = PG.pgRuleComposition(UA, UB, info, n, {theta: 0.5});
    const freq = (L, c, o) => L.filter(g => g[c] === SYM[o]).length / L.length;
    const gained = [], lost = []; for (let c = 0; c < nc; c++) for (let o = 0; o < n; o++) { const a = freq(A, c, o), b = freq(B, c, o); if (a < 0.5 && b >= 0.5) gained.push(c * n + o); if (a >= 0.5 && b < 0.5) lost.push(c * n + o); }
    ok(rc.gained.map(r => r.c * n + r.o).sort().join() === gained.sort().join() && rc.lost.map(r => r.c * n + r.o).sort().join() === lost.sort().join(), `gained ${gained.length} and lost ${lost.length} alleles at θ = 0.5`);
    const s50 = rc.sets.find(x => x.theta === 0.5); ok(s50.gained === gained.length && s50.lost === lost.length, 'set counts agree with the lists');

    console.log('4. descent flows vs brute force (lineage tracking)');
    const ctx = {n, ncond: nc, t: 3, dominanceTs: [3], minShare: 0.01, maxListed: 30, minLineageOrganisms: 5, captureTicks: res.ticks, K: res.ticks.length, tickIndex: new Map(res.ticks.map((t, k) => [t, k]))};
    const u2 = PG.pgSummarizeUnit({id: 'a', kind: 'checkpoint'}, P, ctx), u3 = PG.pgSummarizeUnit({id: 'b', kind: 'checkpoint'}, Q, ctx);
    const corr = PG.pgCorrespond(u2, u3, ctx);
    ok(!!corr.descent, 'descent computed');
    // brute force: B organism → ancestor at A's tick → its A cluster
    const W2 = u2._work, W3 = u3._work, la = W2.cl.listed.length, lb = W3.cl.listed.length, Tq = ticks[2];
    const clA = new Map(); for (let j = 0; j < P.N; j++) clA.set(P.org.id[j], W2.cl.clusterOfPattern[W2.P.patternOf[P.org.genome[j]]]);
    const D = Array.from({length: lb + 1}, () => new Array(la + 2).fill(0));
    for (let j = 0; j < Q.N; j++) { const id = Q.org.id[j], kb = W3.cl.clusterOfPattern[W3.P.patternOf[Q.org.genome[j]]], a = bruteAncestor(S, id, Tq), ka = a >= 0 && clA.has(a) ? clA.get(a) : -2;
        D[kb < 0 ? lb : kb][ka >= 0 ? ka : ka === -1 ? la : la + 1]++; }
    ok(JSON.stringify(D) === JSON.stringify(corr.descent.flows), 'descent flow matrix');
    // genetic assignment: B organisms join the first A representative within t (the clustering rule), else none
    const hd = (x, y) => { let d = 0; for (let c = 0; c < nc; c++) if (x[c] !== y[c]) d++; return d; };
    const back = Array.from({length: lb + 1}, () => new Array(la + 2).fill(0));
    W3.P.list.forEach((p, i) => { const r = W2.cl.reps.find(x => hd(W2.P.list[x].key, p.key) <= ctx.t), ka = r === undefined ? la + 1 : (W2.cl.clusterOfPattern[r] < 0 ? la : W2.cl.clusterOfPattern[r]), kb = W3.cl.clusterOfPattern[i];
        back[kb < 0 ? lb : kb][ka] += p.count; });
    ok(JSON.stringify(back) === JSON.stringify(corr.flowsBack), 'genetic assignment matrix (first representative within t, by brute force)');
    const fl = PG.pgFounderLineages([u2, u3], ctx, {minShare: 0.05});
    ok(fl && fl.pairs.every(p => p.netDivergence.length === 2), 'founder-lineage trajectories');
    const co = PG.pgCoalescence(u3, ctx);
    const want = co.ticks.map(T => { const s = new Set(); for (let j = 0; j < Q.N; j++) { const a = bruteAncestor(S, Q.org.id[j], T); if (a >= 0) s.add(a); } return s.size; });
    ok(JSON.stringify(co.population) === JSON.stringify(want), `coalescence (distinct ancestors at earlier ticks: ${want.join(', ')})`);

    console.log('5. packing round trip');
    const packed = JSON.parse(JSON.stringify(PG.pgPack(res.pops, nc, n))), unpacked = PG.pgUnpack(packed, res.ticks);
    ok(res.pops.every(p => { const q = unpacked.get(p.tick); return q.keys.join() === p.keys.join() && q.counts.join() === p.counts.join() && q.org.anc.join() === p.org.anc.join() && q.org.tickIndex[0] === p.org.tickIndex[0]; }), 'pack → JSON → unpack is lossless');
    const pk4 = PG.pgUnpack(PG.pgPack([{tick: 1, N: 2, keys: ['RGBY.', '.CMRG'], counts: [1, 1]}], 5, 6), null).get(1);
    ok(pk4.keys.join() === 'RGBY.,.CMRG', 'packing with 6 colours (3 bits)');
}

console.log('6. boundary tiers, segments and the lag contrast');
{
    const T = 60, tick = Array.from({length: T}, (_, i) => (i + 1) * 1000), r = FGEA.mulberry32(3), noise = s => (r() - 0.5) * s;
    const step = i => i < 30 ? 0 : 1;
    const series = {tick, pop: tick.map((_, i) => 0.5 + 0.3 * step(i) + noise(0.02)), colorR: tick.map(() => 0.3 + noise(0.01)), colorG: tick.map(() => 0.3 + noise(0.01)), colorB: tick.map(() => 0.3 + noise(0.01)),
        births: tick.map((_, i) => 100 + 50 * step(i) + noise(4)), deaths: tick.map(() => 80 + noise(4)), turnover: tick.map(() => 0.1 + noise(0.004)), cluster: tick.map(() => 0.5 + noise(0.01))};
    const comp = {tick, piFine: tick.map((_, i) => 40 - 10 * step(i) + noise(0.5)), meanRules: tick.map(() => 30 + noise(0.5))};
    const bd = PG.pgBoundaries({series, samples: null, comp});
    const near30 = bd.boundaries.filter(b => Math.abs(b.index - 29.5) <= 2);
    ok(near30.length === 1 && near30[0].tier === 'corroborated boundary', `a step in population and genetic series → one corroborated boundary (${bd.boundaries.map(b => b.tick + ' ' + b.tier).join('; ')})`);
    ok(bd.boundaries.filter(b => b.tier === 'corroborated boundary').length === 1, 'no other corroborated boundary in flat noise');
    const flat = PG.pgBoundaries({series: {...series, pop: tick.map(() => 0.5 + noise(0.02)), births: tick.map(() => 100 + noise(4))}, samples: null, comp});
    ok(!flat.boundaries.some(b => b.tier === 'corroborated boundary'), 'a change in genetic composition alone is not corroborated');
    ok(JSON.stringify(PG.pgSegments(10, [4, 7])) === JSON.stringify([[0, 3], [4, 6], [7, 9]]), 'segments');
    // profiles drifting slowly, with a jump at sample 20
    const nc = 30, n = 3, profs = [], Ns = [];
    let f = Array.from({length: nc}, () => r());
    for (let i = 0; i < 40; i++) { if (i === 20) f = f.map(() => r()); f = f.map(v => Math.min(1, Math.max(0, v + noise(0.02)))); const N = 500, p = new Float64Array(nc * 4); f.forEach((v, c) => { p[c * 4 + 1] = Math.round(v * N); p[c * 4] = N - Math.round(v * N); }); profs.push(p); Ns.push(N); }
    const lc = PG.pgLagContrast(profs, Ns, n, [20], {shuffles: 100, seed: 2});
    ok(lc.excess > 1 && lc.p < 0.05, `real boundary: excess ${lc.excess.toFixed(2)}, p ${lc.p.toFixed(3)}`);
    const lc2 = PG.pgLagContrast(profs.slice(0, 20), Ns.slice(0, 20), n, [10], {shuffles: 100, seed: 2});
    ok(lc2.p > 0.05, `no boundary in a stationary stretch: excess ${lc2.excess.toFixed(3)}, p ${lc2.p.toFixed(3)}`);
    const sel = PG.pgSelectUnits(tick, {boundaryIndices: [30], ticks: [12345], ranges: [[5000, 9000]], perPhase: 3});
    ok(sel.units.some(u => u.kind === 'phase') && sel.units.filter(u => u.kind === 'phase').length === 2, 'two phase units around one boundary');
    ok(sel.units.find(u => u.id === 'T12000') && sel.units.find(u => u.id === 'R1').ticks.length === 5, 'manual checkpoint snaps to nearest sample; range pools 5 samples');
    ok(sel.units.filter(u => u.kind === 'phase').every(u => u.ticks.every(t => Math.abs(t - 31000) >= 2000)), 'phase units keep a margin (2 samples) from the boundary');
}

console.log('7. cross-run relabeling and parameter checks');
{
    const conds = []; for (let s = 0; s < 3; s++) for (let a = 0; a <= 6; a++) for (let b = 0; a + b <= 6; b++) for (let c = 0; a + b + c <= 6; c++) conds.push([s, a, b, c]);
    const nc = conds.length, n = 3, cs = FGEA.colourSpace(conds, n, false), r = FGEA.mulberry32(5);
    const genomes = Array.from({length: 50}, () => Array.from({length: nc}, () => r() < 0.3 ? Math.floor(r() * n) : -1));
    const popA = {tick: 1, ticks: [1], N: 50, keys: genomes.map(g => keyOf(g)), counts: genomes.map(() => 1)};
    const pi = cs.perms.findIndex(p => p.join() === '1,2,0'), popB = {...popA, keys: genomes.map(g => keyOf(cs.relabelGenome(Int8Array.from(g), pi)))};
    const mk = (name, pop, params) => ({format: 'fgea-phase-genomes-v1', name, n, ncond: nc, conditions: conds, useHistory: false, meta: {params, seed: 1}, series: null,
        units: [{id: 'final', kind: 'checkpoint', N: pop.N, ticks: [1], profile: Array.from(PG.pgProfile(pop, nc, n)), piFine: 1, unique: 50, clusters: {largestShare: 0}, dominance: []}],
        boundaries: {boundaries: [], chosen: [], families: {}}, transitions: [], composition: {tick: [1]}});
    const X = PG.pgCrossRuns([mk('a', popA, {k: 0.1}), mk('b', popB, {k: 0.1})]);
    const p = X.pairs[0];
    // identical populations: between distance counts each organism against its own copy, so net divergence = −within/N
    ok(p.comparable && close(p.relabeledFinalSimilarity, 1) && close(p.finalNetDivergence, -p.withinFinal[0] / 50, 1e-6) && p.rawFinalSimilarity < 0.95, `a relabeled copy is recovered (raw ${p.rawFinalSimilarity.toFixed(3)} → ${p.relabeledFinalSimilarity.toFixed(3)} with ${p.bestPerm})`);
    const Y = PG.pgCrossRuns([mk('a', popA, {k: 0.1}), mk('c', popB, {k: 0.2})]);
    ok(!Y.pairs[0].comparable && Y.pairs[0].paramDiff[0].param === 'k', 'runs with different parameters are not pooled');
    let threw = false; try { PG.pgCrossRuns([mk('a', popA, {}), {...mk('d', popA, {}), n: 4}]); } catch (e) { threw = true; }
    ok(threw, 'different rule spaces are refused');
}

// ── Part 2: real pipeline on a run directory
async function part2() {
    let dir = process.argv[2];
    if (!dir) {
        dir = path.join(os.tmpdir(), 'pg-test-run');
        if (!fs.existsSync(path.join(dir, 'lineage-genomes.hxlg'))) {
            console.log('   making a small instrumented run (seed 11, 4 000 ticks) in ' + dir);
            cp.execFileSync(process.execPath, [path.join(__dirname, 'run.js'), '--seed', '11', '--ticks', '4000', '--out', dir, '--instrument', '--lineageGenomes'], {stdio: 'ignore'});
        }
    }
    const pgj = require('./phase-genomes.js'), quiet = {quiet: true, force: true, allowConcurrent: true, noCsv: true};
    const run = (extra, env = {}) => {
        const out = path.join(dir, 'pg-test-' + Object.values(extra).join('_') + '.json');
        const args = ['analyze', dir, '--out', out, '--quiet', '--force', '--noCsv', '--allowConcurrent', '--ticks', '1000,2000,3000', '--work', path.join(dir, 'pg-test-work-' + (extra.chunk || 'd'))];
        for (const [k, v] of Object.entries(extra)) args.push('--' + k, String(v));
        const r = cp.spawnSync(process.execPath, [path.join(__dirname, 'phase-genomes.js'), ...args], {env: {...process.env, ...env}, encoding: 'utf8'});
        return {status: r.status, out, err: r.stderr};
    };
    console.log('8. pipeline: genealogy capture vs snapshots, chunk sizes, resume');
    const a = run({chunk: 997}), b = run({chunk: 50000});
    ok(a.status === 0 && b.status === 0, 'pipeline runs (chunk 997 and 50 000)' + (a.status || b.status ? ': ' + a.err + b.err : ''));
    const A = JSON.parse(fs.readFileSync(a.out, 'utf8')), B = JSON.parse(fs.readFileSync(b.out, 'utf8'));
    ok(A.capture.crossCheck.length > 0 && A.capture.crossCheck.every(r => r.identical), `genealogy populations equal the snapshots at all ${A.capture.crossCheck.length} capture ticks`);
    const strip = R => JSON.stringify({u: R.units, m: R.matrix, p: R.pairs, pop: R.populations});
    ok(strip(A) === strip(B), 'results identical for chunk sizes 997 and 50 000');
    // interrupted capture, resumed with another chunk size
    const work = path.join(dir, 'pg-test-work-resume'); fs.rmSync(work, {recursive: true, force: true});
    const outR = path.join(dir, 'pg-test-resume.json'), base = ['analyze', dir, '--out', outR, '--quiet', '--force', '--noCsv', '--allowConcurrent', '--ticks', '1000,2000,3000', '--work', work];
    const r1 = cp.spawnSync(process.execPath, [path.join(__dirname, 'phase-genomes.js'), ...base, '--chunk', '20011'], {env: {...process.env, FGEA_FAIL_AFTER_CHUNKS: '3'}, encoding: 'utf8'});
    const r2 = cp.spawnSync(process.execPath, [path.join(__dirname, 'phase-genomes.js'), ...base, '--chunk', '33333'], {encoding: 'utf8'});
    ok(r1.status === 75 && r2.status === 0, `stopped after 3 chunks (exit ${r1.status}) and resumed (exit ${r2.status})`);
    if (r2.status === 0) ok(strip(JSON.parse(fs.readFileSync(outR, 'utf8'))) === strip(A), 'resumed capture gives identical results');
    // snapshots-only path gives the same genome statistics (no lineage)
    const s = run({source: 'snapshots'}), Sx = JSON.parse(fs.readFileSync(s.out, 'utf8'));
    const gstats = R => JSON.stringify(R.units.map(u => [u.id, u.N, u.unique, u.piFine, +u.effGenomes.toPrecision(10), u.profile, u.clusters.clusters, u.dominance]));   // effGenomes: summation order
    ok(s.status === 0 && gstats(Sx) === gstats(A), 'snapshot and genealogy sources give identical genome statistics');
    ok(Sx.units.every(u => !u.lineage) && A.units.every(u => u.lineage), 'lineage only from the genealogy');
    console.log('9. page path: .hxlg read in chunks in memory (as functional-analyzer.html) equals the command line');
    {
        const hx = path.join(dir, 'lineage-genomes.hxlg'), blob = await fs.openAsBlob(hx);
        const cli = run({boundaries: 'none', source: 'genealogy'}), C = JSON.parse(fs.readFileSync(cli.out, 'utf8'));
        const bundle = await FGEA.readHxlgBlob(blob, {name: 'lineage-genomes.hxlg', chunk: 40000});
        const P = await PG.pgAnalyzeHxlg(blob, bundle, {boundaryTier: 'none', ticks: [1000, 2000, 3000]}, {chunk: 7919});
        const ustats = R => JSON.stringify(R.units.map(u => [u.id, u.ticks, u.N, u.unique, u.piFine, u.piPresence, u.profile, u.clusters, u.dominance, u.lineage, u.coalescence]));
        ok(cli.status === 0, 'command line with --boundaries none runs' + (cli.status ? ': ' + cli.err : ''));
        ok(JSON.stringify(P.units.map(u => u.id)) === JSON.stringify(C.units.map(u => u.id)), 'same units: ' + P.units.map(u => u.id).join(', '));
        ok(JSON.stringify(P.populations) === JSON.stringify(C.populations), 'identical captured populations (organism, founder, parent, ancestor ids and genomes)');
        ok(ustats(PG.roundDeep(P)) === ustats(PG.roundDeep(C)), 'identical unit statistics, clusters, lineage and coalescence');
        // re-analysis of the stored result with the same settings reproduces it; uncaptured ticks are left out, never moved
        const Re = PG.pgReanalyze(C, {boundaryTier: 'none', ticks: [1000, 2000, 3000], analysis: {}});
        ok(ustats(PG.roundDeep(Re)) === ustats(PG.roundDeep(C)), 're-analysis with the same settings reproduces the units');
        const unc = 2000, C2 = {...C}, pops2 = PG.pgUnpack(C.populations, C.captureTicks); pops2.delete(unc);   // as if tick 2000 had not been captured
        Object.defineProperty(C2, '_pops', {value: pops2, enumerable: false, configurable: true});
        const Re2 = PG.pgReanalyze(C2, {boundaryTier: 'none', ticks: [1000, unc], analysis: {t: 16}});
        ok(Re2.units.some(u => u.id === 'T1000') && !Re2.units.some(u => u.id === 'T' + unc) && Re2.notes.some(x => x.includes('T' + unc)) && Re2.config.t === 16 && Re2.config.boundaryTier === 'none', `sample tick ${unc} (not captured) left out and reported; t = 16 applied`);
    }
    console.log('10. clustering equals analysis/genome-clusters.js');
    const snaps = require('./storage/local.js').readSnapshots(dir), last = snaps[snaps.length - 1];
    for (const t of [4, 8, 16]) {
        const pats = GC.groupPatterns(last.genomes), lab = GC.representativeClusters(pats, t), sizes = new Map(); lab.forEach((l, i) => sizes.set(l, (sizes.get(l) || 0) + pats[i].count));
        const pop = PG.pgFromSnapshot(last), P = PG.pgPatterns(pop, pop.keys[0].length), mine = PG.pgRepresentatives(P, t), ms = new Map(); mine.label.forEach((l, i) => ms.set(l, (ms.get(l) || 0) + P.list[i].count));
        const sameOrder = pats.every((p, i) => p.key === P.list[i].key), sameLabels = lab.every((l, i) => l === mine.label[i]);
        ok(sameOrder && sameLabels && [...sizes.values()].sort((x, y) => y - x).join() === [...ms.values()].sort((x, y) => y - x).join(), `representative clusters at t = ${t}: ${ms.size} clusters, identical labels`);
    }
    const u = A.units.find(x => x.id === 'final');
    let piOK = true; { const snap = snaps.find(x => x.tick === u.ticks[0]); const pop = PG.pgFromSnapshot(snap); const w = PG.pgWithin(PG.pgProfile(pop, pop.keys[0].length, A.n), pop.N, A.n); piOK = close(w.fine, u.piFine, 1e-5); }
    ok(piOK, 'final unit diversity equals a direct computation from the snapshot');
    for (const f of fs.readdirSync(dir)) if (f.startsWith('pg-test-')) fs.rmSync(path.join(dir, f), {recursive: true, force: true});
}

part2().then(() => {
    console.log(`\n${passed} passed, ${failed} failed`);
    process.exit(failed ? 1 : 0);
}).catch(e => { console.error(e); process.exit(1); });
