// Checks for the Functional Genome Evolution Analyzer: rule instrumentation (instrumentation.js),
// the headless sim loader (sim.js), checkpoints (checkpoint.js), ablation experiments
// (experiment.js) and the analysis core (fgea-core.js).
// Expected numbers in small hand-built cases are worked out in the comments next to them;
// larger cases compare the instrumentation with an independent recount from simulation state
// or from the genealogy file.
// usage: node analysis/test-fgea.js
const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const crypto = require('crypto');
const {createSim} = require('./sim.js');
const checkpoint = require('./checkpoint.js');
const experiment = require('./experiment.js');
const FGEA = require('./fgea-core.js');
const OrganismLog = require('../organismlog.js');

const T0 = Date.now();
let passed = 0;
const ok = (name) => { passed++; console.log('ok  ' + name); };
const close = (a, b, msg, eps = 1e-9) => assert.ok(Math.abs(a - b) <= eps, `${msg}: ${a} != ${b}`);
const A = a => Array.from(a);   // VM-realm typed arrays -> plain arrays for deepStrictEqual
// Objects built inside a sim's VM context have that context's Array prototype, which deepStrictEqual
// treats as different; a JSON round trip (what activity.jsonl / worker messages do) normalises them.
const J = x => JSON.parse(JSON.stringify(x));
const sumArr = a => { let s = 0; for (const v of a) s += v; return s; };

// Independent condition index, from the definition in hexca.js _buildConditions: conditions are
// enumerated self colour (then previous colour with history rules) outermost, then the count
// tuples (c_0..c_{n-1}, Σ ≤ 6) in lexicographic order with c_0 outermost. The number of tuples
// of length L with sum ≤ m is C(m+L, L), so the rank of a tuple is the number of tuples that
// start with a smaller value in the first position where they differ.
function binom(a, b) { let r = 1; for (let i = 1; i <= b; i++) r = r * (a - b + i) / i; return Math.round(r); }
function condIndex(n, self, counts, prev) {
    const T = binom(6 + n, n);
    let rank = 0, rem = 6;
    for (let d = 0; d < n; d++) {
        const L = n - d - 1;
        for (let v = 0; v < counts[d]; v++) rank += binom(rem - v + L, L);
        rem -= counts[d];
    }
    return (prev === undefined ? self : self * n + prev) * T + rank;
}
// Count living carriers per condition (and per condition × output) straight from the genomes.
function recountCarriers(h) {
    const {N, ncond, n, color, genomes} = h, car = new Int32Array(ncond), out = new Int32Array(ncond * n);
    for (let i = 0; i < N; i++) if (color[i] !== -1) for (let c = 0; c < ncond; c++) { const g = genomes[i * ncond + c]; if (g !== -1) { car[c]++; out[c * n + g]++; } }
    return {car, out};
}
function liveIds(h) { const ids = []; for (let i = 0; i < h.N; i++) if (h.color[i] !== -1) ids.push(h.organismId[i]); return ids.sort((a, b) => a - b); }
function gauss(r) { let u = 0; while (u === 0) u = r(); return Math.sqrt(-2 * Math.log(u)) * Math.cos(2 * Math.PI * r()); }
const STATE = ['color', 'genomes', 'organismId', 'counter', 'mtf'];

// ================================================================ 1. instrumentation does not alter behaviour
{
    const settings = [
        ['default', {gridCols: 40, gridRows: 30}],
        ['asyncUpdate', {gridCols: 40, gridRows: 30, asyncUpdate: true}],
        ['historyRules', {gridCols: 40, gridRows: 30, historyRules: true}],
        ['n=4', {gridCols: 40, gridRows: 30, n: 4}],
    ];
    for (const [name, params] of settings) {
        const plain = createSim({seed: 21, params}), inst = createSim({seed: 21, params, instrument: true});
        assert.ok(inst.instr && !plain.instr);
        let compared = 0;
        for (let t = 1; t <= 600; t++) {
            plain.step(); inst.step();
            if (t % 100 !== 0) continue;
            for (const k of STATE) assert.deepStrictEqual(A(inst.hexca[k]), A(plain.hexca[k]), `${name}: ${k} differs at tick ${t}`);
            assert.strictEqual(inst.rng.get(), plain.rng.get(), `${name}: rng state differs at tick ${t}`);
            inst.instr.flush();   // flushing must not matter either
            compared++;
        }
        assert.ok(plain.hexca.currentStats.liveCount > 0, name + ': population survived (comparison is meaningful)');
        assert.ok(plain.hexca.log.length > plain.hexca.log.founder.filter((f, id) => id < plain.hexca.log.length && plain.hexca.log.parent[id] < 0).length, name + ': births happened');
        ok(`instrumentation is read-only (${name}): colours, genomes, ids, energy, MTF and RNG identical at ${compared} checks over 600 ticks`);
    }
}

// ================================================================ 2a. condition index definition
{
    // n=3 hand values: (0,0,0) is the first tuple -> rank 0; (0,0,1) -> 1; (0,1,0) comes after the 7
    // tuples (0,0,0..6) -> 7; (1,0,0) after all 28 tuples starting with 0 (Σ_{b=0..6} (7−b) = 28) -> 28;
    // (1,1,0) after those 28, then (1,0,0..5) = 6 -> 34. 84 tuples per own colour, 252 conditions.
    assert.strictEqual(condIndex(3, 0, [0, 0, 0]), 0);
    assert.strictEqual(condIndex(3, 0, [0, 0, 1]), 1);
    assert.strictEqual(condIndex(3, 0, [0, 1, 0]), 7);
    assert.strictEqual(condIndex(3, 1, [1, 0, 0]), 112);
    assert.strictEqual(condIndex(3, 1, [1, 1, 0]), 118);
    assert.strictEqual(condIndex(3, 2, [1, 0, 0]), 196);
    for (const params of [{n: 3}, {n: 4}, {n: 3, historyRules: true}]) {
        const h = createSim({seed: 1, params: Object.assign({gridCols: 4, gridRows: 4, initialDensity: 0}, params)}).hexca;
        assert.strictEqual(h.ncond, (params.historyRules ? h.n * h.n : h.n) * binom(6 + h.n, h.n));
        h.conditions.forEach((cond, i) => {
            const idx = params.historyRules ? condIndex(h.n, cond[0], cond.slice(2), cond[1]) : condIndex(h.n, cond[0], cond.slice(1));
            assert.strictEqual(idx, i);
        });
    }
    ok('condition index: hand values (n=3) and the independent formula match hexca.conditions for n=3, n=4, history rules');
}

// ================================================================ 2b. rule activation and exposure on a hand-built grid
{
    // 4×4 torus, n=3, no randomness that matters (pDeath, mutation, atrophy and insertion all 0), k=1.
    // Cell index i = col*4 + row. Even columns: neighbours (0,-1)(+1,-1)(+1,0)(0,+1)(-1,0)(-1,-1);
    // odd columns: (0,-1)(+1,0)(+1,+1)(0,+1)(-1,+1)(-1,0).
    //   A (0,0) i=0  colour R. Neighbours cells 3,7,4,1,12,15 -> only B (4) alive, G  -> cond (R|0,1,0) = 7
    //   B (1,0) i=4  colour G. Neighbours 7,8,9,5,1,0   -> only A, R          -> cond (G|1,0,0) = 84+28 = 112
    //   C (2,2) i=10 colour B. Neighbours 9,13,14,11,6,5 -> only D (14), R    -> cond (B|1,0,0) = 168+28 = 196
    //   D (3,2) i=14 colour R. Neighbours 13,2,3,15,11,10 -> only C, B        -> cond (R|0,0,1) = 1
    // Genomes: A: 7→G + 9 filler rules (200..208 → R), size 10, energy counter 9.
    //          B: 112→G (self-loop), size 1.   C: 196→R + 19 fillers (220..238), size 20, counter 0.
    //          D: only 2→R, so it has no rule for condition 1 and dies (rule death).
    // MTF lists start [own, others ascending]: A [R,G,B] -> G at depth 1 -> energy 1, counter 10 =
    // threshold k·size = 10 -> queued (depth min(1,5) = 1), offspring placed in an empty neighbour.
    // C [B,R,G] -> R at depth 1 -> energy 1, counter 1 < 20 -> not queued. B: self-loop, energy 0.
    const P = {gridCols: 4, gridRows: 4, initialDensity: 0, pDeath: 0, mutationRate: 0, positiveRate: 0,
        localAtrophyRate: 0, globalAtrophyRate: 0, k: 1, coherenceBonus: 0};
    const sim = createSim({seed: 5, params: P}), h = sim.hexca, n = 3, ncond = h.ncond;
    assert.strictEqual(h.log.length, 0);
    const range = (a, b) => Array.from({length: b - a + 1}, (_, k) => a + k);
    const cells = [
        {i: 0, col: 0, colour: 0, rules: [[7, 1], ...range(200, 208).map(c => [c, 0])], counter: 9},
        {i: 4, col: 1, colour: 1, rules: [[112, 1]], counter: 0},
        {i: 10, col: 2, colour: 2, rules: [[196, 0], ...range(220, 238).map(c => [c, 0])], counter: 0},
        {i: 14, col: 3, colour: 0, rules: [[2, 0]], counter: 0},
    ];
    cells.forEach((cell, id) => {
        const {i, colour} = cell;
        h.color[i] = colour; h.organismId[i] = id; h.ancestorId[i] = id; h.parentId[i] = -1; h.birthTick[i] = 0;
        const g = new Int8Array(ncond).fill(-1); for (const [c, o] of cell.rules) g[c] = o;
        h.genomes.set(g, i * ncond); h.genomeSize[i] = cell.rules.length; h.counter[i] = cell.counter;
        h.mtf[i * n] = colour; let s = 1; for (let k = 0; k < n; k++) if (k !== colour) h.mtf[i * n + s++] = k;
        h.log.add(id, -1, id, 0, g, null);
    });
    h.nextOrganismId = 4; h.nextAncestorId = 4;
    // Sanity: the simulation's own lookup agrees with the hand-computed conditions.
    const key = (s, cnt) => ((s * 7 + cnt[0]) * 7 + cnt[1]) * 7 + cnt[2];
    assert.strictEqual(h.condLookup[key(0, [0, 1, 0])], 7);
    assert.strictEqual(h.condLookup[key(1, [1, 0, 0])], 112);
    assert.strictEqual(h.condLookup[key(2, [1, 0, 0])], 196);
    assert.strictEqual(h.condLookup[key(0, [0, 0, 1])], 1);
    const instr = sim.attachInstrumentation();
    assert.strictEqual(instr.carriers[7], 1); assert.strictEqual(instr.carriers[2], 1);
    sim.step();
    const r = instr.flush(), F = r.fields, S = r.scalars;
    const only = (arr, map, what) => { for (let c = 0; c < ncond; c++) assert.strictEqual(arr[c], map[c] || 0, `${what}[${c}]`); };
    only(F.exposure, {7: 1, 112: 1, 196: 1, 1: 1}, 'exposure');
    only(F.distinctExposed, {7: 1, 112: 1, 196: 1, 1: 1}, 'distinctExposed');
    only(F.activation, {7: 1, 112: 1, 196: 1}, 'activation');
    only(F.distinctActivators, {7: 1, 112: 1, 196: 1}, 'distinctActivators');
    only(F.fatal, {1: 1}, 'fatal');
    only(F.transition, {7: 1, 196: 1}, 'transition');
    only(F.energy, {7: 1, 196: 1}, 'energy');
    only(F.trigger, {7: 1}, 'trigger');
    only(F.trigSuccess, {7: 1}, 'trigSuccess');
    only(F.followed, {}, 'followed (nothing executed before tick 0)');
    // Outputs: (7 → G), (112 → G), (196 → R); flat index c*n + output.
    const outExp = {}; outExp[7 * n + 1] = 1; outExp[112 * n + 1] = 1; outExp[196 * n + 0] = 1;
    for (let q = 0; q < ncond * n; q++) assert.strictEqual(r.output[q], outExp[q] || 0, 'output ' + q);
    assert.deepStrictEqual([S.births, S.ruleDeaths, S.randomDeaths, S.transitions, S.energy, S.reproQueued, S.reproSuccess, S.ticks],
        [1, 1, 0, 2, 2, 1, 1, 1]);
    // Inheritance: the child copies A's 10 rules unchanged (all mutation rates 0).
    const aRules = [7, ...range(200, 208)];
    only(F.transmissions, Object.fromEntries(aRules.map(c => [c, 1])), 'transmissions');
    only(F.unchanged, Object.fromEntries(aRules.map(c => [c, 1])), 'unchanged');
    assert.strictEqual(sumArr(F.outputChanged) + sumArr(F.lostPoint) + sumArr(F.gainedPoint) + sumArr(F.pointEvents), 0);
    // D's completed lifetime: lifespan 0, no offspring, carried rule 2, never fired anything.
    assert.deepStrictEqual([S.deaths, S.lifespanDead, S.offspringOfDead, S.censoredDeaths], [1, 0, 0, 0]);
    only(F.carriedDeaths, {2: 1}, 'carriedDeaths'); only(F.firedDeaths, {}, 'firedDeaths');
    // Carriers after the tick: A and its child carry A's rules (2 each), B and C one each, D's rule none.
    const carExp = {112: 1}; for (const c of aRules) carExp[c] = 2; for (const c of [196, ...range(220, 238)]) carExp[c] = 1;
    only(r.carriers, carExp, 'carriers'); only(F.carrierTicks, carExp, 'carrierTicks');
    assert.strictEqual(S.liveTicks, 4);   // A, B, C, child
    const child = h.organismId.indexOf(4);
    assert.ok([3, 7, 1, 12, 15].includes(child), 'child placed in an empty neighbour of A');
    assert.strictEqual(h.color[child], 0, 'child takes the parent\'s colour from before its transition (R)');
    // Tick 2: A (now G) sees B (G) and its R child: cond (G|1,1,0) = 84+34 = 118; A has no rule there and
    // dies, so ruleDeathNext[7] = 1. A, B and C each executed a rule last tick -> followed 7, 112, 196 = 1.
    sim.step();
    const r2 = instr.flush();
    only(r2.fields.followed, {7: 1, 112: 1, 196: 1}, 'followed');
    assert.strictEqual(r2.fields.ruleDeathNext[7], 1);
    assert.ok(r2.fields.fatal[118] >= 1);
    assert.strictEqual(h.color[0], -1);
    ok('hand-built 4×4 grid: exposure, activation, fatal, transitions, energy, outputs, trigger, inheritance, deaths and carriers match hand counts');
}

// ================================================================ shared real run (tests 2c, 3, 4, 6)
// 40×30 grid, default rules and mutation, 400 ticks, instrumentation from tick 0, records every 100.
const RUN = (() => {
    const sim = createSim({seed: 11, params: {gridCols: 40, gridRows: 30, reportingPeriod: 100}, instrument: true});
    const h = sim.hexca, instr = sim.instr;
    const records = [], snaps = [];
    // processed = living cells at the start of each tick (each encounters exactly one condition).
    let manualCarrierTicks = new Float64Array(h.ncond), manualLive = 0, carrierMismatch = 0, processed = 0, liveBefore = A(h.color).filter(c => c !== -1).length;
    const windows = [];
    for (let t = 1; t <= 400; t++) {
        processed += liveBefore;
        sim.step();
        liveBefore = h.currentStats.liveCount;
        const {car, out} = recountCarriers(h);
        for (let c = 0; c < h.ncond; c++) { if (car[c] !== instr.carriers[c]) carrierMismatch++; manualCarrierTicks[c] += car[c]; }
        for (let q = 0; q < out.length; q++) if (out[q] !== instr.carrierOut[q]) carrierMismatch++;
        manualLive += h.currentStats.liveCount;
        if (h.tick % 100 === 0) {
            const rec = J(instr.flush()); rec.tick = h.tick;
            records.push(rec);
            windows.push({processed, carrierTicks: manualCarrierTicks, liveTicks: manualLive, recount: {car: A(car), out: A(out)}});
            processed = 0; manualCarrierTicks = new Float64Array(h.ncond); manualLive = 0;
            snaps.push({tick: h.tick, carriers: A(car), carrierOut: A(out), live: liveIds(h)});
        }
    }
    const buf = h.log.toArrayBuffer({exportedAtTick: h.tick, n: h.n, conditions: h.conditions});
    return {sim, h, records, snaps, windows, carrierMismatch, log: OrganismLog.parse(buf)};
})();

// ================================================================ 2c. instrumentation invariants on a real run
{
    const {records, windows, carrierMismatch} = RUN;
    assert.strictEqual(carrierMismatch, 0, 'instr.carriers / carrierOut equal a recount from living genomes after every tick');
    let births = 0;
    records.forEach((r, k) => {
        const F = r.fields, S = r.scalars, w = windows[k];
        assert.strictEqual(sumArr(F.activation) + sumArr(F.fatal), sumArr(F.exposure), 'Σactivation + Σfatal = Σexposure');
        assert.strictEqual(sumArr(F.exposure), w.processed, 'Σexposure = living cells processed (live count at the start of each tick)');
        assert.strictEqual(sumArr(F.fatal), S.ruleDeaths, 'Σfatal = rule deaths');
        assert.strictEqual(sumArr(F.trigger), S.reproQueued, 'Σtrigger = reproductions queued');
        assert.strictEqual(sumArr(F.trigSuccess), S.reproSuccess); assert.strictEqual(S.reproSuccess, S.births);
        assert.strictEqual(S.reproQueued, S.reproSuccess + S.reproNoSpace + S.reproParentDied + S.reproTargetTaken);
        assert.strictEqual(sumArr(F.transition), S.transitions); assert.strictEqual(sumArr(F.energy), S.energy);
        assert.strictEqual(sumArr(r.output), sumArr(F.activation));
        assert.deepStrictEqual(r.carriers, w.recount.car); assert.deepStrictEqual(r.carrierOut, w.recount.out);
        assert.deepStrictEqual(r.fields.carrierTicks, A(w.carrierTicks)); assert.strictEqual(S.liveTicks, w.liveTicks);
        births += S.births;
        assert.ok(S.births > 0 && S.ruleDeaths > 0, 'window has births and deaths');
    });
    const founders = A(RUN.log.parent).filter(p => p < 0).length;
    assert.strictEqual(births, RUN.log.parent.length - founders, 'instrumented births = organisms born in the log');
    ok(`real run invariants over ${records.length} windows: Σact+Σfatal=Σexposure, Σfatal=ruleDeaths, Σtrigger=queued, ΣtrigSuccess=reproSuccess=births, carriers = recount every tick`);
}

// ================================================================ 3. rule prevalence
{
    // Hand-made records, ncond 2, n 2. carrierTicks summed: [30+40, 5+15] = [70, 20]; liveTicks 50+50 = 100
    // -> prevalence [0.7, 0.2]. Carriers come from the last record: [4, 2], liveEnd 6 -> share 4/6, 2/6.
    // activation [6+5, 0+2] = [11, 2], exposure [8+5, 1+2] = [13, 3] -> coverage 11/13, 2/3;
    // activation share 11/13, 2/13; usage rate 11/70, 2/20. Outputs c0 [4+5, 2+0] = [9, 2], c1 [1, 1].
    // carrierOut (last record) c0 [4, 0] -> majority R, agreement 1; c1 [1, 1] -> tie, first (R), 0.5.
    const names = RUN.sim.classes.RuleInstrumentation.CONDITION_FIELDS, scal = RUN.sim.classes.RuleInstrumentation.SCALAR_FIELDS;
    const rec = (tickStart, tickEnd, f, s, extra) => {
        const fields = {}; for (const k of names) fields[k] = f[k] || [0, 0];
        const scalars = {}; for (const k of scal) scalars[k] = s[k] || 0;
        return Object.assign({tickStart, tickEnd, fields, scalars}, extra);
    };
    const recs = [
        rec(0, 10, {carrierTicks: [30, 5], activation: [6, 0], exposure: [8, 1], fatal: [2, 1]}, {liveTicks: 50, ticks: 10},
            {carriers: [3, 0], carrierOut: [2, 1, 0, 0], liveEnd: 5, output: [4, 2, 0, 0]}),
        rec(10, 20, {carrierTicks: [40, 15], activation: [5, 2], exposure: [5, 2]}, {liveTicks: 50, ticks: 10},
            {carriers: [4, 2], carrierOut: [4, 0, 1, 1], liveEnd: 6, output: [5, 0, 1, 1]}),
    ];
    const info = FGEA.conditionInfo([[0, 0, 0], [1, 1, 0]], 2, false);
    const agg = FGEA.aggregateActivity(recs);
    assert.deepStrictEqual([agg.ncond, agg.n, agg.records, agg.tickStart, agg.tickEnd, agg.liveEnd], [2, 2, 2, 0, 20, 6]);
    const t = FGEA.ruleActivityTable(agg, {info});
    close(t[0].prevalence, 0.7, 'prevalence c0'); close(t[1].prevalence, 0.2, 'prevalence c1');
    close(t[0].carrierShareEnd, 4 / 6, 'share c0'); close(t[1].carrierShareEnd, 2 / 6, 'share c1');
    close(t[0].coverage, 11 / 13, 'coverage c0'); close(t[1].coverage, 2 / 3, 'coverage c1');
    close(t[0].activationShare, 11 / 13, 'activationShare'); close(t[1].usageRate, 0.1, 'usageRate c1'); close(t[0].usageRate, 11 / 70, 'usageRate c0');
    close(t[0].fatalShare, 2 / 13, 'fatalShare');
    assert.deepStrictEqual(t[0].outputs, [9, 2]); assert.deepStrictEqual(t[1].outputs, [1, 1]);
    assert.deepStrictEqual([t[0].majorityOutput, t[0].outputAgreement, t[1].majorityOutput, t[1].outputAgreement], [0, 1, 0, 0.5]);
    assert.strictEqual(t[0].transitionShare, 0); assert.strictEqual(t[1].trigSuccessRate, null, 'no triggers -> null, not 0 or NaN');
    // Window selection: only the second record -> prevalence 40/50, 15/50.
    const t2 = FGEA.ruleActivityTable(FGEA.aggregateActivity(recs, {fromTick: 10}), {info});
    close(t2[0].prevalence, 0.8, 'window prevalence'); close(t2[1].prevalence, 0.3, 'window prevalence c1');
    assert.strictEqual(FGEA.aggregateActivity(recs, {fromTick: 50}), null);
    ok('prevalence: aggregateActivity + ruleActivityTable on hand-made records (prevalence, coverage, usage, majority output, windows)');

    // Real run: prevalence from the analysis = carrier-ticks / live-ticks recounted from genomes each tick.
    const aggR = FGEA.aggregateActivity(RUN.records), infoR = FGEA.conditionInfo(RUN.h.conditions, 3, false);
    const rows = FGEA.ruleActivityTable(aggR, {info: infoR});
    let ct = new Float64Array(RUN.h.ncond), lt = 0;
    for (const w of RUN.windows) { for (let c = 0; c < ct.length; c++) ct[c] += w.carrierTicks[c]; lt += w.liveTicks; }
    rows.forEach((row, c) => close(row.prevalence, ct[c] / lt, 'real prevalence ' + c, 1e-12));
    const last = RUN.snaps[RUN.snaps.length - 1];
    rows.forEach((row, c) => assert.strictEqual(row.carriers, last.carriers[c]));
    assert.ok(rows.some(r => r.prevalence > 0.5) && rows.some(r => r.prevalence > 0 && r.prevalence < 0.5));
    const pri = FGEA.priorityScores(rows);
    assert.ok(pri.every(p => p.score === null || (p.score >= 0 && p.score <= 1)));
    ok('prevalence on the real run equals carrier-ticks / live-ticks recounted from living genomes; carriers equal the final recount');
}

// ================================================================ 4. parent-child comparison and mutation detection
{
    // parent [R, ., G, B, .], child [R, G, ., R, .]:
    //   c0 R→R inherited; c1 .→G gained; c2 G→. lost; c3 B→R output changed; c4 .→. nothing.
    const r = FGEA.compareParentChild(Int8Array.from([0, -1, 1, 2, -1]), Int8Array.from([0, 1, -1, 0, -1]));
    assert.deepStrictEqual(r, {inherited: [0], gained: [1], lost: [2], outputChanged: [3]});
    assert.deepStrictEqual(FGEA.compareParentChild(Int8Array.from([-1, -1]), Int8Array.from([-1, -1])), {inherited: [], gained: [], lost: [], outputChanged: []});
    assert.deepStrictEqual(FGEA.compareParentChild(Int8Array.from([1, 2]), Int8Array.from([1, 2])), {inherited: [0, 1], gained: [], lost: [], outputChanged: []});
    ok('compareParentChild: hand cases (inherited / gained / lost / output changed / nothing)');

    // Real run: per condition, instrumented inheritance counts = counts from parent/child genomes in the .hxlg.
    const L = RUN.log, ncond = RUN.h.ncond, n = 3, len = L.parent.length;
    const G = new Int8Array(len * ncond);
    const hand = {transmissions: new Int32Array(ncond), unchanged: new Int32Array(ncond), outputChanged: new Int32Array(ncond), lost: new Int32Array(ncond), gained: new Int32Array(ncond)};
    let edges = 0;
    for (let id = 0; id < len; id++) {
        const p = L.parent[id];
        if (p >= 0) G.copyWithin(id * ncond, p * ncond, (p + 1) * ncond); else G.fill(-1, id * ncond, (id + 1) * ncond);
        for (let d = L.deltaStart[id]; d < L.deltaStart[id + 1]; d++) G[id * ncond + L.deltaCond[d]] = L.deltaVal[d];
        if (p < 0) continue;
        edges++;
        const cmp = FGEA.compareParentChild(G.subarray(p * ncond, (p + 1) * ncond), G.subarray(id * ncond, (id + 1) * ncond));
        for (const c of cmp.inherited) { hand.transmissions[c]++; hand.unchanged[c]++; }
        for (const c of cmp.lost) { hand.transmissions[c]++; hand.lost[c]++; }
        for (const c of cmp.outputChanged) { hand.transmissions[c]++; hand.outputChanged[c]++; }
        for (const c of cmp.gained) hand.gained[c]++;
    }
    // genomeOf (replay from founder) agrees with the forward replay for a sample of ids.
    for (let id = 0; id < len; id += 97) { assert.deepStrictEqual(A(FGEA.genomeOf(L, id, ncond)), A(G.subarray(id * ncond, (id + 1) * ncond))); assert.deepStrictEqual(A(L.genomeOf(id)), A(G.subarray(id * ncond, (id + 1) * ncond))); }
    // Living genomes at export equal the simulation's genomes.
    const h = RUN.h;
    for (let i = 0; i < h.N; i++) if (h.color[i] !== -1) { const id = h.organismId[i]; assert.deepStrictEqual(A(G.subarray(id * ncond, (id + 1) * ncond)), A(h.genomes.subarray(i * ncond, (i + 1) * ncond))); }
    const agg = FGEA.aggregateActivity(RUN.records), F = agg.fields;
    const instr = {transmissions: F.transmissions, unchanged: F.unchanged, outputChanged: F.outputChanged,
        lost: F.lostPoint.map((v, c) => v + F.lostAtrophyLocal[c] + F.lostAtrophyGlobal[c]), gained: F.gainedPoint.map((v, c) => v + F.gainedPositive[c])};
    for (const k of Object.keys(hand)) assert.deepStrictEqual(A(instr[k]), A(hand[k]), 'instrumented ' + k + ' per condition = .hxlg');
    const evo = FGEA.evolutionFromLog(L, {ncond, n, exportTick: h.tick, windowTicks: 100});
    for (const k of Object.keys(hand)) assert.deepStrictEqual(evo.rows.map(r => r[k]), A(hand[k]), 'evolutionFromLog ' + k + ' per condition = .hxlg');
    assert.strictEqual(evo.edges, edges);
    // Window series sum to the totals.
    for (const k of ['transmissions', 'unchanged', 'lost', 'gained', 'outputChanged']) assert.strictEqual(sumArr(evo.series[k]), sumArr(hand[k]));
    const tot = k => sumArr(hand[k]);
    assert.ok(tot('lost') > 0 && tot('gained') > 0 && tot('outputChanged') > 0, 'mutations of every kind happened');
    // Every point event produced a change or a no-op re-draw; all losses/gains have a mechanism.
    assert.ok(sumArr(F.pointEvents) >= sumArr(F.lostPoint) + sumArr(F.gainedPoint));
    ok(`mutation detection: instrumented gains/losses/output changes/transmissions = .hxlg deltas = evolutionFromLog, per condition (${edges} births; ${tot('transmissions')} transmissions, ${tot('lost')} lost, ${tot('gained')} gained, ${tot('outputChanged')} output changes)`);
}

// ================================================================ 5. rule inheritance on a hand-built log
{
    // ncond 5, n 2 (colours 0, 1). Genomes (c0..c4), births, deaths:
    //   id0 founder 0: [0, ., 1, ., 1]  born 0, dies 3
    //   id1 founder 1: [0, ., ., 1, .]  born 0, alive
    //   id2 ← 0:       [0, 1, 1, ., 1]  born 1, dies 4   (c1 gained)
    //   id3 ← 0:       [1, ., ., ., 1]  born 2, dies 5   (c0 0→1 output changed, c2 lost)
    //   id4 ← 1:       [0, 1, ., 1, 1]  born 2, alive    (c1 gained independently; c4 gained = founder 0's allele by mutation)
    //   id5 ← 2:       [0, 1, 1, ., 1]  born 3, alive    (exact copy)
    // Export tick 10: alive = {1, 4, 5}.
    const NC = 5;
    const log = new OrganismLog(NC);
    const g = a => Int8Array.from(a);
    const G = [g([0, -1, 1, -1, 1]), g([0, -1, -1, 1, -1]), g([0, 1, 1, -1, 1]), g([1, -1, -1, -1, 1]), g([0, 1, -1, 1, 1]), g([0, 1, 1, -1, 1])];
    const par = [-1, -1, 0, 0, 1, 2], fnd = [0, 1, 0, 0, 1, 0], birth = [0, 0, 1, 2, 2, 3], death = [3, -1, 4, 5, -1, -1];
    for (let id = 0; id < 6; id++) { log.add(id, par[id], fnd[id], birth[id], G[id], par[id] < 0 ? null : G[par[id]]); if (death[id] >= 0) log.recordDeath(id, death[id]); }
    log.recordDeath(0, 9);   // only the first death counts
    const L = OrganismLog.parse(log.toArrayBuffer({}));
    for (let id = 0; id < 6; id++) assert.deepStrictEqual(A(FGEA.genomeOf(L, id, NC)), A(G[id]));
    assert.deepStrictEqual(FGEA.aliveAt(L, 10), [1, 4, 5]);
    const evo = FGEA.evolutionFromLog(L, {ncond: NC, n: 2, exportTick: 10, windowTicks: 5, sampleTicks: [1, 2, 3, 5, 10]});
    const [c0, c1, c2, c3, c4] = evo.rows;
    assert.deepStrictEqual([evo.organisms, evo.edges, evo.alive, evo.maxGeneration], [6, 4, 3, 2]);
    // c0: edges 0→2 (0,0) unchanged, 0→3 (0→1) output changed, 1→4 unchanged, 2→5 unchanged.
    //     Origins: founders 0 and 1 (allele 0) and the mutation at 3 (allele 1) -> 3 origins, 2 founder, 1 mutation.
    //     Living carriers: id1, id4 (origin 1) and id5 (origin 0) -> origins alive 2; origin 3 died with id3
    //     (death 5, born 2) -> extinct, persistence 3. Allele 0 alive from origins in founders 0 and 1 ->
    //     maxSpread: origin 0 carried by 0, 2, 5 = 3. Allele 0 lives in founder lineages 0 and 1, but both
    //     inherited it from their founder genomes (no mutation origin alive) -> NOT convergent, NOT
    //     convergent across founders (a shared initial draw is not convergent evolution).
    //     Allele age: id1 gen 0−0, id4 gen 1−0, id5 gen 2−0 -> mean 1 generation; ticks 10−0 each -> 10.
    assert.deepStrictEqual([c0.transmissions, c0.unchanged, c0.outputChanged, c0.lost, c0.gained], [4, 3, 1, 0, 0]);
    assert.deepStrictEqual([c0.origins, c0.founderOrigins, c0.mutationOrigins, c0.originsAlive, c0.originsExtinct, c0.maxSpread, c0.carriersAlive], [3, 2, 1, 2, 1, 3, 3]);
    assert.deepStrictEqual([c0.persistenceMedian, c0.persistenceMean, c0.alleleAgeGenerations, c0.alleleAgeTicks], [3, 3, 1, 10]);
    assert.deepStrictEqual([c0.aliveOriginsByOutput, c0.aliveFoundersByOutput, c0.aliveCarriersByOutput], [[2, 0], [2, 0], [3, 0]]);
    assert.deepStrictEqual(c0.aliveMutationOriginsByOutput, [0, 0]);
    assert.deepStrictEqual([c0.convergent, c0.convergentAcrossFounders, c0.unchangedRate, c0.lossRate], [false, false, 0.75, 0]);
    // c1: gained at 0→2 and 1→4 (two mutation origins, one per founder); 2→5 unchanged (1 transmission).
    //     gainRate = 2 gains / (4 edges − 1 transmission) = 2/3. Both mutation origins alive (id5, id4) ->
    //     convergent (≥2 living mutation origins) and convergent across founders (lineages 0 and 1, by mutation).
    assert.deepStrictEqual([c1.transmissions, c1.unchanged, c1.outputChanged, c1.lost, c1.gained], [1, 1, 0, 0, 2]);
    close(c1.gainRate, 2 / 3, 'gainRate');
    assert.deepStrictEqual([c1.origins, c1.founderOrigins, c1.mutationOrigins, c1.originsAlive, c1.originsExtinct, c1.persistenceMedian], [2, 0, 2, 2, 0, null]);
    assert.deepStrictEqual([c1.aliveOriginsByOutput, c1.aliveFoundersByOutput, c1.aliveMutationOriginsByOutput, c1.convergent, c1.convergentAcrossFounders], [[0, 2], [0, 2], [0, 2], true, true]);
    // Allele age c1: id4 gen 1 − gen 1 = 0 (born 2 -> 8 ticks), id5 gen 2 − gen 1 = 1 (origin id2 born 1 -> 9 ticks).
    assert.deepStrictEqual([c1.alleleAgeGenerations, c1.alleleAgeTicks], [0.5, 8.5]);
    // c2: 0→2 unchanged, 0→3 lost, 2→5 unchanged; one founder origin (id0), alive through id5; not convergent.
    assert.deepStrictEqual([c2.transmissions, c2.unchanged, c2.lost, c2.gained, c2.origins, c2.founderOrigins, c2.originsAlive, c2.carriersAlive], [3, 2, 1, 0, 1, 1, 1, 1]);
    close(c2.lossRate, 1 / 3, 'lossRate');
    assert.deepStrictEqual([c2.convergent, c2.convergentAcrossFounders], [false, false]);
    // c3: founder 1's allele, 1→4 unchanged; alive in id1 and id4.
    assert.deepStrictEqual([c3.transmissions, c3.unchanged, c3.origins, c3.originsAlive, c3.aliveCarriersByOutput], [1, 1, 1, 1, [0, 2]]);
    assert.deepStrictEqual([c3.convergent, c3.convergentAcrossFounders], [false, false]);
    // c4: founder 0's allele 1 (origin id0, inherited 0→2, 0→3, 2→5) and an independent gain of the same
    //     allele at 1→4 (mutation origin id4, founder lineage 1). Transmissions 3 unchanged, 1 gain.
    //     Living: origin 0 via id5, origin 4 via id4 -> allele alive in lineages 0 and 1 with one
    //     mutation origin -> convergent across founders, but only 1 mutation origin -> not "convergent".
    assert.deepStrictEqual([c4.transmissions, c4.unchanged, c4.gained, c4.origins, c4.founderOrigins, c4.mutationOrigins, c4.originsAlive], [3, 3, 1, 2, 1, 1, 2]);
    assert.deepStrictEqual([c4.aliveOriginsByOutput, c4.aliveMutationOriginsByOutput, c4.aliveFoundersByOutput, c4.aliveCarriersByOutput], [[0, 2], [0, 1], [0, 2], [0, 2]]);
    assert.deepStrictEqual([c4.convergent, c4.convergentAcrossFounders], [false, true]);
    // Window series (5-tick windows): all births are in ticks 1..3 -> window 0.
    assert.strictEqual(evo.nWin, 3);
    assert.strictEqual(evo.series.transmissions[0 * NC + 0], 4); assert.strictEqual(evo.series.gained[0 * NC + 1], 2);
    // Reconstruction at ticks [1,2,3,5,10] (alive iff birth < T and (death < 0 or death ≥ T)):
    //   T=1 {0,1}; T=2 {0,1,2}; T=3 {0,1,2,3,4}; T=5 {1,3,4,5}; T=10 {1,4,5}.
    //   c0 carriers: 2, 3, 5, 4, 3. At T=3 output 0 carried by 0,1,2,4 (4) and output 1 by 3 (1).
    //   c1 carriers: 0, 1 (id2), 2 (id2, id4), 2 (id4, id5), 2.
    const R = evo.reconstruction;
    assert.deepStrictEqual(R.live, [2, 3, 5, 4, 3]);
    assert.deepStrictEqual([0, 1, 2, 3, 4].map(k => R.carriers[k * NC + 0]), [2, 3, 5, 4, 3]);
    assert.deepStrictEqual([0, 1, 2, 3, 4].map(k => R.carriers[k * NC + 1]), [0, 1, 2, 2, 2]);
    assert.deepStrictEqual([R.carrierOut[(2 * NC + 0) * 2 + 0], R.carrierOut[(2 * NC + 0) * 2 + 1]], [4, 1]);
    // aliveAt option: "alive" questions at tick 3 -> alive {0,1,2,3,4}; c0 origins alive: 0 (ids 0, 2), 1, 3 -> 3.
    const evo3 = FGEA.evolutionFromLog(L, {ncond: NC, n: 2, exportTick: 10, aliveAt: 3});
    assert.deepStrictEqual([evo3.alive, evo3.rows[0].originsAlive, evo3.rows[0].originsExtinct], [5, 3, 0]);
    // lineageRelation: 5 and 3 share ancestor 0 (5→2→0 two steps, 3→0 one step) -> 3 generations;
    // 4 and 5 have different founders.
    assert.deepStrictEqual(FGEA.lineageRelation(L, 5, 3), {sameFounder: true, mrca: 0, generations: 3, mrcaAgeTicks: 3});
    assert.strictEqual(FGEA.lineageRelation(L, 4, 5).sameFounder, false);
    ok('evolutionFromLog on a hand-built log: transmissions, unchanged, lost, gained, output changes, origins, founder/mutation origins, alive origins, convergence, persistence, allele age, reconstruction; convergence needs living mutation origins');
}

// ================================================================ 6. historical tick reconstruction (real run)
{
    const L = RUN.log, ncond = RUN.h.ncond, n = 3;
    const sampleTicks = RUN.snaps.map(s => s.tick);
    const evo = FGEA.evolutionFromLog(L, {ncond, n, exportTick: RUN.h.tick, sampleTicks});
    const R = evo.reconstruction;
    RUN.snaps.forEach((s, k) => {
        assert.strictEqual(R.live[k], s.live.length, 'live count at ' + s.tick);
        assert.deepStrictEqual(A(R.carriers.subarray(k * ncond, (k + 1) * ncond)), s.carriers, 'carriers at ' + s.tick);
        assert.deepStrictEqual(A(R.carrierOut.subarray(k * ncond * n, (k + 1) * ncond * n)), s.carrierOut, 'carrierOut at ' + s.tick);
        assert.deepStrictEqual(FGEA.aliveAt(L, s.tick), s.live, 'aliveAt ids at ' + s.tick);
    });
    ok(`historical reconstruction: carriers, carriers by output, live counts and aliveAt ids at ticks ${sampleTicks.join(', ')} equal the snapshots taken during the run`);
}

// ================================================================ 7. phase detection
{
    // 60 samples, change points at sample 20 and 40, five metrics (one per group), Gaussian noise.
    const T = 60, rnd = FGEA.mulberry32(77);
    const levels = {pop: [0.3, 0.8, 0.5, 0.02], births: [10, 30, 30, 1], meanGenome: [50, 50, 80, 1], functionalDiversity: [5, 8, 8, 0.2], effFounders: [3, 3, 1, 0.1]};
    const seg = i => i < 20 ? 0 : i < 40 ? 1 : 2;
    const mk = (piecewise) => {
        const s = {tick: Array.from({length: T}, (_, i) => (i + 1) * 100)};
        for (const [k, v] of Object.entries(levels)) s[k] = Array.from({length: T}, (_, i) => (piecewise ? v[seg(i)] : v[0]) + v[3] * gauss(rnd));
        return s;
    };
    const s = mk(true);
    const d = FGEA.detectChangePoints(s);
    assert.deepStrictEqual(d.metrics.slice().sort(), Object.keys(levels).sort());
    assert.strictEqual(d.changeIndices.length, 2, 'two change points: ' + d.changeIndices);
    assert.ok(Math.abs(d.changeIndices[0] - 20) <= 1 && Math.abs(d.changeIndices[1] - 40) <= 1, 'detected at ' + d.changeIndices);
    assert.deepStrictEqual(d.changeTicks, d.changeIndices.map(i => s.tick[i]));
    // A single metric that only changes at 40.
    const d1 = FGEA.detectChangePoints(s, {metrics: ['effFounders']});
    assert.strictEqual(d1.changeIndices.length, 1); assert.ok(Math.abs(d1.changeIndices[0] - 40) <= 1);
    // Pure noise: no change point at the default penalty, for several noise draws.
    for (let rep = 0; rep < 5; rep++) assert.deepStrictEqual(FGEA.detectChangePoints(mk(false)).changeIndices, [], 'pure noise rep ' + rep);
    // A constant metric is dropped (no noise scale), not standardised by zero.
    const sc = Object.assign({}, s, {pop: s.pop.map(() => 0.5)});
    assert.ok(!FGEA.detectChangePoints(sc).metrics.includes('pop'));
    const rob = FGEA.robustTransitions(s);
    assert.ok(rob.configurations > 0);
    for (const tr of rob.transitions) assert.ok(tr.support >= 0 && tr.support <= 1 && tr.configurations <= rob.configurations, 'support in [0,1]');
    const strong = rob.transitions.filter(t => t.support >= 0.5).map(t => t.index);
    assert.ok(strong.some(i => Math.abs(i - 20) <= 1) && strong.some(i => Math.abs(i - 40) <= 1), 'robust transitions near 20 and 40: ' + strong);
    const at40 = rob.transitions.find(t => Math.abs(t.index - 40) <= 1);
    assert.ok(at40.metricShifts.some(m => m.metric === 'meanGenome' && m.after > m.before));
    ok(`change points: piecewise multi-metric series detected at ${d.changeIndices} (true 20, 40); pure noise gives none; robustness support in [0,1]`);

    // Threshold phases. Samples 0–4 pop 0.5 all R -> 'R'; sample 5 R+G -> 'RG' (1 sample < minPhase 5,
    // merged into the previous phase); samples 6–11 pop 0.97 R+G -> 'RG full'.
    const smp = [];
    for (let i = 0; i < 12; i++) smp.push({tick: i * 1000, pop: i < 6 ? 0.5 : 0.97, colors: i < 5 ? [1, 0, 0] : [0.5, 0.5, 0]});
    assert.deepStrictEqual(FGEA.thresholdPhases(smp), [{label: 'R', start: 0, end: 5, startTick: 0, endTick: 5000}, {label: 'RG full', start: 6, end: 11, startTick: 6000, endTick: 11000}]);
    // minPhase 1 keeps the blip; pop < 1% is extinct; no colour above 8% is '?'; colour exactly 8% is not present.
    assert.deepStrictEqual(FGEA.thresholdPhases(smp, {minPhase: 1}).map(p => [p.label, p.start, p.end]), [['R', 0, 4], ['RG', 5, 5], ['RG full', 6, 11]]);
    const odd = [{tick: 0, pop: 0.005, colors: [1, 0, 0]}, {tick: 1, pop: 0.5, colors: [0.08, 0.06, 0.06]}, {tick: 2, pop: 0.5, colors: [0.08, 0.9, 0.02]}];
    assert.deepStrictEqual(FGEA.thresholdPhases(odd, {minPhase: 1}).map(p => p.label), ['extinct', '?', 'G']);
    // Two short blips between long equal phases: both absorbed, then the equal neighbours merge.
    const smp2 = [];
    for (let i = 0; i < 14; i++) smp2.push({tick: i, pop: 0.5, colors: i === 6 || i === 7 ? [0, 1, 0] : [1, 0, 0]});
    assert.deepStrictEqual(FGEA.thresholdPhases(smp2).map(p => [p.label, p.start, p.end]), [['R', 0, 13]]);
    const sens = FGEA.thresholdSensitivity(smp);
    assert.strictEqual(sens.settings.length, 18);
    for (const b of sens.boundaries) assert.ok(b.support > 0 && b.support <= 1);
    ok('threshold phases: labels (R, RG, RG full, extinct, ?), blip merging, minPhase, sensitivity support in [0,1]');
}

// ================================================================ 8. colour relabeling and cross-run comparison
// Copies sim a's complete state into sim b under colour permutation p (condition map cm): colours
// and MTF lists by p, genomes by FGEA relabelGenome, fired flags moved to the mapped conditions.
function relabelInto(a, b, cs, pi) {
    const ha = a.hexca, hb = b.hexca, {N, ncond, n} = ha, p = cs.perms[pi], cm = cs.condMaps[pi];
    for (let i = 0; i < N; i++) {
        hb.color[i] = ha.color[i] < 0 ? -1 : p[ha.color[i]];
        for (let k = 0; k < n; k++) hb.mtf[i * n + k] = p[ha.mtf[i * n + k]];
        hb.genomes.set(cs.relabelGenome(ha.genomes.subarray(i * ncond, (i + 1) * ncond), pi), i * ncond);
        for (let c = 0; c < ncond; c++) { hb.firedSelf[i * ncond + cm[c]] = ha.firedSelf[i * ncond + c]; hb.firedParent[i * ncond + cm[c]] = ha.firedParent[i * ncond + c]; }
    }
    for (const k of ['counter', 'genomeSize', 'birthTick', 'organismId', 'ancestorId', 'parentId']) hb[k].set(ha[k]);
    hb.tick = ha.tick; hb.nextOrganismId = ha.nextOrganismId; hb.nextAncestorId = ha.nextAncestorId;
    hb.log.enabled = false; ha.log.enabled = false;
    b.rng.set(a.rng.get());
}
const inversePerm = (cs, pi) => { const p = cs.perms[pi], inv = []; p.forEach((v, k) => { inv[v] = k; }); return cs.perms.findIndex(q => q.every((v, i) => v === inv[i])); };
{
    // (a) relabel by every permutation and back -> identity; condition maps are bijections.
    for (const params of [{n: 3}, {n: 3, historyRules: true}, {n: 4}]) {
        const h = createSim({seed: 1, params: Object.assign({gridCols: 4, gridRows: 4, initialDensity: 0}, params)}).hexca;
        const cs = FGEA.colourSpace(h.conditions, h.n, h.useHistory), rnd = FGEA.mulberry32(3);
        assert.strictEqual(cs.perms.length, h.n === 3 ? 6 : 24);
        assert.deepStrictEqual(cs.perms[cs.identity], [...Array(h.n).keys()]);
        const g = Int8Array.from({length: h.ncond}, () => Math.floor(rnd() * (h.n + 1)) - 1);
        for (let pi = 0; pi < cs.perms.length; pi++) {
            assert.strictEqual(new Set(cs.condMaps[pi]).size, h.ncond, 'condMap is a bijection');
            const back = cs.relabelGenome(cs.relabelGenome(g, pi), inversePerm(cs, pi));
            assert.deepStrictEqual(A(back), A(g));
            assert.deepStrictEqual(cs.relabelVector(cs.relabelVector(A(g), pi), inversePerm(cs, pi)), A(g));
        }
        assert.deepStrictEqual(A(cs.relabelGenome(g, cs.identity)), A(g));
    }
    // Hand case (n=3): swap R↔G (perm [1,0,2]): condition (R | 0R,1G,0B) = 7 maps to (G | 1R,0G,0B) = 112.
    const csH = FGEA.colourSpace(createSim({seed: 1, params: {gridCols: 4, gridRows: 4, initialDensity: 0}}).hexca.conditions, 3, false);
    const swap = csH.perms.findIndex(p => p.join() === '1,0,2');
    assert.strictEqual(csH.condMaps[swap][7], 112); assert.strictEqual(csH.condMaps[swap][112], 7);
    ok('relabeling: every permutation and its inverse restore genomes and vectors (n=3, history, n=4); hand case R↔G maps condition 7 to 112');

    // (b) STRONG: relabel a whole simulation state, step both, relabel back -> identical.
    const cases = [['n=3', {gridCols: 30, gridRows: 20}, 'all'], ['history', {gridCols: 30, gridRows: 20, historyRules: true}, 'one'], ['n=4', {gridCols: 30, gridRows: 20, n: 4}, 'one'], ['async', {gridCols: 30, gridRows: 20, asyncUpdate: true}, 'one']];
    for (const [name, params, which] of cases) {
        const zero = {mutationRate: 0, localAtrophyRate: 0, globalAtrophyRate: 0, positiveRate: 0, pDeath: 0};
        const base = createSim({seed: 9, params});
        for (let t = 0; t < 150; t++) base.hexca.update();   // diverse state under normal rules
        const cs = FGEA.colourSpace(base.hexca.conditions, base.hexca.n, base.hexca.useHistory);
        const pis = which === 'all' ? cs.perms.map((_, k) => k).filter(k => k !== cs.identity) : [cs.perms.findIndex(p => p.every((v, i) => v === (i + 1) % p.length))];
        for (const pi of pis) {
            const a = createSim({seed: 9, params: Object.assign({}, params, zero)}), b = createSim({seed: 9, params: Object.assign({}, params, zero)});
            relabelInto(base, a, cs, cs.identity);    // a = exact copy of base (identity relabeling)
            relabelInto(base, b, cs, pi);
            const before = A(a.hexca.color), birthsBefore = a.hexca.nextOrganismId;
            for (let t = 0; t < 40; t++) { a.hexca.update(); b.hexca.update(); }
            assert.ok(a.hexca.nextOrganismId > birthsBefore && A(a.hexca.color).some((v, i) => v !== before[i]), 'the state changed (births and colour changes)');
            const back = createSim({seed: 9, params: Object.assign({}, params, zero)});
            relabelInto(b, back, cs, inversePerm(cs, pi));
            for (const k of ['color', 'genomes', 'mtf', 'counter', 'genomeSize', 'firedSelf', 'firedParent']) assert.deepStrictEqual(A(back.hexca[k]), A(a.hexca[k]), `${name} perm ${cs.permName(pi)}: ${k}`);
            assert.strictEqual(b.rng.get(), a.rng.get(), 'same random numbers consumed');
            assert.strictEqual(b.hexca.nextOrganismId, a.hexca.nextOrganismId);
        }
        ok(`relabeling matches the simulation (${name}): relabeled state stepped 40 ticks then relabeled back equals the original stepped (perm${pis.length > 1 ? 's' : ''} ${pis.map(cs.permName).join(', ')})`);
    }

    // (c) compareRuns: run B = run A relabeled by the 3-cycle R→G→B→R.
    const agg = FGEA.aggregateActivity(RUN.records), conds = RUN.h.conditions, info = FGEA.conditionInfo(conds, 3, false);
    const cs = FGEA.colourSpace(conds, 3, false), pi = cs.perms.findIndex(p => p.join() === '1,2,0'), inv = inversePerm(cs, pi);
    const aggB = Object.assign({}, agg, {carrierOut: cs.relabelCondOut(A(agg.carrierOut), pi), output: cs.relabelCondOut(A(agg.output), pi)});
    const run = (name, a) => ({name, profile: FGEA.runProfile(a), info, conditions: conds, n: 3, useHistory: false});
    const cmp = FGEA.compareRuns([run('a', agg), run('b', aggB)], {nullReps: 20});
    const pr = cmp.pairs[0];
    assert.ok(pr.rawPresence < 0.99, 'raw similarity < 1: ' + pr.rawPresence);
    close(pr.relabeledPresence, 1, 'relabeled presence', 1e-12); close(pr.relabeledActivity, 1, 'relabeled activity', 1e-12);
    assert.strictEqual(pr.bestPerm, cs.permName(inv));
    assert.strictEqual(cs.permName(inv), 'BRG');   // inverse of R→G, G→B, B→R is R→B, G→R, B→G = [2,0,1]
    assert.ok(pr.allRelabelings.filter(x => Math.abs(x.presence - 1) < 1e-12).length === 1, 'exactly one relabeling matches');
    const self = FGEA.compareRuns([run('a', agg), run('a2', agg)], {nullReps: 5}).pairs[0];
    close(self.rawPresence, 1, 'self raw'); assert.strictEqual(self.bestPerm, 'RGB');
    ok(`compareRuns: relabeled copy has raw similarity ${pr.rawPresence.toFixed(3)} < 1, relabeled similarity 1, best permutation ${pr.bestPerm} (the inverse)`);
}

// ================================================================ 9. checkpoints and ablation experiments
{
    const dir = fs.mkdtempSync(path.join(os.tmpdir(), 'fgea-test-'));
    const file = path.join(dir, 'tick-300.hxck');
    try {
        const params = {gridCols: 30, gridRows: 20, reportingPeriod: 50};
        const orig = createSim({seed: 3, params});
        for (let t = 0; t < 300; t++) orig.step();
        checkpoint.save(orig, file, {seed: 3, sourceRun: 'test'});
        const sha = crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex');
        const ck = checkpoint.read(file);
        assert.strictEqual(ck.sha256, sha); assert.strictEqual(ck.header.tick, 300); assert.strictEqual(ck.header.seed, 3);
        // Exact continuation: restore with the saved RNG and step = the original continued.
        const restored = checkpoint.restore(createSim({seed: 1, params: ck.header.params}), ck);
        const contSeries = [];
        for (let t = 1; t <= 150; t++) {
            orig.step(); restored.step();
            if (orig.hexca.tick % 50 === 0) { const s = orig.hexca.currentStats; contSeries.push({tick: orig.hexca.tick, pop: s.liveCount / orig.hexca.N, colors: s.colorCounts.map(c => s.liveCount ? c / s.liveCount : 0)}); }
        }
        for (const k of checkpoint.HEXCA_ARRAYS) assert.deepStrictEqual(A(restored.hexca[k]), A(orig.hexca[k]), 'restored ' + k);
        assert.strictEqual(restored.rng.get(), orig.rng.get());
        assert.deepStrictEqual(A(restored.stats.popSeries).slice(-3), A(orig.stats.popSeries).slice(-3));
        ok('checkpoint: save/read/restore continues the run exactly (all saved arrays, RNG, stats samples after 150 ticks)');

        // Ablation targets: the two conditions carried by most living organisms at the checkpoint.
        const h0 = checkpoint.restore(createSim({seed: 1, params: ck.header.params}), ck).hexca;
        const {car} = recountCarriers(h0);
        const rules = A(car).map((v, c) => [v, c]).sort((x, y) => y[0] - x[0] || x[1] - y[1]).slice(0, 2).map(x => x[1]);
        const living = []; for (let i = 0; i < h0.N; i++) if (h0.color[i] !== -1) living.push(i);
        const expectRemoved = rules.reduce((s, c) => s + car[c], 0);
        // Direct state check of selectTargets + setRules.
        const before = Int8Array.from(h0.genomes);
        const targets = experiment.selectTargets(h0, {});
        assert.deepStrictEqual(targets, living);
        assert.strictEqual(experiment.setRules(h0, targets, rules, () => -1), expectRemoved);
        for (let i = 0; i < h0.N; i++) for (let c = 0; c < h0.ncond; c++) {
            const k = i * h0.ncond + c, sel = h0.color[i] !== -1 && rules.includes(c);
            assert.strictEqual(h0.genomes[k], sel ? -1 : before[k]);
        }
        for (const i of living) { let s = 0; for (let c = 0; c < h0.ncond; c++) if (h0.genomes[i * h0.ncond + c] !== -1) s++; assert.strictEqual(h0.genomeSize[i], s); }
        const f = h0.ancestorId[living[0]];
        assert.deepStrictEqual(experiment.selectTargets(h0, {targetFounder: f}), living.filter(i => h0.ancestorId[i] === f));
        assert.strictEqual(experiment.seedToState(3), createSim({seed: 3, params: {gridCols: 4, gridRows: 4, initialDensity: 0}, build: false}).rng.get());

        const job = arm => ({checkpoint: file, arm, seed: 11, rules, ticks: 150, target: {}, addBackAfter: 0, phase: null, phaseHold: 3, present: 0.08, full: 0.95});
        const runJob = j => J(experiment.runJob(j));
        const control = runJob(job('control')), ablation = runJob(job('ablation'));
        const addback = runJob(job('addback')), exact = runJob(job('exact'));
        assert.deepStrictEqual([ablation.targets, ablation.removed, control.removed], [living.length, expectRemoved, 0]);
        close(ablation.genomeSizeDrop, expectRemoved / living.length, 'genomeSizeDrop');
        assert.deepStrictEqual(ablation.series[0].targetCarriers.length, 2);
        // Add-back after 0 ticks restores every removed rule before the first step -> exactly the control.
        assert.strictEqual(addback.restored, expectRemoved); assert.strictEqual(addback.restoredOrganisms, living.length);
        for (const k of ['series', 'consensus', 'metrics', 'endTick']) assert.deepStrictEqual(addback[k], control[k], 'addback(0) = control: ' + k);
        assert.notDeepStrictEqual(ablation.series, control.series);
        // Exact arm = the original run continued.
        assert.deepStrictEqual(exact.series.map(s => ({tick: s.tick, pop: s.pop, colors: s.colors})), J(contSeries));
        const P2 = new Map(); let consensus = '';
        for (let c = 0; c < orig.hexca.ncond; c++) {
            const cnt = [0, 0, 0, 0]; for (let i = 0; i < orig.hexca.N; i++) if (orig.hexca.color[i] !== -1) cnt[orig.hexca.genomes[i * orig.hexca.ncond + c] + 1]++;
            let best = 0; for (let o = 1; o < 4; o++) if (cnt[o] > cnt[best]) best = o;
            consensus += best ? 'RGB'[best - 1] : '.';
        }
        assert.strictEqual(exact.consensus, consensus);
        assert.strictEqual(exact.endTick, orig.hexca.tick);
        // Determinism and the checkpoint file is never written.
        assert.deepStrictEqual(runJob(job('ablation')), ablation);
        assert.strictEqual(crypto.createHash('sha256').update(fs.readFileSync(file)).digest('hex'), sha);
        ok(`ablation experiment: removed ${expectRemoved} rules (conditions ${rules}) from ${living.length} targets, genome sizes updated; addback(0) = control; exact = original continuation; repeat identical; checkpoint unchanged`);
    } finally {
        fs.rmSync(dir, {recursive: true, force: true});
    }
}

// ================================================================ 10. reproducibility
{
    const go = () => {
        const sim = createSim({seed: 4, params: {gridCols: 30, gridRows: 20}, instrument: true}), recs = [];
        for (let t = 1; t <= 300; t++) { sim.step(); if (t % 100 === 0) recs.push(sim.instr.flush()); }
        return J({recs, profiles: sim.instr.profiles()});
    };
    const a = go(), b = go();
    assert.deepStrictEqual(a, b);
    assert.ok(a.recs[2].scalars.births > 0);
    // Experiment summary: control [1,2,3], ablation [2,4,3] paired by seed -> differences [1,2,0]:
    // mean 1, 2 up / 0 down / 1 same, not consistent (one zero).
    const res = {arms: {control: [1, 2, 3].map((v, k) => ({seed: k, metrics: {x: v, y: null}})), ablation: [2, 4, 3].map((v, k) => ({seed: k, metrics: {x: v, y: 1}}))}};
    const s1 = FGEA.summarizeExperiment(res), s2 = FGEA.summarizeExperiment(res);
    assert.deepStrictEqual(s1, s2);
    const e = s1.effects.ablation.x;
    assert.deepStrictEqual([e.pairs, e.meanDiff, e.positive, e.negative, e.zero, e.consistent], [3, 1, 2, 0, 1, false]);
    assert.ok(e.lo >= 0 && e.hi <= 2 && e.lo <= e.hi);
    assert.strictEqual(s1.effects.ablation.y.pairs, 0, 'null control values are not paired');
    close(s1.byArm.control.x.mean, 2, 'control mean'); close(s1.byArm.control.x.sd, 1, 'control sd');
    const v = [3, 1, 4, 1, 5, 9, 2, 6];
    assert.deepStrictEqual(FGEA.bootstrapCI(v, FGEA.mean, {seed: 7}), FGEA.bootstrapCI(v, FGEA.mean, {seed: 7}));
    assert.notDeepStrictEqual(FGEA.bootstrapCI(v, FGEA.mean, {seed: 7}), FGEA.bootstrapCI(v, FGEA.mean, {seed: 8}));
    assert.deepStrictEqual(FGEA.bootstrapCI([5], FGEA.mean), {lo: null, hi: null, n: 1});
    ok('reproducibility: same seed -> identical activity records and profiles; summarizeExperiment and bootstrapCI deterministic (hand-checked paired differences)');
}

// ================================================================ embedded copy in functional-analyzer.html
{
    const page = path.join(__dirname, '..', 'functional-analyzer.html');
    if (!fs.existsSync(page)) console.log('skip functional-analyzer.html not found (embedded fgea-core check skipped)');
    else {
        const html = fs.readFileSync(page, 'utf8');
        const m = html.match(/<script id="fgea-core">([\s\S]*?)<\/script>/);
        assert.ok(m, '<script id="fgea-core"> block not found in functional-analyzer.html');
        const norm = s => s.replace(/\r\n/g, '\n').trim();
        assert.ok(norm(m[1]) === norm(fs.readFileSync(path.join(__dirname, 'fgea-core.js'), 'utf8')), 'embedded fgea-core differs from analysis/fgea-core.js (run node analysis/build-analyzer.js)');
        ok('functional-analyzer.html embeds an identical copy of analysis/fgea-core.js');
    }
}

console.log(`\n${passed} checks passed (${((Date.now() - T0) / 1000).toFixed(1)}s)`);
