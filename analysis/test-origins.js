// Checks the rule-origin, persistence and emergence statistics of FGEA.GenealogyStream
// (analysis/FGEA.md, "Rule origins and persistence") on a genealogy small enough to check by hand:
//   - emergence events: novel / independent (other lineage) / within lineage, per window and per rule;
//   - rule histories: first/last tick and generation, generations observed, carriers ever and at
//     export, times lost, reappearances, rule age vs carrier age;
//   - origin persistence and depth distributions;
//   - per-condition rows equal the in-memory FGEA.evolutionFromLog;
//   - results do not depend on chunk size, on stopping and restoring from a checkpoint (through the
//     same save/load as analysis/data/job.js), or on reading genomes instead of deltas.
// usage: node analysis/test-origins.js
const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const FGEA = require('./fgea-core.js');
const OrganismLog = require('../organismlog.js');
const {saveAcc, loadAcc} = require('./data/job.js');

let passed = 0;
const ok = name => { passed++; console.log('ok  ' + name); };
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'fgea-origins-'));

// ncond 2, n 2, export tick 10, 5-tick windows. Lineage = founder.
//   id  parent founder birth death  genome [c0, c1]
//   0   -      0       0     10     [0, .]     alive at export (dies at 10 ≥ T)
//   1   -      1       0     3      [., .]
//   2   0      0       1     4      [0, 1]     c1 = 1: no living carrier            → novel
//   3   1      1       2     6      [., 1]     c1 = 1: only lineage 0 (id 2) has it → independent
//   4   2      0       3     6      [0, 1]     copy
//   5   3      1       4     8      [1, 1]     c0 = 1: never seen                   → novel
//   6   4      0       5     alive  [0, 0]     c1 = 0: never seen                   → novel
//   7   5      1       7     9      [1, .]     c1 lost
//   8   6      0       9     alive  [0, 1]     c1 = 1: every carrier died (last, id 5, at 8) → novel, a reappearance
//   9   6      0       9     alive  [0, 1]     c1 = 1: id 8 (same lineage) has it   → within lineage
//   10  -      10      9     alive  [1, 1]     a later founder: founder origins, no events
const NC = 2, T = 10, W = 5, g = a => Int8Array.from(a);
const G = [[0, -1], [-1, -1], [0, 1], [-1, 1], [0, 1], [1, 1], [0, 0], [1, -1], [0, 1], [0, 1], [1, 1]].map(g);
const par = [-1, -1, 0, 1, 2, 3, 4, 5, 6, 6, -1], fnd = [0, 1, 0, 1, 0, 1, 0, 1, 0, 0, 10];
const birth = [0, 0, 1, 2, 3, 4, 5, 7, 9, 9, 9], death = [10, 3, 4, 6, 6, 8, -1, 9, -1, -1, -1];
const log = new OrganismLog(NC);
for (let id = 0; id < G.length; id++) { log.add(id, par[id], fnd[id], birth[id], G[id], par[id] < 0 ? null : G[par[id]]); if (death[id] >= 0) log.recordDeath(id, death[id]); }
const L = OrganismLog.parse(log.toArrayBuffer({})), N = G.length;
const chunkOf = (start, count) => ({start, count, parent: L.parent.subarray(start, start + count), founder: L.founder.subarray(start, start + count),
    birth: L.birth.subarray(start, start + count), death: L.death.subarray(start, start + count),
    deltaStart: L.deltaStart.subarray(start, start + count + 1), deltaBase: L.deltaStart[start], deltaCond: L.deltaCond.subarray(L.deltaStart[start]), deltaVal: L.deltaVal.subarray(L.deltaStart[start])});
const opts = {ncond: NC, n: 2, organisms: N, exportTick: T, windowTicks: W, sampleTicks: [2, 5, 9, 10]};
const strip = r => { const y = JSON.parse(JSON.stringify(r)); for (const k of ['peakSlots', 'peakOrigins', 'peakLineages']) delete y[k]; return y; };
function streamed(chunk, {stopAfter = null, genomes = false} = {}) {
    let gs = new FGEA.GenealogyStream(opts), k = 0;
    for (let s = 0; s < N; s += chunk) {
        const c = chunkOf(s, Math.min(chunk, N - s));
        if (genomes) {   // genomes given whole (as the prepared origins stage reads genomes.bin), no deltas
            delete c.deltaStart; delete c.deltaCond; delete c.deltaVal;
            c.decodeGenome = (i, out, o) => out.set(G[s + i], o);
        }
        gs.add(c);
        if (stopAfter !== null && ++k === stopAfter) {   // checkpoint and restore exactly as job.js does
            const f = path.join(tmp, `acc-${chunk}-${k}.bin`);
            saveAcc(f, gs.state()); gs = FGEA.GenealogyStream.fromState(loadAcc(f));
        }
    }
    return gs.finish();
}
const out = streamed(N), O = out.origins;
const rule = (c, o) => O.rules.find(x => x.c === c && x.output === o);

// ── emergence events (per window × condition: index w * ncond + c)
assert.deepStrictEqual(O.events.novel, [1, 1, 0, 2, 0, 0]);    // 3 windows (the third starts at export); w0: c0 (id 5), c1 (id 2); w1: c1 (ids 6, 8)
assert.deepStrictEqual(O.events.independent, [0, 1, 0, 0, 0, 0]);  // w0: c1 (id 3)
assert.deepStrictEqual(O.events.withinLineage, [0, 0, 0, 1, 0, 0]); // w1: c1 (id 9)
ok('emergence events: novel / independent (other lineage only) / within lineage, per window and condition');

// ── rule histories
const pick = (x, keys) => Object.fromEntries(keys.map(k => [k, x[k]]));
const K1 = ['firstTick', 'lastTick', 'durationTicks', 'firstGeneration', 'lastGeneration', 'generationsObserved', 'presentAtEnd', 'carriersAtEnd', 'carriersEver'];
const K2 = ['founderOrigins', 'mutationOrigins', 'novelEmergences', 'independentEmergences', 'withinLineageEmergences', 'timesLost', 'reappearances', 'ruleAgeTicks', 'meanCarrierAgeTicks'];
const want = {
    // c0 → 0: founder 0's allele, carried by ids 0 2 4 6 8 9 (generations 0..4); alive carriers 0, 6, 8, 9 (ages 10, 5, 1, 1)
    '0,0': [0, 10, 10, 0, 4, 5, true, 4, 6, 1, 0, 0, 0, 0, 0, 0, 10, 4.25],
    // c0 → 1: mutation in id 5 (gen 2), copied to 7 (gen 3); founder 10 (gen 0) carries it too, so it is never lost
    '0,1': [4, 10, 6, 0, 3, 3, true, 1, 3, 1, 1, 1, 0, 0, 0, 0, 6, 1],
    // c1 → 0: mutation in id 6 only
    '1,0': [5, 10, 5, 3, 3, 1, true, 1, 1, 0, 1, 1, 0, 0, 0, 0, 5, 5],
    // c1 → 1: ids 2 (novel), 3 (independent), 8 (novel: all earlier carriers died), 9 (within lineage), founder 10;
    //         carriers 2 3 4 5 8 9 10 in generations 1 1 2 2 4 4 0; lost once (id 5 died at 8), reappeared once
    '1,1': [1, 10, 9, 0, 4, 4, true, 3, 7, 1, 4, 2, 1, 1, 1, 1, 9, 1],
};
for (const [key, v] of Object.entries(want)) {
    const [c, o] = key.split(',').map(Number), x = rule(c, o);
    assert.deepStrictEqual({...pick(x, K1), ...pick(x, K2)}, Object.fromEntries([...K1, ...K2].map((k, i) => [k, v[i]])), 'rule ' + key);
}
assert.strictEqual(O.rules.length, 4);
ok('rule histories: first/last tick and generation, generations observed, carriers, origins by kind, losses, reappearances, rule vs carrier age');

// ── persistence (extinct origins) and depth (all origins), log2 bins
// extinct: id 2's c1 (carriers 2, 4: 6 − 1 = 5), id 3's c1 (3, 5: 8 − 2 = 6), id 5's c0 (5, 7: 9 − 4 = 5) → all in bin 2 ([3, 6])
assert.deepStrictEqual(O.persistenceLog2All.slice(0, 4), [0, 0, 3, 0]);
// depth: id 0's c0 reaches 4 generations (bin 2); ids 2, 3, 5 one generation (bin 1); ids 6, 8, 9 and founder 10's two never passed on (bin 0)
assert.deepStrictEqual(O.depthLog2All.slice(0, 4), [5, 3, 1, 0]);
const [r0, r1] = out.rows;
assert.deepStrictEqual([r0.originsExtinct, r0.persistenceMedian, r1.originsExtinct, r1.persistenceMedian, r1.persistenceMean], [1, 5, 2, 5.5, 5.5]);
ok('persistence of extinct origins and depth of all origins (log2 bins), per-condition medians');

// ── rows = the in-memory pass
const evo = FGEA.evolutionFromLog(L, {ncond: NC, n: 2, exportTick: T, windowTicks: W, sampleTicks: opts.sampleTicks});
for (let c = 0; c < NC; c++) for (const k of Object.keys(evo.rows[c])) assert.deepStrictEqual(out.rows[c][k], evo.rows[c][k], `row ${c} ${k}`);
assert.deepStrictEqual(Array.from(out.reconstruction.carriers), Array.from(evo.reconstruction.carriers));
assert.deepStrictEqual(Array.from(out.reconstruction.carrierOut), Array.from(evo.reconstruction.carrierOut));
ok('per-condition rows and reconstruction equal FGEA.evolutionFromLog');

// ── chunking, checkpoints and the genome-reading path do not change anything
const ref = strip(out);
for (const ch of [1, 2, 3, 7]) {
    assert.deepStrictEqual(strip(streamed(ch)), ref, 'chunk ' + ch);
    for (let k = 1; k * ch < N; k++) assert.deepStrictEqual(strip(streamed(ch, {stopAfter: k})), ref, `chunk ${ch}, restored after ${k}`);
}
assert.deepStrictEqual(strip(streamed(4, {genomes: true})), ref, 'genomes instead of deltas');
ok('identical for chunks of 1, 2, 3, 7 and all; after a checkpoint and restore at every chunk; and from whole genomes');

fs.rmSync(tmp, {recursive: true, force: true});
console.log(`\n${passed} checks passed`);
