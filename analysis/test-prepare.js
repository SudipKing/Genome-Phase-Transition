// Checks for the memory-bounded processing layer (analysis/data/*, analysis/prepare.js):
//   - prepared results equal the in-memory FGEA.evolutionFromLog pass and FGEA.genomeOf;
//   - results do not depend on the chunk size (byte-identical files);
//   - an interrupted preparation resumes after its last saved chunk and ends identical;
//   - finished stages are reused, and recomputed when their files go missing or inputs change;
//   - fgea.js analyze --prepared gives the same bundle as the in-memory path;
//   - the memory budget, the heavy-job lock and the streaming readers behave.
// Uses a small run made here (a few seconds); never a large one.
// usage: node analysis/test-prepare.js [--keep]
const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const zlib = require('zlib');
const {spawnSync} = require('child_process');
const FGEA = require('./fgea-core.js');
const OrganismLog = require('../organismlog.js');
const {HxlgReader, RecordStore, readJsonlStream} = require('./data/streams.js');
const {GenomeCodec} = require('./data/genome-store.js');
const {openDataset} = require('./data/dataset.js');
const R = require('./data/resources.js');

const T0 = Date.now();
let passed = 0;
const ok = name => { passed++; console.log('ok  ' + name); };
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'fgea-prepare-'));
const node = (args, env = {}) => spawnSync(process.execPath, args, {cwd: path.join(__dirname, '..'), env: {...process.env, ...env}, encoding: 'utf8'});
const prep = (work, extra = [], env) => node([path.join(__dirname, 'prepare.js'), runDir, '--work', work, '--quiet', '--allowConcurrent', ...extra], env);
const same = (a, b) => Buffer.compare(fs.readFileSync(a), fs.readFileSync(b)) === 0;
const FILES = ['organisms/generation.i32', 'genomes/genomes.bin', 'aggregates/inheritance.json', 'aggregates/carriers.i32', 'aggregates/carrier-out.i32', 'aggregates/origins.json'];
const ORIGIN_KEYS = ['origins', 'founderOrigins', 'mutationOrigins', 'originsExtinct', 'originsAlive', 'maxSpread', 'persistenceMedian', 'persistenceMean', 'alleleAgeGenerations', 'alleleAgeTicks',
    'aliveOriginsByOutput', 'aliveFoundersByOutput', 'aliveMutationOriginsByOutput', 'lineagesByOutput', 'mutationLineagesByOutput', 'convergent', 'convergentAcrossFounders'];

// ── a small run with genealogy, genomes and instrumentation
const runDir = path.join(tmp, 'run');
const made = node([path.join(__dirname, 'run.js'), '--seed', '7', '--ticks', '1200', '--out', runDir, '--lineageGenomes', '--instrument',
    '--params', JSON.stringify({gridCols: 60, gridRows: 50, reportingPeriod: 100})]);
assert.strictEqual(made.status, 0, made.stderr);
const hxlg = path.join(runDir, 'lineage-genomes.hxlg');
const buf = fs.readFileSync(hxlg), log = OrganismLog.parse(buf.buffer.slice(buf.byteOffset, buf.byteOffset + buf.byteLength)), H = log.header;
const S = JSON.parse(fs.readFileSync(path.join(runDir, 'samples.json'), 'utf8'));
console.log(`test run: ${H.organisms} organisms, ${H.deltas} deltas, export tick ${H.exportedAtTick}`);

// ── streaming readers
{
    const r = new HxlgReader(hxlg);
    let seen = 0, deltas = 0;
    for (const c of r.chunks(777)) {
        for (let i = 0; i < c.count; i++) { assert.strictEqual(c.parent[i], log.parent[c.start + i]); assert.strictEqual(c.death[i], log.death[c.start + i]); }
        for (let d = 0; d < c.deltaCond.length; d++) { assert.strictEqual(c.deltaCond[d], log.deltaCond[c.deltaBase + d]); assert.strictEqual(c.deltaVal[d], log.deltaVal[c.deltaBase + d]); }
        seen += c.count; deltas += c.deltaCond.length;
    }
    assert.strictEqual(seen, H.organisms); assert.strictEqual(deltas, H.deltas); r.close();
    // RecordStore: appended records read back through a cache much smaller than the file.
    const rs = new RecordStore(path.join(tmp, 'rs.bin'), 8, {cacheBytes: 4096, blockRecords: 16, create: true});
    const all = Buffer.alloc(8 * 1000); for (let i = 0; i < 1000; i++) all.writeDoubleLE(i * 1.5, i * 8);
    for (let s = 0; s < 1000; s += 300) rs.append(all.subarray(s * 8, Math.min(1000, s + 300) * 8));
    for (const i of [999, 0, 500, 3, 998, 17]) assert.strictEqual(rs.get(i).readDoubleLE(0), i * 1.5);
    assert.ok(rs.cache.size <= rs.maxBlocks); rs.truncate(10); assert.strictEqual(rs.records, 10); rs.close();
    // GenomeCodec round trip for 2-, 4- and 8-bit packing.
    for (const n of [3, 5, 20]) {
        const cd = new GenomeCodec(252, n), g = Int8Array.from({length: 252}, (_, c) => (c * 7) % (n + 1) - 1), rec = Buffer.alloc(cd.bytes);
        cd.encode(g, rec, 0); assert.deepStrictEqual(Array.from(cd.decode(rec, 0)), Array.from(g));
    }
    ok('streaming readers: chunked .hxlg reads, record store with a bounded cache, genome packing');
}

// ── jsonl streaming, including one gzip member per line (as run.js appends)
(async () => {
    const f = path.join(tmp, 'multi.jsonl.gz');
    fs.writeFileSync(f, Buffer.concat([zlib.gzipSync('{"a":1}\n'), zlib.gzipSync('{"a":2}\n'), zlib.gzipSync('{"a":3}\n')]));
    const got = []; for await (const o of readJsonlStream(f)) got.push(o.a);
    assert.deepStrictEqual(got, [1, 2, 3]);
    const act = []; for await (const o of readJsonlStream(path.join(runDir, 'activity.jsonl.gz'))) act.push(o.tick);
    assert.ok(act.length > 0);
    ok('readJsonlStream reads multi-member gzip line by line');
    rest();
})().catch(e => { console.error(e); process.exit(1); });

function rest() {
    // ── prepared aggregates equal the in-memory pass
    const wA = path.join(tmp, 'prepA');
    let p = prep(wA, ['--chunk', '50000']);
    assert.strictEqual(p.status, 0, p.stderr);
    const sampleTicks = S.samples.map(s => s.tick).filter(t => t <= H.exportedAtTick);
    const evo = FGEA.evolutionFromLog(log, {ncond: H.ncond, n: H.n, windowTicks: 100, exportTick: H.exportedAtTick, sampleTicks});
    const ds = openDataset(wA), inh = ds.inheritance(), rec = ds.reconstruction();
    for (const k of ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained']) assert.deepStrictEqual(inh.series[k], Array.from(evo.series[k]), 'series ' + k);
    for (let c = 0; c < H.ncond; c++) for (const k of ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained', 'unchangedRate', 'lossRate', 'gainRate', 'carriersAlive', 'aliveCarriersByOutput'])
        assert.deepStrictEqual(inh.rows[c][k], evo.rows[c][k], `condition ${c} ${k}`);
    assert.deepStrictEqual(rec.live, evo.reconstruction.live);
    assert.deepStrictEqual(Array.from(rec.carriers), Array.from(evo.reconstruction.carriers));
    assert.deepStrictEqual(Array.from(rec.carrierOut), Array.from(evo.reconstruction.carrierOut));
    const org = ds.manifest.layers.organisms;
    assert.strictEqual(org.edges, evo.edges); assert.strictEqual(org.aliveAtExport, evo.alive); assert.strictEqual(org.maxGeneration, evo.maxGeneration);
    const gen = FGEA.generations(log);
    for (const c of ds.organisms({chunk: 999})) for (let i = 0; i < c.count; i++) assert.strictEqual(c.generation[i], gen[c.start + i]);
    for (let k = 0; k < 400; k++) { const id = Math.floor(k * H.organisms / 400); assert.deepStrictEqual(Array.from(ds.genome(id)), Array.from(FGEA.genomeOf(log, id, H.ncond)), 'genome ' + id); }
    const aliveIds = []; for (const ids of ds.aliveAt(H.exportedAtTick, {chunk: 1234})) aliveIds.push(...ids);
    assert.deepStrictEqual(aliveIds, FGEA.aliveAt(log, H.exportedAtTick));
    for (const id of [0, 5, H.organisms - 1]) { assert.strictEqual(ds.value('founder', id), log.founder[id]); assert.strictEqual(ds.value('birth', id), log.birth[id]); }
    // allele-origin columns of the origins stage = evolutionFromLog (persistence and age are means/medians: equal to 1e-9)
    const ori = ds.origins();
    for (let c = 0; c < H.ncond; c++) for (const k of ORIGIN_KEYS) {
        const a = ori.rows[c][k], b = evo.rows[c][k];
        if (typeof b === 'number' && !Number.isInteger(b)) assert.ok(Math.abs(a - b) <= 1e-9 * Math.max(1, Math.abs(b)), `condition ${c} ${k}: ${a} vs ${b}`);
        else assert.deepStrictEqual(a, b, `condition ${c} ${k}`);
    }
    assert.ok(ori.rules.length > 0 && ori.events.novel.length === evo.nWin * H.ncond);
    ds.close();
    ok(`prepared layers equal the in-memory pass (${H.ncond} conditions, ${evo.nWin} windows, ${sampleTicks.length} sample ticks, generations, genomes, alive sets, allele origins)`);

    // ── chunk-size independence
    const wB = path.join(tmp, 'prepB');
    p = prep(wB, ['--chunk', '997']); assert.strictEqual(p.status, 0, p.stderr);
    const wC = path.join(tmp, 'prepC');
    p = prep(wC, ['--chunk', String(H.organisms + 10)]); assert.strictEqual(p.status, 0, p.stderr);
    for (const f of FILES) { assert.ok(same(path.join(wA, f), path.join(wB, f)), f + ' differs (997)'); assert.ok(same(path.join(wA, f), path.join(wC, f)), f + ' differs (one chunk)'); }
    ok('results are byte-identical for chunk sizes 997, 50 000 and one chunk');

    // ── interruption and resume
    const wD = path.join(tmp, 'prepD');
    p = prep(wD, ['--chunk', '3000'], {FGEA_FAIL_AFTER_CHUNKS: '5'});
    assert.strictEqual(p.status, 75, 'expected the forced stop');
    const st = JSON.parse(fs.readFileSync(path.join(wD, 'state', 'organisms.json'), 'utf8'));
    const firstStage = st.status === 'done' ? JSON.parse(fs.readFileSync(path.join(wD, 'state', 'genomes.json'), 'utf8')) : st;
    assert.ok(firstStage.status === 'running' && firstStage.recordsDone > 0, 'progress saved before the stop');
    // Resume with a different chunk size: the saved accumulator is chunk-agnostic.
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wD, '--chunk', '2000', '--allowConcurrent']);
    assert.strictEqual(p.status, 0, p.stderr);
    assert.match(p.stderr, /resuming after/);
    for (const f of FILES) assert.ok(same(path.join(wA, f), path.join(wD, f)), f + ' differs after resume');
    // A stop inside the last stage resumes there too.
    const wE = path.join(tmp, 'prepE');
    const chunksPerStage = Math.ceil(H.organisms / 3000);
    p = prep(wE, ['--chunk', '3000'], {FGEA_FAIL_AFTER_CHUNKS: String(2 * chunksPerStage + 2)}); assert.strictEqual(p.status, 75);
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wE, '--chunk', '3000', '--allowConcurrent']);
    assert.strictEqual(p.status, 0, p.stderr); assert.match(p.stderr, /\[organisms\] reused/); assert.match(p.stderr, /\[aggregates\] resuming/);
    for (const f of FILES) assert.ok(same(path.join(wA, f), path.join(wE, f)), f + ' differs after resume in the aggregates stage');
    // ... and a stop inside the origins stage, whose checkpoint is the streaming state (organisms alive, open origins).
    const wF = path.join(tmp, 'prepF');
    p = prep(wF, ['--chunk', '3000'], {FGEA_FAIL_AFTER_CHUNKS: String(3 * chunksPerStage + 3)}); assert.strictEqual(p.status, 75);
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wF, '--chunk', '1777', '--allowConcurrent']);
    assert.strictEqual(p.status, 0, p.stderr); assert.match(p.stderr, /\[aggregates\] reused/); assert.match(p.stderr, /\[origins\] resuming after 9,000/);
    for (const f of FILES) assert.ok(same(path.join(wA, f), path.join(wF, f)), f + ' differs after resume in the origins stage');
    ok('an interrupted preparation resumes after its last saved chunk (also with another chunk size) and ends identical');

    // ── reuse and invalidation
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wA, '--allowConcurrent']);
    assert.strictEqual(p.status, 0, p.stderr);
    assert.strictEqual((p.stderr.match(/reused/g) || []).length, 4, p.stderr);
    fs.rmSync(path.join(wA, 'genomes', 'genomes.bin'));
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wA, '--allowConcurrent']);
    assert.match(p.stderr, /\[organisms\] reused/); assert.match(p.stderr, /\[genomes\] finished earlier but its output files are missing/);
    assert.match(p.stderr, /\[aggregates\] inputs or settings changed|\[aggregates\] reused/);
    assert.ok(same(path.join(wA, 'genomes/genomes.bin'), path.join(wB, 'genomes/genomes.bin')));
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wA, '--windowTicks', '200', '--allowConcurrent']);
    assert.match(p.stderr, /\[genomes\] reused/); assert.match(p.stderr, /\[aggregates\] inputs or settings changed/); assert.match(p.stderr, /\[origins\] inputs or settings changed/);
    p = node([path.join(__dirname, 'prepare.js'), runDir, '--work', wA, '--allowConcurrent']);   // back to the default window
    ok('finished stages are reused; missing outputs and changed settings recompute only what depends on them');

    // ── fgea.js analyze: prepared path equals in-memory path on everything it computes
    const bMem = path.join(tmp, 'mem.json'), bPrep = path.join(tmp, 'prep.json');
    p = node([path.join(__dirname, 'fgea.js'), 'analyze', runDir, '--out', bMem, '--noCsv', '--allowConcurrent']); assert.strictEqual(p.status, 0, p.stderr);
    p = node([path.join(__dirname, 'fgea.js'), 'analyze', runDir, '--prepared', wA, '--out', bPrep, '--noCsv', '--allowConcurrent']); assert.strictEqual(p.status, 0, p.stderr);
    const A = JSON.parse(fs.readFileSync(bMem, 'utf8')), B = JSON.parse(fs.readFileSync(bPrep, 'utf8'));
    for (let c = 0; c < A.evolution.rows.length; c++) for (const [k, v] of Object.entries(A.evolution.rows[c])) assert.deepStrictEqual(B.evolution.rows[c][k], v, `bundle row ${c} ${k}`);
    for (const k of ['series', 'nWin', 'windowTicks', 'organisms', 'edges', 'aliveAtExport', 'exportTick', 'maxGeneration', 'reconstruction', 'origins', 'minConvergentCarriers']) assert.deepStrictEqual(B.evolution[k], A.evolution[k], 'evolution.' + k);
    for (const k of ['repeatedAcquisition', 'convergentAlleles']) assert.deepStrictEqual(B.evolution.patterns[k], A.evolution.patterns[k], 'patterns.' + k);
    assert.deepStrictEqual(B.ruleTable, A.ruleTable);
    assert.deepStrictEqual(B.evolution.patterns.founderDivergence, A.evolution.patterns.founderDivergence);
    assert.deepStrictEqual(B.evolution.patterns.perWindow, A.evolution.patterns.perWindow);
    for (const k of ['activity', 'phases', 'series']) assert.deepStrictEqual(B[k], A[k], k);
    if (A.functional) { assert.deepStrictEqual(B.functional.comparison, A.functional.comparison); assert.deepStrictEqual(B.functional.ancestry, A.functional.ancestry); }
    assert.ok(B.meta.notes.some(n => /prepared dataset/.test(n)));
    // Memory guard: a target too small for the in-memory path refuses with advice instead of crashing.
    p = node([path.join(__dirname, 'fgea.js'), 'analyze', runDir, '--out', path.join(tmp, 'x.json'), '--memory', '64', '--allowConcurrent']);
    if (fs.statSync(hxlg).size / 1048576 * 7 > 64) { assert.notStrictEqual(p.status, 0); assert.match(p.stderr, /prepare\.js/); }
    ok('fgea.js analyze --prepared matches the in-memory bundle, allele origins and rule histories included');

    // ── resource limits
    const mon = new R.Monitor({...R.DEFAULTS, memoryMB: 1}, {quiet: true});
    mon.begin('t', 10); assert.throws(() => mon.advance(1), R.MemoryBudgetError);
    assert.throws(() => R.loadConfig({memory: '100', cache: '80'}), /cache/);
    const release = R.acquireHeavyLock('test lock');
    const other = node(['-e', `require(${JSON.stringify(path.join(__dirname, 'data', 'resources.js'))}).acquireHeavyLock('second')`]);
    assert.notStrictEqual(other.status, 0); assert.match(other.stderr, /another resource-intensive job is running/);
    release();
    const third = node(['-e', `require(${JSON.stringify(path.join(__dirname, 'data', 'resources.js'))}).acquireHeavyLock('third')`]);
    assert.strictEqual(third.status, 0, third.stderr);
    ok('memory budget raises MemoryBudgetError; one heavy job at a time');

    if (!process.argv.includes('--keep')) fs.rmSync(tmp, {recursive: true, force: true}); else console.log('kept ' + tmp);
    console.log(`\n${passed} checks passed in ${((Date.now() - T0) / 1000).toFixed(1)} s`);
}
