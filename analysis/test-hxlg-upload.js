// Checks the analyzer page's .hxlg upload path, FGEA.readHxlgBlob (the page runs the same code via
// the embedded fgea-core.js; Node's fs.openAsBlob gives the same disk-backed Blob.slice API):
//   - the bundle equals `node analysis/fgea.js analyze file.hxlg --prepared` (the trusted chunked
//     reader + prepared dataset) on every field, for a run made here and any exports given;
//   - results do not depend on the chunk size;
//   - genomes held stay bounded by the living population, not the history;
//   - damaged, truncated and non-.hxlg files fail with specific messages.
// usage: node analysis/test-hxlg-upload.js [export.hxlg ...]   (exports are optional; run one at a time)
const assert = require('assert');
const fs = require('fs');
const os = require('os');
const path = require('path');
const {spawnSync} = require('child_process');
const FGEA = require('./fgea-core.js');

const T0 = Date.now();
let passed = 0;
const ok = name => { passed++; console.log('ok  ' + name); };
const tmp = fs.mkdtempSync(path.join(os.tmpdir(), 'fgea-hxlg-'));
const node = args => spawnSync(process.execPath, args, {cwd: path.join(__dirname, '..'), encoding: 'utf8'});

// The page's bundle minus what legitimately differs from the batch tool's: file identity
// (the page cannot hash a file it never loads whole), software record, timing and the
// wording of the last note (streamed vs prepared).
function comparable(b) {
    const y = JSON.parse(JSON.stringify(b));
    delete y.meta.sources; delete y.meta.software; delete y.meta.readStats; y.meta.notes = y.meta.notes.slice(0, -1);
    for (const k of ['seconds', 'source', 'preparedDir']) delete y.evolution[k];
    return y;
}
function diff(a, b, p = 'bundle', out = []) {
    if (typeof a !== 'object' || a === null || typeof b !== 'object' || b === null) { if (JSON.stringify(a) !== JSON.stringify(b)) out.push(p); return out; }
    for (const k of new Set([...Object.keys(a), ...Object.keys(b)])) diff(a[k], b[k], p + '.' + k, out);
    return out;
}
async function checkAgainstReference(file, label) {
    const work = path.join(tmp, 'prep-' + path.basename(file)), ref = path.join(tmp, 'ref-' + path.basename(file) + '.json');
    let p = node([path.join(__dirname, 'prepare.js'), file, '--work', work, '--quiet', '--allowConcurrent']); assert.strictEqual(p.status, 0, p.stderr);
    p = node([path.join(__dirname, 'fgea.js'), 'analyze', file, '--prepared', work, '--out', ref, '--noCsv', '--allowConcurrent']); assert.strictEqual(p.status, 0, p.stderr);
    const blob = await fs.openAsBlob(file);
    const b = await FGEA.readHxlgBlob(blob, {name: path.basename(file)});
    const d = diff(comparable(JSON.parse(fs.readFileSync(ref, 'utf8'))), comparable(b));
    assert.deepStrictEqual(d, [], 'differs from the reference at ' + d.slice(0, 5).join(', '));
    const st = b.meta.readStats, ev = b.evolution;
    assert.strictEqual(ev.organisms, st.organisms);
    ok(`${label}: page bundle identical to fgea.js --prepared (${ev.organisms.toLocaleString()} organisms, ${ev.edges.toLocaleString()} links, ` +
        `${ev.maxGeneration} generations, ${ev.aliveAtExport} alive; ${st.peakGenomesHeld} genomes held at most; ${st.seconds} s)`);
    fs.rmSync(work, {recursive: true, force: true});
    return b;
}

(async () => {
    // ── a run made here (run.js writes .hxlg without a population series)
    const runDir = path.join(tmp, 'run');
    const made = node([path.join(__dirname, 'run.js'), '--seed', '11', '--ticks', '1500', '--out', runDir, '--lineageGenomes',
        '--params', JSON.stringify({gridCols: 60, gridRows: 50, reportingPeriod: 100})]);
    assert.strictEqual(made.status, 0, made.stderr);
    const small = path.join(runDir, 'lineage-genomes.hxlg');
    const b = await checkAgainstReference(small, 'small run');

    // ── chunk-size independence and bounded genomes
    const blob = await fs.openAsBlob(small);
    const b997 = await FGEA.readHxlgBlob(blob, {name: path.basename(small), chunk: 997}), bOne = await FGEA.readHxlgBlob(blob, {name: path.basename(small), chunk: 1e9});
    assert.deepStrictEqual(diff(comparable(b), comparable(b997)), []); assert.deepStrictEqual(diff(comparable(b), comparable(bOne)), []);
    const cells = b.meta.params.gridCols * b.meta.params.gridRows;
    assert.ok(b.meta.readStats.peakGenomesHeld <= 2 * cells, `held ${b.meta.readStats.peakGenomesHeld} genomes for a ${cells}-cell grid`);
    let calls = 0; await FGEA.readHxlgBlob(blob, {chunk: 5000, onProgress: (done, total) => { calls++; assert.ok(done <= total); }});
    assert.strictEqual(calls, Math.ceil(b.evolution.organisms / 5000));
    ok(`identical for chunks of 997, 100 000 and one chunk; at most ${b.meta.readStats.peakGenomesHeld} genomes held (grid ${cells} cells); progress per chunk`);

    // ── damaged files fail with specific messages
    const bytes = fs.readFileSync(small), pre = FGEA.hxlgPrefix(bytes.subarray(0, 12));
    const {sections} = FGEA.hxlgHeader(bytes.subarray(12, 12 + pre.headerLength), bytes.length, pre.dataStart);
    const fails = async (buf, re, what) => {
        const f = path.join(tmp, 'bad.hxlg'); fs.writeFileSync(f, buf);
        await assert.rejects(FGEA.readHxlgBlob(await fs.openAsBlob(f)), re, what);
    };
    await fails(Buffer.from('{"format":"fgea-bundle-v1"}'), /HXLG marker/, 'JSON is not .hxlg');
    await fails(bytes.subarray(0, 8), /too short/, 'tiny file');
    await fails(bytes.subarray(0, bytes.length - 1000), /truncated: section \w+ ends past the end/, 'truncated');
    const v2 = Buffer.from(bytes); v2.writeUInt32LE(2, 4); await fails(v2, /unsupported .* version 2/, 'version');
    const hj = Buffer.from(bytes); hj[13] = 0x7d; await fails(hj, /header is damaged/, 'header JSON');
    const dc = Buffer.from(bytes); dc.writeUInt16LE(9999, pre.dataStart + sections.deltaCond.offset + 2 * 10); await fails(dc, /invalid rule change \(condition 9999/, 'delta condition');
    const bo = Buffer.from(bytes); bo.writeInt32LE(1 << 30, pre.dataStart + sections.birth.offset + 4 * 100); await fails(bo, /not in birth order/, 'birth order');
    ok('JSON, short, truncated, wrong-version, damaged-header, bad-rule and out-of-order files are refused with specific messages');

    // ── real exports given on the command line, one at a time
    for (const f of process.argv.slice(2)) await checkAgainstReference(path.resolve(f), path.basename(f));

    // ── the page uses this reader (and embeds this exact fgea-core.js: checked by test-fgea.js)
    const page = fs.readFileSync(path.join(__dirname, '..', 'functional-analyzer.html'), 'utf8');
    assert.match(page, /F\.readHxlgBlob\(f, \{name: f\.name, chunk: HXLG_CHUNK, onProgress\}\)/);
    assert.match(page, /if \(F\.isHxlg\(head\)\) return 'hxlg';/);
    assert.ok(page.includes(fs.readFileSync(path.join(__dirname, 'fgea-core.js'), 'utf8')), 'page embeds an outdated fgea-core.js: run node analysis/build-analyzer.js');
    ok('functional-analyzer.html detects .hxlg by its marker and reads it with FGEA.readHxlgBlob');

    fs.rmSync(tmp, {recursive: true, force: true});
    console.log(`\n${passed} checks passed in ${((Date.now() - T0) / 1000).toFixed(1)} s`);
})().catch(e => { console.error(e); process.exit(1); });
