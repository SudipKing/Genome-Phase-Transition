// Rule ablation and add-back experiments from a saved checkpoint.
//
// usage:
//   node analysis/experiment.js --checkpoint analysis/runs/x/checkpoints/tick-20000.hxck \
//        --rules 12,45 --reps 5 --ticks 20000 --out analysis/experiments/exp1 \
//        [--target all | --targetFounder F | --targetGenome '<252-char genome>' --targetRadius 4] \
//        [--arms control,ablation,addback] [--addBackAfter 2000] [--seedBase 1000] [--seeds 11,12,13] \
//        [--phase "RB full"] [--phaseHold 3] [--parallel 1] [--exactControl] [--allowConcurrent]
//
// Arms (each replicate seed is used once per arm, so arms are paired by seed):
//   control   — the checkpoint population, unmodified, continued with the replicate's seed.
//   ablation  — the selected rules removed (set to "no rule") from every targeted organism's
//               genome at the checkpoint; genome size is updated, which also lowers that
//               organism's reproduction threshold k·genomeSize (reported, not hidden).
//   addback   — ablated as above, run --addBackAfter ticks, then every living descendant of a
//               targeted organism gets the rule back with the output its checkpoint ancestor had.
//               With --addBackAfter 0 it is exactly the control.
//   exact     — (--exactControl) control continued with the checkpoint's own saved RNG state:
//               reproduces the source run tick for tick (a validation of the checkpoint).
//
// Randomness: every arm of replicate r starts from the same state and the same RNG seed. The
// intervention changes how many random numbers each tick draws (e.g. different living cells
// draw pDeath), so the paired runs diverge from the first tick; they are paired by seed, not
// matched trajectories. Effects are therefore judged across replicates, never from one pair.
//
// The checkpoint file is only read. Results go to --out (experiment.json, replicates.csv).

const fs = require('fs');
const path = require('path');
const {Worker, isMainThread, parentPort, workerData} = require('worker_threads');
const {createSim} = require('./sim.js');
const checkpoint = require('./checkpoint.js');
const FGEA = require('./fgea-core.js');

const seedToState = seed => ((seed >>> 0) ^ 0xA5A5A5A5) | 0;   // same initial state createSim uses

function selectTargets(h, opts) {
    const {N, ncond, color, genomes, ancestorId} = h, out = [];
    let ref = null;
    if (opts.targetGenome) ref = FGEA.decodeGenome(opts.targetGenome);
    for (let i = 0; i < N; i++) {
        if (color[i] === -1) continue;
        if (opts.targetFounder !== undefined && ancestorId[i] !== opts.targetFounder) continue;
        if (ref) {
            let d = 0; for (let c = 0; c < ncond; c++) if ((genomes[i * ncond + c] === -1) !== (ref[c] === -1)) d++;
            if (d > (opts.targetRadius || 0)) continue;
        }
        out.push(i);
    }
    return out;
}
function setRules(h, cells, rules, valuesFor) {
    const {ncond, genomes, genomeSize} = h; let changed = 0;
    for (const i of cells) {
        for (const c of rules) {
            const v = valuesFor(i, c);
            if (v === undefined || genomes[i * ncond + c] === v) continue;
            genomes[i * ncond + c] = v; changed++;
        }
        let s = 0; for (let c = 0; c < ncond; c++) if (genomes[i * ncond + c] !== -1) s++;
        genomeSize[i] = s;
    }
    return changed;
}
function rawLabel(pop, colors, present = 0.08, full = 0.95) {
    if (pop < 0.01) return 'extinct';
    return (colors.map((f, i) => f > present ? FGEA.SYM[i] : '').join('') || '?') + (pop >= full ? ' full' : '');
}

// One replicate of one arm. Returns per-sample series and summary metrics.
function runJob(job) {
    const ckpt = checkpoint.read(job.checkpoint);
    const H = ckpt.header;
    const sim = createSim({seed: H.seed || 1, params: H.params});
    checkpoint.restore(sim, ckpt, {rngState: job.arm === 'exact' ? undefined : seedToState(job.seed)});
    const h = sim.hexca, ncond = h.ncond, n = h.n;
    const rules = job.rules;
    // Every organism alive at the checkpoint becomes its own "experiment founder" (ancestorId has
    // no effect on dynamics), so add-back can find each descendant's checkpoint ancestor.
    const original = new Map(), targets = selectTargets(h, job.target);
    for (const i of targets) original.set(i, Int8Array.from(h.genomes.subarray(i * ncond, (i + 1) * ncond)));
    for (let i = 0; i < h.N; i++) if (h.color[i] !== -1) h.ancestorId[i] = i;
    let removed = 0, restored = 0, restoredOrganisms = 0, genomeSizeDrop = 0;
    if (job.arm === 'ablation' || job.arm === 'addback') {
        const before = targets.reduce((s, i) => s + h.genomeSize[i], 0);
        removed = setRules(h, targets, rules, () => -1);
        genomeSizeDrop = targets.length ? (before - targets.reduce((s, i) => s + h.genomeSize[i], 0)) / targets.length : 0;
    }
    const instr = sim.attachInstrumentation();
    const P = sim.P, period = P.reportingPeriod, series = [];
    const startTick = h.tick;
    let extinctTick = null, reachedTick = null, hold = 0;
    for (let t = 1; t <= job.ticks; t++) {
        if (job.arm === 'addback' && t === job.addBackAfter + 1) {
            const cells = []; for (let i = 0; i < h.N; i++) if (h.color[i] !== -1 && original.has(h.ancestorId[i])) cells.push(i);
            restored = setRules(h, cells, rules, (i, c) => { const g = original.get(h.ancestorId[i])[c]; return g === -1 ? undefined : g; });
            restoredOrganisms = cells.length;
            instr.recount();
        }
        sim.step();
        if (h.tick % period !== 0 && t !== job.ticks) continue;
        const s = h.currentStats, live = s.liveCount, rec = instr.flush();
        const genomeCounts = new Map();
        for (let i = 0; i < h.N; i++) if (h.color[i] !== -1) { const k = Buffer.from(h.genomes.buffer, h.genomes.byteOffset + i * ncond, ncond).toString('latin1'); genomeCounts.set(k, (genomeCounts.get(k) || 0) + 1); }
        let simpson = 0; for (const [, c] of genomeCounts) simpson += (c / Math.max(1, live)) ** 2;
        const colors = s.colorCounts.map(c => live ? c / live : 0), pop = live / h.N;
        const label = rawLabel(pop, colors, job.present, job.full);
        const targetCarriers = rules.map(c => rec.carriers[c]);
        series.push({tick: h.tick, pop, colors, label, births: rec.scalars.births, deaths: rec.scalars.ruleDeaths + rec.scalars.randomDeaths,
            meanGenome: live ? s.genomeSizeSum / live : 0, distinctGenomes: genomeCounts.size, effGenomes: simpson > 0 ? 1 / simpson : 0,
            ruleEntropy: sim.stats.rs.entropySeries.length ? sim.stats.rs.entropySeries[sim.stats.rs.entropySeries.length - 1] : null,
            functionalDiversity: FGEA.functionalDiversity(rec), targetCarriers, targetPrevalence: live ? targetCarriers.map(c => c / live) : targetCarriers.map(() => 0)});
        if (live === 0 && extinctTick === null) { extinctTick = h.tick; break; }
        if (job.phase && reachedTick === null) { hold = label === job.phase ? hold + 1 : 0; if (hold >= job.phaseHold) reachedTick = series[series.length - job.phaseHold].tick; }
    }
    // Final dominant structure: consensus genome (majority output per condition).
    const P2 = new Float64Array(ncond * (n + 1)); let alive = 0;
    for (let i = 0; i < h.N; i++) if (h.color[i] !== -1) { alive++; for (let c = 0; c < ncond; c++) P2[c * (n + 1) + h.genomes[i * ncond + c] + 1]++; }
    let consensus = '';
    for (let c = 0; c < ncond; c++) { let best = 0; for (let o = 1; o <= n; o++) if (P2[c * (n + 1) + o] > P2[c * (n + 1) + best]) best = o; consensus += best ? FGEA.SYM[best - 1] : '.'; }
    const last = series[series.length - 1], m = a => a.length ? FGEA.mean(a) : null;
    const firstReappear = series.find(x => x.targetCarriers.some(v => v > 0));
    return {arm: job.arm, seed: job.seed, startTick, endTick: h.tick, removed, genomeSizeDrop, restored, restoredOrganisms, targets: targets.length,
        series, consensus,
        metrics: {
            survived: last && last.pop > 0 ? 1 : 0, extinctionTicks: extinctTick === null ? null : extinctTick - startTick,
            finalPop: last ? last.pop : 0, finalLabel: last ? last.label : 'extinct',
            phaseReached: job.phase ? (reachedTick !== null ? 1 : 0) : null, ticksToPhase: reachedTick === null ? null : reachedTick - startTick,
            meanBirths: m(series.map(x => x.births)), meanPop: m(series.map(x => x.pop)),
            finalEffGenomes: last ? last.effGenomes : 0, meanEffGenomes: m(series.map(x => x.effGenomes)),
            finalRuleEntropy: last ? last.ruleEntropy : null, meanFunctionalDiversity: m(series.map(x => x.functionalDiversity)),
            finalMeanGenome: last ? last.meanGenome : 0,
            targetFinalPrevalence: last ? m(last.targetPrevalence) : 0, targetMaxPrevalence: Math.max(0, ...series.map(x => m(x.targetPrevalence) || 0)),
            targetReappearTicks: firstReappear ? firstReappear.tick - startTick : null,
            ...Object.fromEntries((last ? last.colors : []).map((v, k) => ['finalColour' + FGEA.SYM[k], v])),
        }};
}

if (!isMainThread) {
    parentPort.postMessage(runJob(workerData));
} else if (require.main === module) {
    main().catch(e => { console.error(e); process.exit(1); });
}

function parseArgs() {
    const a = {};
    for (let i = 2; i < process.argv.length; i++) {
        const k = process.argv[i]; if (!k.startsWith('--')) continue;
        const v = process.argv[i + 1]; if (v === undefined || v.startsWith('--')) a[k.slice(2)] = true; else { a[k.slice(2)] = v; i++; }
    }
    return a;
}

async function runAll(jobs, parallel) {
    const results = new Array(jobs.length); let next = 0;
    const runOne = idx => new Promise((resolve, reject) => {
        const w = new Worker(__filename, {workerData: jobs[idx]});
        w.once('message', r => { results[idx] = r; resolve(); }); w.once('error', reject);
        w.once('exit', code => { if (code !== 0 && !results[idx]) reject(new Error('worker exited ' + code)); });
    });
    const lanes = Array.from({length: Math.max(1, parallel)}, async () => {
        while (next < jobs.length) { const idx = next++; const t0 = Date.now(); await runOne(idx); console.error(`  ${jobs[idx].arm} seed ${jobs[idx].seed} done (${((Date.now() - t0) / 1000).toFixed(0)}s)`); }
    });
    await Promise.all(lanes);
    return results;
}

function describe(summary, arms, phase) {
    const lines = [], E = summary.effects, fmt = v => v === null || v === undefined ? 'n/a' : Math.abs(v) >= 100 ? v.toFixed(0) : (+v).toPrecision(3);
    const key = ['survived', 'phaseReached', 'ticksToPhase', 'meanBirths', 'meanPop', 'meanEffGenomes', 'meanFunctionalDiversity', 'finalRuleEntropy', 'targetFinalPrevalence'];
    for (const arm of arms.filter(a => a !== 'control' && a !== 'exact')) {
        if (!E[arm]) continue;
        lines.push(`${arm} vs control (paired by seed):`);
        for (const k of key) {
            const e = E[arm][k]; if (!e || !e.pairs) continue;
            const verdict = e.pairs < 3 ? ' — too few replicate pairs to judge consistency'
                : e.ciExcludesZero && e.consistent ? ' — same direction in every pair and CI excludes 0'
                : e.ciExcludesZero ? ' — CI excludes 0 but direction not unanimous'
                : e.consistent ? ' — same direction in every pair but CI includes 0' : ' — no consistent effect';
            lines.push(`  ${k}: mean difference ${fmt(e.meanDiff)} [95% bootstrap CI ${fmt(e.lo)}, ${fmt(e.hi)}], ${e.positive} up / ${e.negative} down / ${e.zero} same of ${e.pairs} pairs` + verdict);
        }
    }
    if (phase) lines.push(`Phase "${phase}" reached: ` + arms.map(a => `${a} ${summary.byArm[a]?.phaseReached?.values.filter(v => v === 1).length ?? 0}/${summary.byArm[a]?.phaseReached?.n ?? 0}`).join(', '));
    lines.push('Interpretation limits: effects are differences between replicate distributions. A rule is not "essential" because removing it changed one run; ' +
        'ablation also lowers genome size and so the reproduction threshold; paired runs share a seed but not a trajectory.');
    return lines;
}

async function main() {
    const a = parseArgs();
    if (!a.checkpoint || !a.rules) { console.error('need --checkpoint and --rules'); process.exit(2); }
    const ckptPath = path.resolve(a.checkpoint);
    const before = checkpoint.read(ckptPath);
    const H = before.header;
    const rules = String(a.rules).split(',').map(Number);
    if (rules.some(c => !(c >= 0 && c < H.ncond))) throw new Error('rule index out of range 0..' + (H.ncond - 1));
    const reps = parseInt(a.reps || '5'), ticks = parseInt(a.ticks || '10000');
    const seeds = a.seeds ? String(a.seeds).split(',').map(Number) : Array.from({length: reps}, (_, r) => parseInt(a.seedBase || '1000') + r);
    const arms = String(a.arms || 'control,ablation,addback').split(',');
    if (a.exactControl && !arms.includes('exact')) arms.push('exact');
    const target = {};
    if (a.targetFounder !== undefined) target.targetFounder = parseInt(a.targetFounder);
    if (a.targetGenome) { target.targetGenome = a.targetGenome; target.targetRadius = parseInt(a.targetRadius || '0'); }
    // Default target phase: the source run's final operational label, if its samples are next to the checkpoint.
    let phase = a.phase || null, phaseSource = a.phase ? 'user' : null;
    if (!phase) {
        const runDir = path.dirname(path.dirname(ckptPath)), sp = path.join(runDir, 'samples.json');
        if (fs.existsSync(sp)) { const S = JSON.parse(fs.readFileSync(sp, 'utf8')).samples; const s = S[S.length - 1]; phase = rawLabel(s.pop, s.colors); phaseSource = 'source run final label'; }
    }
    const addBackAfter = a.addBackAfter !== undefined ? parseInt(a.addBackAfter) : Math.round(ticks / 10);
    const jobs = [];
    for (const arm of arms) for (const seed of (arm === 'exact' ? [seeds[0]] : seeds))
        jobs.push({checkpoint: ckptPath, arm, seed, rules, ticks, target, addBackAfter, phase, phaseHold: parseInt(a.phaseHold || '3'), present: 0.08, full: 0.95});
    const out = path.resolve(a.out || path.join(__dirname, 'experiments', 'exp-' + Date.now()));
    if (path.resolve(out) === path.dirname(ckptPath)) throw new Error('--out must not be the checkpoint folder');
    fs.mkdirSync(out, {recursive: true});
    const ci = FGEA.conditionInfo(H.conditions, H.n, H.useHistory);
    console.error(`experiment: ${jobs.length} simulations (${arms.join(', ')} × ${seeds.length} seeds), ${ticks} ticks from tick ${H.tick}; rules ${rules.map(c => ci[c] ? ci[c].label : c).join('; ')}`);
    const t0 = Date.now();
    // One simulation at a time by default (each worker holds a full simulation); --parallel K runs K
    // at once when the machine has the memory. Only one heavy job per machine unless --allowConcurrent.
    const release = require('./data/resources.js').acquireHeavyLock('experiment ' + out, {allowConcurrent: !!a.allowConcurrent});
    const results = await runAll(jobs, Math.min(jobs.length, parseInt(a.parallel || '1')));
    release();
    const after = checkpoint.read(ckptPath);
    if (after.sha256 !== before.sha256) throw new Error('checkpoint file changed during the experiment');
    const armsMap = {}; for (const r of results) (armsMap[r.arm] = armsMap[r.arm] || []).push(r);
    // Divergence from the paired control's final consensus genome (alternative structures).
    for (const r of results) {
        const c = (armsMap.control || []).find(x => x.seed === r.seed);
        r.metrics.consensusDistanceFromControl = c ? FGEA.pairDistance(FGEA.decodeGenome(r.consensus), FGEA.decodeGenome(c.consensus)).fine : null;
    }
    const summary = FGEA.summarizeExperiment({arms: armsMap});
    const conclusions = describe(summary, arms, phase);
    const result = {
        format: 'fgea-experiment-v1', software: {analysisVersion: FGEA.VERSION, node: process.version},
        config: {checkpoint: ckptPath, checkpointSha256: before.sha256, checkpointTick: H.tick, sourceRun: H.sourceRun || null, sourceSeed: H.seed ?? null,
            params: H.params, rules, ruleLabels: rules.map(c => ci[c] ? ci[c].label : null), target: Object.keys(target).length ? target : 'all living organisms',
            arms, seeds, ticks, addBackAfter, phase, phaseSource, phaseHold: parseInt(a.phaseHold || '3'),
            randomness: 'Each arm of a replicate restarts from the checkpoint with RNG state derived from the replicate seed (same derivation as run.js). Interventions change random-number consumption, so paired runs are paired by seed only.'},
        elapsedSeconds: (Date.now() - t0) / 1000,
        replicates: results, summary, conclusions,
    };
    fs.writeFileSync(path.join(out, 'experiment.json'), JSON.stringify(result));
    const rows = results.map(r => ({arm: r.arm, seed: r.seed, targets: r.targets, removed: r.removed, restored: r.restored, ...r.metrics}));
    fs.writeFileSync(path.join(out, 'replicates.csv'), FGEA.toCSV(rows));
    console.error(conclusions.join('\n'));
    console.error(`wrote ${path.join(out, 'experiment.json')} (${((Date.now() - t0) / 1000).toFixed(0)}s)`);
}

module.exports = {runJob, selectTargets, setRules, seedToState};
