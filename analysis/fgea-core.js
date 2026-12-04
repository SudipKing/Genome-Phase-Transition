// Functional Genome Evolution Analyzer (FGEA) — analysis core.
//
// Pure functions over plain data: no DOM, no file system, no Math.random (every random
// choice uses the seeded generator below), so the CLI pipeline (analysis/fgea.js), the
// browser page (functional-analyzer.html, which embeds a copy of this file) and the tests
// all run exactly the same code. analysis/build-analyzer.js copies this file into the page;
// analysis/test-fgea.js fails if the copy has drifted.
//
// Sections:
//   0. utilities and statistics       4. functional similarity (Component C)
//   1. measurement registry           5. phase detection and transitions (Component D)
//   2. rule activity (Component A)    6. cross-run convergence and colour relabeling
//   3. rule evolution (Component B)   7. experiment summaries

(function (root) {
'use strict';
const FGEA = {VERSION: 'fgea-1.0.0'};
const SYM = 'RGBYCM';

// ═════════════════════════════════════════════════════════════ 0. utilities
function mulberry32(seed) {
    let s = (seed >>> 0) ^ 0x5bd1e995;
    return function () {
        s = (s + 0x6D2B79F5) | 0;
        let t = Math.imul(s ^ (s >>> 15), 1 | s);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
    };
}
const sum = a => { let s = 0; for (const v of a) s += v; return s; };
const mean = a => a.length ? sum(a) / a.length : NaN;
function sd(a) {
    if (a.length < 2) return NaN;
    const m = mean(a); let v = 0;
    for (const x of a) v += (x - m) * (x - m);
    return Math.sqrt(v / (a.length - 1));
}
function quantile(a, q) {
    const s = Array.from(a).filter(Number.isFinite).sort((x, y) => x - y);
    if (!s.length) return NaN;
    const p = (s.length - 1) * q, lo = Math.floor(p), hi = Math.ceil(p);
    return s[lo] + (s[hi] - s[lo]) * (p - lo);
}
const median = a => quantile(a, 0.5);
const div = (a, b) => b > 0 ? a / b : null;   // null = undefined ratio (no denominator), never 0 or NaN
// Percentile bootstrap CI of a statistic over replicate values (seeded, reproducible).
function bootstrapCI(values, stat = mean, {reps = 2000, alpha = 0.05, seed = 1} = {}) {
    const v = values.filter(Number.isFinite);
    if (v.length < 2) return {lo: null, hi: null, n: v.length};
    const r = mulberry32(seed), out = new Float64Array(reps), buf = new Array(v.length);
    for (let b = 0; b < reps; b++) {
        for (let i = 0; i < v.length; i++) buf[i] = v[Math.floor(r() * v.length)];
        out[b] = stat(buf);
    }
    return {lo: quantile(out, alpha / 2), hi: quantile(out, 1 - alpha / 2), n: v.length};
}
// Wilson score interval for a proportion k/n.
function wilson(k, n, z = 1.96) {
    if (!(n > 0)) return {p: null, lo: null, hi: null, n: 0};
    const p = k / n, z2 = z * z, d = 1 + z2 / n;
    const c = (p + z2 / (2 * n)) / d, h = z * Math.sqrt(p * (1 - p) / n + z2 / (4 * n * n)) / d;
    return {p, lo: Math.max(0, c - h), hi: Math.min(1, c + h), n};
}
// Difference of two proportions with a normal-approximation 95% CI (Newcombe would be tighter at
// tiny n; we report n so small groups are visible).
function propDiff(k1, n1, k2, n2) {
    if (!(n1 > 0 && n2 > 0)) return {diff: null, lo: null, hi: null};
    const p1 = k1 / n1, p2 = k2 / n2, se = Math.sqrt(p1 * (1 - p1) / n1 + p2 * (1 - p2) / n2);
    return {diff: p1 - p2, lo: p1 - p2 - 1.96 * se, hi: p1 - p2 + 1.96 * se};
}
function ranks(a) {
    const idx = a.map((v, i) => [v, i]).sort((x, y) => x[0] - y[0]), r = new Array(a.length);
    for (let i = 0; i < idx.length;) {
        let j = i; while (j + 1 < idx.length && idx[j + 1][0] === idx[i][0]) j++;
        for (let k = i; k <= j; k++) r[idx[k][1]] = (i + j) / 2 + 1;
        i = j + 1;
    }
    return r;
}
function pearson(x, y) {
    const n = x.length; if (n < 3) return null;
    const mx = mean(x), my = mean(y); let sxy = 0, sxx = 0, syy = 0;
    for (let i = 0; i < n; i++) { const a = x[i] - mx, b = y[i] - my; sxy += a * b; sxx += a * a; syy += b * b; }
    return sxx > 0 && syy > 0 ? sxy / Math.sqrt(sxx * syy) : null;
}
function spearman(x, y) {
    const keep = [];
    for (let i = 0; i < x.length; i++) if (Number.isFinite(x[i]) && Number.isFinite(y[i])) keep.push(i);
    return pearson(ranks(keep.map(i => x[i])), ranks(keep.map(i => y[i])));
}
// Mann–Kendall trend statistic and Sen's slope. p assumes independent samples (time series
// here are autocorrelated, so p is optimistic; it is reported as a screen, not a test).
function trend(y, x) {
    x = x || y.map((_, i) => i);
    const pts = []; for (let i = 0; i < y.length; i++) if (Number.isFinite(y[i])) pts.push([x[i], y[i]]);
    const n = pts.length; if (n < 4) return {n, tau: null, p: null, slope: null};
    let S = 0; const slopes = [];
    for (let i = 0; i < n; i++) for (let j = i + 1; j < n; j++) {
        const d = pts[j][1] - pts[i][1]; S += Math.sign(d);
        if (pts[j][0] !== pts[i][0]) slopes.push(d / (pts[j][0] - pts[i][0]));
    }
    const varS = n * (n - 1) * (2 * n + 5) / 18;
    const z = S === 0 ? 0 : (S - Math.sign(S)) / Math.sqrt(varS);
    return {n, tau: S / (n * (n - 1) / 2), z, p: 2 * (1 - normCdf(Math.abs(z))), slope: median(slopes)};
}
function normCdf(z) {   // Abramowitz–Stegun 7.1.26
    const t = 1 / (1 + 0.3275911 * Math.abs(z) / Math.SQRT2);
    const e = 1 - (((((1.061405429 * t - 1.453152027) * t) + 1.421413741) * t - 0.284496736) * t + 0.254829592) * t * Math.exp(-z * z / 2);
    return z >= 0 ? (1 + e) / 2 : (1 - e) / 2;
}
// Hill number of order 1: exp(Shannon entropy) of a vector of non-negative weights.
function hill1(w) {
    let t = 0; for (const v of w) t += v;
    if (!(t > 0)) return 0;
    let h = 0; for (const v of w) if (v > 0) { const p = v / t; h -= p * Math.log(p); }
    return Math.exp(h);
}
function permutations(k) {
    if (k === 1) return [[0]];
    const out = [];
    for (const p of permutations(k - 1)) for (let i = 0; i <= p.length; i++) out.push([...p.slice(0, i), k - 1, ...p.slice(i)]);
    return out.sort((a, b) => a.join('').localeCompare(b.join('')));
}
function toCSV(rows, columns) {
    columns = columns || (rows.length ? Object.keys(rows[0]) : []);
    const esc = v => {
        if (v === null || v === undefined) return '';
        if (typeof v === 'number') return Number.isFinite(v) ? String(+v.toPrecision(10)) : '';
        const s = typeof v === 'object' ? JSON.stringify(v) : String(v);
        return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s;
    };
    return [columns.join(','), ...rows.map(r => columns.map(c => esc(r[c])).join(','))].join('\n') + '\n';
}
Object.assign(FGEA, {mulberry32, mean, sd, quantile, median, bootstrapCI, wilson, propDiff, spearman, pearson, trend, hill1, permutations, toCSV, SYM});

// ═════════════════════════════════════════════════════════════ 1. measurement registry
// Every number the analyzer shows is described here. kind:
//   observed     — counted directly by the simulation or read from exported state
//   derived      — arithmetic on observed counts (ratios, sums over windows)
//   association  — compares groups of organisms; NOT evidence that a rule causes anything
//   inferred     — reconstructed from the family tree (depends on complete genealogy)
//   statistical  — a model-based detection (change points, trends, nulls)
//   experimental — difference between intervention and control simulations
const M = (id, label, kind, what, how, requires, assumptions, cannot) => ({id, label, kind, what, how, requires, assumptions, cannot});
FGEA.MEASURES = [
    // ── A. presence
    M('carriers', 'Carriers', 'observed', 'Living organisms whose genome has a rule for the condition (any output).',
        'Exact count kept by the instrumentation (incremented at each birth, decremented at each death); value at the end of the window.',
        'activity.jsonl (--instrument) or genome snapshots', 'None.', 'Says nothing about whether the rule is ever used.'),
    M('prevalence', 'Prevalence', 'derived', 'Average share of the living population carrying the rule over the window.',
        'carrierTicks / liveTicks: carriers summed every tick ÷ living organisms summed every tick.', 'activity.jsonl',
        'Time-averaged; a rule that sweeps late in the window is under-represented relative to its end value.', 'Presence is not activation and not benefit.'),
    M('uniqueGenomes', 'Unique genomes carrying', 'observed', 'Distinct exact genomes in the population that contain the rule.',
        'From the genome snapshot at the sample tick: unique genomes with a non-empty entry at the condition.', 'genome-snapshots.jsonl.gz', 'None.', ''),
    M('initialPrior', 'Initial-genome prior', 'derived', 'Probability a founder genome carried the rule at tick 0.',
        'genomeP + (1 − genomeP)·n_dead/6 (hexca.js _generateRandomGenome).', 'run parameters',
        'Founders draw each rule independently.', 'Rules with prior 1 (6 empty neighbours) are present at the start by construction; their prevalence is not evidence of selection.'),
    // ── A. exposure
    M('exposure', 'Exposure (encounters)', 'observed', 'Times a living organism was in the rule\'s neighbourhood condition, whether or not it carried the rule.',
        'Counted for every living cell every tick, in the compute pass, before the rule is looked up.', 'activity.jsonl',
        'Each living cell encounters exactly one condition per tick.', 'Exposure is not activation: non-carriers die on exposure.'),
    M('exposureRate', 'Exposure rate', 'derived', 'Encounters per living organism-tick.', 'exposure / liveTicks.', 'activity.jsonl', 'None.', ''),
    M('distinctExposed', 'Distinct organisms exposed', 'observed', 'Organisms that met the condition at least once in the window.', 'Per-organism flag, reset each window and at birth.', 'activity.jsonl', 'None.', ''),
    // ── A. activation
    M('activation', 'Activations (executions)', 'observed', 'Times the rule was actually executed: the organism met the condition, had the rule, and its next colour became the rule\'s output.',
        'Counted in the compute pass at the moment the genome entry is applied.', 'activity.jsonl',
        'In this automaton a carrier that meets the condition always executes the rule; there is no other way for a rule to fire.',
        'Activation is not benefit: it records use, not effect.'),
    M('distinctActivators', 'Distinct organisms executing', 'observed', 'Organisms that executed the rule at least once in the window.', 'Per-organism flag, reset each window and at birth.', 'activity.jsonl', 'None.', ''),
    M('coverage', 'Exposure-adjusted activation', 'derived', 'Share of encounters with the condition that were met by carriers (and therefore executed).',
        'activation / exposure. The complement is the share of encounters that killed a non-carrier (fatal / exposure).', 'activity.jsonl',
        'Because carriers always execute, this equals the carrier share among exposed organisms, weighted by encounters.', 'Not a per-carrier probability of use (always 1 here).'),
    M('usageRate', 'Activations per carrier-tick', 'derived', 'How often a carrier uses the rule per tick of carrying it — activation relative to carriers\' lifetimes.',
        'activation / carrierTicks.', 'activity.jsonl', 'Carrier-ticks are counted at the end of each tick.', ''),
    M('transitionShare', 'Colour-changing share', 'derived', 'Share of executions whose output differs from the current colour (transitions earn energy; self-loops do not).',
        'transition / activation.', 'activity.jsonl', '', ''),
    M('outputs', 'Output distribution', 'observed', 'Executions by output colour: the state change that followed activation.', 'Counted per output at execution.', 'activity.jsonl', '', 'Different carriers can map the same condition to different outputs; this mixes them.'),
    M('energyShare', 'Energy contribution', 'observed', 'Share of all reproduction energy in the window earned by executions of this rule.',
        'energy / Σ energy, where energy per transition = depth of the new colour in the cell\'s move-to-front list (hexca.js).', 'activity.jsonl',
        'Exact accounting of the energy that drives reproduction when coherenceBonus = 0 (the default); coherence-bonus energy is not attributed to rules.', 'Energy accounting is not a counterfactual: without the rule the organism would have died or done something else.'),
    M('trigger', 'Reproduction triggers', 'observed', 'Executions that pushed the organism\'s energy across a reproduction threshold (queued a reproduction).',
        'Counted when the queue entry is created; trigSuccess/NoSpace/ParentDied record what happened to that attempt.', 'activity.jsonl',
        'The trigger is the last of many energy-earning executions.', 'The trigger rule did not "cause" the reproduction alone; see energy contribution.'),
    M('trigSuccessRate', 'Trigger success rate', 'derived', 'Share of triggered reproduction attempts that placed an offspring.', 'trigSuccess / trigger.', 'activity.jsonl', '', 'Failure is mostly about space (no empty cell in reach), not the rule.'),
    M('ruleDeathNext', 'Rule death on the next tick', 'derived', 'After executing the rule, the share of organisms that died on the following tick because they lacked a rule for the condition they then met.',
        'ruleDeathNext / followed (followed = executions whose organism was alive and processed the next tick).', 'activity.jsonl',
        'The next condition depends on the output colour and on neighbours that also changed.', 'Association only: neighbours and the rest of the genome decide the next condition too.'),
    M('randomDeathAfter', 'Random deaths after execution', 'observed', 'Executions followed by a random death in the same tick.', 'Counted at the pDeath draw.', 'activity.jsonl', 'pDeath is independent of rules.', 'Not an effect of the rule (control quantity: should track activation × pDeath).'),
    M('fatal', 'Fatal encounters (rule deaths)', 'observed', 'Encounters by organisms that lacked the rule — each one killed the organism (death on no-match).', 'Counted in the compute pass.', 'activity.jsonl', '', ''),
    // ── A. outcomes (associations)
    M('firedReproRate', 'Reproduced | executed', 'association', 'Among organisms that died in the window and had executed the rule at least once in their life, the share with ≥1 offspring.',
        'firedReproduced / firedDeaths (completed lifetimes only).', 'activity.jsonl',
        'Completed lifetimes only: organisms still alive at the end are not counted (right-censoring); organisms alive when instrumentation started are excluded (left-censoring).',
        'Not causal. Organisms that live longer execute more distinct rules AND have more time to reproduce, so executed-vs-not comparisons are confounded by lifespan.'),
    M('carriedNotFiredReproRate', 'Reproduced | carried, never executed', 'association', 'Same, for organisms that carried the rule but never executed it.', '(carriedReproduced − firedReproduced) / (carriedDeaths − firedDeaths).', 'activity.jsonl', 'As above.', 'As above.'),
    M('reproAssociation', 'Reproduction association', 'association', 'Difference in the share reproducing: executed minus carried-but-never-executed, with a 95% CI.',
        'propDiff (normal approximation).', 'activity.jsonl', 'Lifetimes treated as independent.',
        'A positive value means users of the rule reproduced more often, not that the rule made them. Lifespan confounds it; compare offspringPerTick.'),
    M('offspringPerTick', 'Offspring per lifetime-tick | executed', 'association', 'Offspring per tick lived among organisms that executed the rule (rate, less sensitive to lifespan than the share reproducing).',
        'firedOffspring / firedLifespan.', 'activity.jsonl', 'Completed lifetimes.', 'Not causal.'),
    M('survivalAssociation', 'Lifespan | executed', 'association', 'Mean lifespan of organisms that executed the rule vs carried but never executed.',
        'firedLifespan / firedDeaths vs (carriedLifespan − firedLifespan)/(carriedDeaths − firedDeaths).', 'activity.jsonl', 'Completed lifetimes.',
        'Reverse causation: long-lived organisms meet more conditions, so they execute more rules.'),
    // ── B. evolution
    M('transmissions', 'Transmissions', 'inferred', 'Parent→child births where the parent carried the rule.', 'From the instrumented mutation step, or from parent and child genomes in the .hxlg family tree.', 'activity.jsonl or .hxlg', '', ''),
    M('unchangedRate', 'Fidelity', 'derived', 'Share of transmissions where the child kept the same output.', 'unchanged / transmissions.', 'activity.jsonl or .hxlg', '', ''),
    M('gainedPoint', 'Gains by point mutation', 'observed', 'Births where the child gained the rule by random reassignment (mutationRate).', 'Instrumented mutation branch.', 'activity.jsonl', '', ''),
    M('gainedPositive', 'Gains by positive insertion', 'observed', 'Births where the child gained the rule by positive insertion (condition met by some living cell earlier in the same tick, positiveRate).', 'Instrumented mutation branch.', 'activity.jsonl', '', ''),
    M('lostAtrophy', 'Losses by atrophy', 'observed', 'Births where the child lost a rule the parent had never executed (use-dependent atrophy).',
        'Instrumented mutation branch (local = condition met by some living cell earlier in the same tick; global = not met).', 'activity.jsonl',
        'Atrophy protects only rules the parent itself executed: hexca.js copies firedParent from the parent\'s own firedParent, which is never set, so grand-parental use does not protect a rule.',
        'Retention of executed rules is partly mechanical (atrophy protection), not only selection.'),
    M('lostPoint', 'Losses by point mutation', 'observed', 'Births where the child lost the rule by random reassignment to "no rule".', 'Instrumented mutation branch.', 'activity.jsonl', '', ''),
    M('origins', 'Independent origins', 'inferred', 'Separate events that created a rule allele (condition + output): founders that carried it and mutations that introduced it.',
        'Family-tree pass: an allele\'s origin is the most recent ancestor whose own genome change set it.', '.hxlg (complete genealogy)',
        'Genealogy is complete for the analysed ticks (--historyTicks not capped).', 'Two mutation origins of the same allele are convergent acquisition, not shared descent. Convergence flags require each copy to have ≥ minConvergentCarriers living carriers (default 1% of the living population): under mutation pressure almost every allele is re-acquired somewhere in a single organism. Alleles that two lineages both inherited from their random founder genomes are not counted as convergent.'),
    M('persistence', 'Allele persistence', 'inferred', 'How long an allele lineage lasted: from its origin\'s birth to the last death among organisms that inherited it unchanged.',
        'Family-tree pass; alleles still carried at export are right-censored.', '.hxlg', 'Complete genealogy.', 'Persistence is not selection: hitch-hiking and atrophy protection also preserve rules.'),
    M('alleleAge', 'Allele age in carriers', 'inferred', 'For living carriers, generations since the allele they carry arose.', 'generation(carrier) − generation(origin).', '.hxlg', '', ''),
    // ── C. similarity
    M('geneticDistance', 'Genetic distance', 'derived', 'Presence (rule in one genome only), output (both have it, different output) and fine (= presence + output) Hamming distances over all conditions.',
        'Same definitions as the genome cluster explorer (GA.pairDist).', 'genomes', '', 'Counts never-encountered conditions too.'),
    M('behaviourDistance', 'Behavioural distance', 'derived', 'Over conditions BOTH organisms actually met at least minExposure times: the share where their rules give different outputs.',
        'Unobserved conditions are excluded, not counted as equal or different. Pairs sharing fewer than minShared observed conditions are reported as unobserved.',
        'profiles.jsonl (--instrument)', 'An organism that met a condition executed its rule there, so output = behaviour.',
        'Behaviour under conditions neither met is unknown. Same output under shared conditions does not imply the same mechanism elsewhere.'),
    M('nicheOverlap', 'Niche overlap', 'derived', 'Jaccard overlap of the sets of conditions two organisms met.', '|A∩B| / |A∪B| over encountered conditions.', 'profiles.jsonl', '', 'Shaped by location as much as by genome.'),
    M('usageSimilarity', 'Usage similarity', 'derived', 'Cosine similarity of two organisms\' encounter-frequency vectors.', 'cos(e_A, e_B).', 'profiles.jsonl', '', 'Driven by age and local environment.'),
    M('lineageDistance', 'Lineage distance', 'inferred', 'Generations from each organism up to their most recent common ancestor (summed), and that ancestor\'s age.',
        'Walk both parent chains in the .hxlg.', '.hxlg of the same run', 'Complete genealogy.', 'Different founders = no common ancestor in the record (∞).'),
    M('functionalSignature', 'Functional signature', 'derived', 'The set of (condition → output) pairs an organism actually used ≥ minExposure times.',
        'From lifetime encounter profiles.', 'profiles.jsonl', '', 'Organisms with short lives have small signatures; compare within similar ages.'),
    M('functionalDiversity', 'Functional diversity', 'derived', 'Effective number of distinct (condition → output) behaviours executed in a window.',
        'Hill number of order 1 (exp Shannon entropy) of executions by (condition, output).', 'activity.jsonl', '', 'Environment-dependent: a population in a full grid meets fewer conditions.'),
    // ── D. phases
    M('changePoint', 'Change point', 'statistical', 'A sample tick where the mean of the standardised measurement vector shifts.',
        'Exact optimal partitioning (least-squares segment cost) with penalty β·d·log(T) and minimum segment length; each metric standardised by its robust noise scale (MAD of first differences).',
        'samples.json (+ activity.jsonl for functional metrics)', 'Piecewise-constant means with roughly independent noise. Real series are autocorrelated, so a low β over-segments.',
        'A change point is not by itself a dynamical phase transition; check robustness across β, segment length and metric sets.'),
    M('robustness', 'Transition robustness', 'statistical', 'Share of detector configurations (β × min segment × metric set) that place a change point within ±tolerance samples.',
        'Configurations are listed in the result; tolerance is configurable.', 'samples.json', 'The configuration grid spans "reasonable" choices; a different grid changes the number.', ''),
    M('thresholdPhase', 'Operational phase label', 'derived', 'Colours above a share threshold (default 8%) and whether occupancy ≥ full threshold (default 95%), with short blips merged.',
        'analysis/analyze.js definition, thresholds configurable; sensitivity across a grid of thresholds.', 'samples.json', 'Thresholds are conventions.', 'A threshold label is an operational classification, not proof of a phase transition.'),
    M('leadLag', 'Lead/lag', 'statistical', 'When each measurement first departs from its pre-transition baseline (|z| > zCrit for k consecutive samples), relative to the transition tick.',
        'Baseline mean and robust SD from the pre-window.', 'samples.json, activity.jsonl', 'Baseline is stationary.', 'Temporal precedence is not causation.'),
    // ── cross-run
    M('profileSimilarity', 'Rule-profile similarity', 'derived', '1 − mean total-variation distance between two populations\' per-condition output distributions (no rule + each colour), weighted by how much either population carries or uses the condition.',
        'As analysis/endpoints.js; under every colour relabeling the best one is reported alongside the raw value.', 'snapshots or activity', '', 'High similarity can come from shared initial priors (6-empty rules) and shared constraints; compare with the null.'),
    M('relabeling', 'Colour relabeling', 'derived', 'A permutation of colour labels applied to the condition\'s own colour, its neighbour counts and the rule output together.',
        'FGEA.colourSpace (same mapping as analysis/colours.js); verified against the simulation in test-fgea.js.', 'conditions table', 'The update rule is exactly symmetric under relabeling (verified with mutation and random death off). Founder MTF lists put the own colour first, then the others in increasing label order, and mutation draws output labels directly, so with mutation on the symmetry holds in distribution, not draw by draw.', ''),
    M('nullSimilarity', 'Null similarity', 'statistical', 'Similarity expected if the runs shared only coarse structure: each run\'s condition labels shuffled within classes of equal (own colour, empty-neighbour count).',
        'Seeded permutations applied after the best relabeling found for the observed pair (the relabeling is not re-optimised per null draw, so z is somewhat optimistic); observed similarity is reported as a z-score against them.', 'profiles', 'The shuffle preserves prior-driven structure.', 'A high z rules out only this null.'),
    M('recurrence', 'Recurrence across runs', 'derived', 'Number of independent runs in which a (relabeled) rule is carried by ≥ the prevalence threshold.', 'After canonical relabeling (dominant colour → R).', 'bundles', '', 'Runs with different surviving colours may relabel ambiguously; ties are listed.'),
    // ── experiments
    M('ablationEffect', 'Ablation effect', 'experimental', 'Difference between ablation and control replicates (same seeds) in an outcome.',
        'Per-replicate values, mean difference, seeded bootstrap 95% CI over replicates, and how many replicate pairs moved in the same direction.', 'experiment.json',
        'Replicates are paired by seed only: an intervention changes random-number consumption, so paired runs diverge immediately and are not matched trajectories.',
        'One run or one seed is not evidence. Removing a rule also lowers genome size, which lowers the reproduction threshold (k·genomeSize): effects mix rule loss and threshold change.'),
];
FGEA.measure = id => FGEA.MEASURES.find(m => m.id === id);

// ═════════════════════════════════════════════════════════════ conditions
// conds: rows [self, (prev if history), count colour 0..n-1].
function conditionInfo(conds, n, useHistory) {
    const off = useHistory ? 2 : 1;
    return conds.map((cond, c) => {
        const counts = cond.slice(off, off + n), live = counts.reduce((a, b) => a + b, 0);
        const nb = counts.map((v, k) => v ? v + SYM[k] : '').filter(Boolean);
        if (6 - live) nb.push((6 - live) + '·');
        return {c, self: cond[0], prev: useHistory ? cond[1] : null, counts, nDead: 6 - live,
            label: SYM[cond[0]] + (useHistory ? '(' + SYM[cond[1]] + ')' : '') + '|' + (nb.join(' ') || '—')};
    });
}
const ruleText = (info, out) => info.label + (out === undefined ? '' : ' → ' + (out < 0 ? '∅' : SYM[out]));
function initialPrior(info, params) { const g = params.genomeP; return info.map(ci => g + (1 - g) * ci.nDead / 6); }
// Genome string ('.RGB…') ↔ Int8Array of outputs (-1 none).
function decodeGenome(str) { const a = new Int8Array(str.length); for (let c = 0; c < str.length; c++) a[c] = str[c] === '.' ? -1 : SYM.indexOf(str[c]); return a; }
function encodeGenome(a) { let s = ''; for (let c = 0; c < a.length; c++) s += a[c] < 0 ? '.' : SYM[a[c]]; return s; }
Object.assign(FGEA, {conditionInfo, ruleText, initialPrior, decodeGenome, encodeGenome});

// ═════════════════════════════════════════════════════════════ 2. rule activity (A)
// records: activity.jsonl rows ({tickStart, tickEnd, tick, fields:{name:[ncond]}, output:[ncond*n],
// carriers, carrierOut, scalars}). Sums every additive field over records whose window lies
// inside [fromTick, toTick]; carriers are taken from the last record.
function aggregateActivity(records, {fromTick = -Infinity, toTick = Infinity} = {}) {
    const sel = records.filter(r => r.tickStart >= fromTick && r.tickEnd <= toTick);
    if (!sel.length) return null;
    const ncond = sel[0].carriers.length, agg = {fields: {}, scalars: {}, output: new Float64Array(sel[0].output.length),
        tickStart: sel[0].tickStart, tickEnd: sel[sel.length - 1].tickEnd, records: sel.length,
        carriers: Float64Array.from(sel[sel.length - 1].carriers), carrierOut: Float64Array.from(sel[sel.length - 1].carrierOut),
        liveEnd: sel[sel.length - 1].liveEnd};
    for (const f of Object.keys(sel[0].fields)) agg.fields[f] = new Float64Array(ncond);
    for (const f of Object.keys(sel[0].scalars)) agg.scalars[f] = 0;
    for (const r of sel) {
        for (const f in r.fields) { const a = agg.fields[f], b = r.fields[f]; for (let c = 0; c < ncond; c++) a[c] += b[c]; }
        for (const f in r.scalars) agg.scalars[f] += r.scalars[f];
        for (let q = 0; q < r.output.length; q++) agg.output[q] += r.output[q];
    }
    agg.ncond = ncond; agg.n = agg.output.length / ncond;
    return agg;
}

// One row per condition with observed counts and derived ratios. ctx: {info, prior?, uniqueGenomes?}
function ruleActivityTable(agg, ctx) {
    const F = agg.fields, S = agg.scalars, n = agg.n, rows = [];
    const totalEnergy = S.energy || sum(F.energy), totalAct = sum(F.activation), live = S.liveTicks;
    for (let c = 0; c < agg.ncond; c++) {
        const outs = []; for (let k = 0; k < n; k++) outs.push(agg.output[c * n + k]);
        const cOut = []; for (let k = 0; k < n; k++) cOut.push(agg.carrierOut[c * n + k]);
        const cnfD = F.carriedDeaths[c] - F.firedDeaths[c], cnfR = F.carriedReproduced[c] - F.firedReproduced[c];
        const cnfO = F.carriedOffspring[c] - F.firedOffspring[c], cnfL = F.carriedLifespan[c] - F.firedLifespan[c];
        const ncD = S.deaths - F.carriedDeaths[c], ncR = S.reproducedDead - F.carriedReproduced[c];
        const assoc = propDiff(F.firedReproduced[c], F.firedDeaths[c], cnfR, cnfD);
        const majority = cOut.indexOf(Math.max(...cOut));
        rows.push({
            c, rule: ctx.info[c].label, self: ctx.info[c].self, nDead: ctx.info[c].nDead,
            // presence
            carriers: agg.carriers[c], carrierShareEnd: div(agg.carriers[c], agg.liveEnd), prevalence: div(F.carrierTicks[c], live),
            majorityOutput: agg.carriers[c] > 0 ? majority : -1, outputAgreement: div(cOut[majority], agg.carriers[c]),
            uniqueGenomes: ctx.uniqueGenomes ? ctx.uniqueGenomes[c] : null, initialPrior: ctx.prior ? ctx.prior[c] : null,
            // exposure
            exposure: F.exposure[c], exposureRate: div(F.exposure[c], live), distinctExposed: F.distinctExposed[c],
            // activation
            activation: F.activation[c], distinctActivators: F.distinctActivators[c], coverage: div(F.activation[c], F.exposure[c]),
            usageRate: div(F.activation[c], F.carrierTicks[c]), activationShare: div(F.activation[c], totalAct),
            fatal: F.fatal[c], fatalShare: div(F.fatal[c], F.exposure[c]),
            transition: F.transition[c], transitionShare: div(F.transition[c], F.activation[c]), outputs: outs,
            energy: F.energy[c], energyShare: div(F.energy[c], totalEnergy), energyPerActivation: div(F.energy[c], F.activation[c]),
            trigger: F.trigger[c], trigSuccess: F.trigSuccess[c], trigSuccessRate: div(F.trigSuccess[c], F.trigger[c]),
            trigNoSpace: F.trigNoSpace[c], trigParentDied: F.trigParentDied[c],
            followed: F.followed[c], ruleDeathNext: F.ruleDeathNext[c], ruleDeathNextRate: div(F.ruleDeathNext[c], F.followed[c]),
            randomDeathAfter: F.randomDeathAfter[c],
            // outcomes (associations, completed lifetimes)
            firedDeaths: F.firedDeaths[c], firedReproRate: div(F.firedReproduced[c], F.firedDeaths[c]),
            firedOffspringMean: div(F.firedOffspring[c], F.firedDeaths[c]), firedLifespanMean: div(F.firedLifespan[c], F.firedDeaths[c]),
            firedOffspringPerTick: div(F.firedOffspring[c], F.firedLifespan[c]),
            carriedNotFiredDeaths: cnfD, carriedNotFiredReproRate: div(cnfR, cnfD), carriedNotFiredOffspringMean: div(cnfO, cnfD),
            carriedNotFiredLifespanMean: div(cnfL, cnfD), carriedNotFiredOffspringPerTick: div(cnfO, cnfL),
            nonCarrierDeaths: ncD, nonCarrierReproRate: div(ncR, ncD),
            reproAssociation: assoc.diff, reproAssociationLo: assoc.lo, reproAssociationHi: assoc.hi,
            // inheritance (instrumented)
            transmissions: F.transmissions[c], unchanged: F.unchanged[c], unchangedRate: div(F.unchanged[c], F.transmissions[c]),
            outputChanged: F.outputChanged[c], lostPoint: F.lostPoint[c], lostAtrophyLocal: F.lostAtrophyLocal[c], lostAtrophyGlobal: F.lostAtrophyGlobal[c],
            gainedPoint: F.gainedPoint[c], gainedPositive: F.gainedPositive[c],
        });
    }
    return rows;
}

// Optional composite for ranking rules worth investigating. Its formula is fixed and every
// component is shown next to it: score = mean over chosen components of the percentile rank
// (0–1) of that component across conditions with any carriers. Missing components are skipped.
FGEA.PRIORITY_COMPONENTS = ['prevalence', 'activationShare', 'coverage', 'energyShare', 'reproAssociation', 'unchangedRate', 'recurrence'];
function priorityScores(rows, components = FGEA.PRIORITY_COMPONENTS) {
    const used = components.filter(k => rows.some(r => r[k] !== null && r[k] !== undefined));
    const pct = {};
    for (const k of used) {
        const vals = rows.map(r => r[k]).filter(v => v !== null && v !== undefined && Number.isFinite(v)).sort((a, b) => a - b);
        pct[k] = v => { if (v === null || v === undefined || !Number.isFinite(v)) return null; let lo = 0, hi = vals.length; while (lo < hi) { const m = (lo + hi) >> 1; if (vals[m] <= v) lo = m + 1; else hi = m; } return vals.length > 1 ? (lo - 1) / (vals.length - 1) : 1; };
    }
    return rows.map(r => {
        const parts = {}; let s = 0, k = 0;
        for (const key of used) { const p = pct[key](r[key]); parts[key] = p; if (p !== null) { s += p; k++; } }
        return {c: r.c, score: k ? s / k : null, components: parts, nComponents: k};
    });
}
// Per-condition time series of a field (or ratio) across records.
function activitySeries(records, c, key) {
    return records.map(r => {
        const F = r.fields, S = r.scalars;
        switch (key) {
            case 'carriers': return r.carriers[c];
            case 'prevalence': return div(F.carrierTicks[c], S.liveTicks);
            case 'exposureRate': return div(F.exposure[c], S.liveTicks);
            case 'coverage': return div(F.activation[c], F.exposure[c]);
            case 'usageRate': return div(F.activation[c], F.carrierTicks[c]);
            case 'energyShare': return div(F.energy[c], S.energy);
            case 'gains': return F.gainedPoint[c] + F.gainedPositive[c];
            case 'losses': return F.lostPoint[c] + F.lostAtrophyLocal[c] + F.lostAtrophyGlobal[c];
            default: return F[key] ? F[key][c] : null;
        }
    });
}
// Population-level functional diversity of a window: Hill-1 of executions by (condition, output).
function functionalDiversity(record) { return hill1(record.output); }
function realizedBehaviours(record) { let k = 0; for (const v of record.output) if (v > 0) k++; return k; }
Object.assign(FGEA, {aggregateActivity, ruleActivityTable, priorityScores, activitySeries, functionalDiversity, realizedBehaviours});

// ═════════════════════════════════════════════════════════════ 3. rule evolution (B)
// log: parsed .hxlg (parent, founder, birth, death, deltaStart, deltaCond, deltaVal, header).
// Organism ids are sequential and parents always precede children, so a single forward pass
// per condition reconstructs every organism's allele there and the origin of that allele.
function generations(log) {
    const L = log.parent.length, gen = new Int32Array(L);
    for (let id = 0; id < L; id++) { const p = log.parent[id]; gen[id] = p < 0 ? 0 : gen[p] + 1; }
    return gen;
}
function bucketDeltas(log, ncond) {
    const L = log.parent.length, counts = new Int32Array(ncond + 1);
    for (let d = 0; d < log.deltaCond.length; d++) counts[log.deltaCond[d] + 1]++;
    for (let c = 0; c < ncond; c++) counts[c + 1] += counts[c];
    const ids = new Int32Array(log.deltaCond.length), vals = new Int8Array(log.deltaCond.length), fill = counts.slice(0, ncond);
    for (let id = 0; id < L; id++) for (let d = log.deltaStart[id]; d < log.deltaStart[id + 1]; d++) {
        const c = log.deltaCond[d], k = fill[c]++; ids[k] = id; vals[k] = log.deltaVal[d];
    }
    return {start: counts, ids, vals};
}
// opts: {ncond, n, windowTicks (bucket size for time series), exportTick, aliveAt (tick for
// "alive" questions; default export)}. Returns per-condition inheritance, origin and persistence
// statistics plus per-window series.
function evolutionFromLog(log, opts) {
    const ncond = opts.ncond, n = opts.n, L = log.parent.length;
    const W = opts.windowTicks || 1000, T = opts.aliveAt !== undefined ? opts.aliveAt : opts.exportTick;
    const nWin = Math.floor((opts.exportTick || 0) / W) + 1;
    const gen = opts.gen || generations(log), bucket = bucketDeltas(log, ncond);
    const alive = id => log.birth[id] < T && (log.death[id] < 0 || log.death[id] >= T);
    const val = new Int8Array(L), origin = new Int32Array(L);
    const oCarriers = new Int32Array(L), oLast = new Int32Array(L), oDepth = new Int32Array(L), oAlive = new Int32Array(L);
    const rows = [], seriesKeys = ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained'];
    const series = {}; for (const k of seriesKeys) series[k] = new Float64Array(nWin * ncond);
    const aliveIds = []; for (let id = 0; id < L; id++) if (alive(id)) aliveIds.push(id);
    // Minimum living carriers for an allele copy to count in convergence (default 1% of the living population).
    const minConv = opts.minConvergentCarriers ?? Math.max(1, Math.round(0.01 * aliveIds.length));
    // Historical reconstruction at opts.sampleTicks (sorted): organism id is alive at sample tick T
    // iff birth < T and (death < 0 or death >= T). s0/s1 = first sample index where it is / stops being alive.
    const ST = opts.sampleTicks || [], nS = ST.length;
    const firstAbove = x => { let lo = 0, hi = nS; while (lo < hi) { const m = (lo + hi) >> 1; if (ST[m] > x) hi = m; else lo = m + 1; } return lo; };
    const s0 = nS ? new Int32Array(L) : null, s1 = nS ? new Int32Array(L) : null;
    const carriersAt = nS ? new Int32Array(nS * ncond) : null, carrierOutAt = nS ? new Int32Array(nS * ncond * n) : null, liveAt = nS ? new Int32Array(nS) : null;
    if (nS) {
        const dl = new Int32Array(nS + 1);
        for (let id = 0; id < L; id++) { s0[id] = firstAbove(log.birth[id]); s1[id] = log.death[id] < 0 ? nS : firstAbove(log.death[id]); if (s1[id] > s0[id]) { dl[s0[id]]++; dl[s1[id]]--; } }
        for (let k = 0, acc = 0; k < nS; k++) { acc += dl[k]; liveAt[k] = acc; }
    }
    const dOut = nS ? new Int32Array((nS + 1) * n) : null;
    let totalEdges = 0;
    for (let id = 0; id < L; id++) if (log.parent[id] >= 0) totalEdges++;
    for (let c = 0; c < ncond; c++) {
        let ptr = bucket.start[c]; const end = bucket.start[c + 1];
        let trans = 0, unch = 0, outCh = 0, lost = 0, gained = 0;
        const origins = [];
        for (let id = 0; id < L; id++) {
            const p = log.parent[id];
            let v, changed = false;
            if (ptr < end && bucket.ids[ptr] === id) { v = bucket.vals[ptr++]; changed = true; } else v = p < 0 ? -1 : val[p];
            val[id] = v;
            if (v === -1) origin[id] = -1;
            else if (changed) { origin[id] = id; origins.push(id); oCarriers[id] = 0; oLast[id] = 0; oDepth[id] = 0; oAlive[id] = 0; }
            else origin[id] = origin[p];
            if (v !== -1) {
                if (nS && s1[id] > s0[id]) { dOut[s0[id] * n + v]++; dOut[s1[id] * n + v]--; }
                const o = origin[id]; oCarriers[o]++;
                const last = log.death[id] < 0 ? 2147483647 : log.death[id];
                if (last > oLast[o]) oLast[o] = last;
                const dep = gen[id] - gen[o]; if (dep > oDepth[o]) oDepth[o] = dep;
                if (alive(id)) oAlive[o]++;
            }
            if (p >= 0) {
                const pv = val[p], w = Math.min(nWin - 1, Math.floor(log.birth[id] / W)) * ncond + c;
                if (pv !== -1) {
                    trans++; series.transmissions[w]++;
                    if (v === pv) { unch++; series.unchanged[w]++; }
                    else if (v === -1) { lost++; series.lost[w]++; }
                    else { outCh++; series.outputChanged[w]++; }
                } else if (v !== -1) { gained++; series.gained[w]++; }
            }
        }
        if (nS) {
            const acc = new Int32Array(n);
            for (let k = 0; k < nS; k++) { let tot = 0; for (let o = 0; o < n; o++) { acc[o] += dOut[k * n + o]; carrierOutAt[(k * ncond + c) * n + o] = acc[o]; tot += acc[o]; } carriersAt[k * ncond + c] = tot; }
            dOut.fill(0);
        }
        // Origins: founder origins (parent -1) vs mutation origins; persistence; convergence.
        let founderOrigins = 0, mutOrigins = 0, extinct = 0, aliveOrigins = 0, persistSum = 0, persistN = 0, maxSpread = 0;
        const persist = [], aliveByOut = Array.from({length: n}, () => ({origins: 0, mutOrigins: 0, founders: new Set(), mutFounders: new Set(), carriers: 0,
            byFounder: new Map(), mutCarriersBig: 0}));
        for (const o of origins) {
            if (log.parent[o] < 0) founderOrigins++; else mutOrigins++;
            if (oCarriers[o] > maxSpread) maxSpread = oCarriers[o];
            if (oAlive[o] > 0) aliveOrigins++;
            else if (oLast[o] !== 2147483647) {
                extinct++;
                const life = oLast[o] - log.birth[o]; persist.push(life); persistSum += life; persistN++;
            }
        }
        // Output of each origin = the delta value at that origin. val[o] is still the allele o set.
        for (const o of origins) if (oAlive[o] > 0) {
            const a = aliveByOut[val[o]]; a.origins++; a.founders.add(log.founder[o]); a.carriers += oAlive[o];
            if (log.parent[o] >= 0) { a.mutOrigins++; a.mutFounders.add(log.founder[o]); }
            const f = log.founder[o]; let e = a.byFounder.get(f); if (!e) a.byFounder.set(f, e = {mut: 0, inherited: 0});
            if (log.parent[o] >= 0) e.mut += oAlive[o]; else e.inherited += oAlive[o];
            if (log.parent[o] >= 0 && oAlive[o] >= minConv) a.mutCarriersBig++;
        }
        // Convergence across lineages (see below): founder lineages where the allele has ≥ minConv living
        // carriers, and how many of those got it mainly by mutation.
        for (const a of aliveByOut) {
            let lin = 0, mutLin = 0;
            for (const e of a.byFounder.values()) if (e.mut + e.inherited >= minConv) { lin++; if (e.mut >= e.inherited) mutLin++; }
            a.lineages = lin; a.mutLineages = mutLin;
        }
        // Allele age among living carriers.
        let ageG = 0, ageT = 0, ageN = 0;
        for (const id of aliveIds) if (val[id] !== -1) { const o = origin[id]; ageG += gen[id] - gen[o]; ageT += T - log.birth[o]; ageN++; }
        rows.push({
            c, transmissions: trans, unchanged: unch, outputChanged: outCh, lost, gained,
            unchangedRate: div(unch, trans), lossRate: div(lost, trans), gainRate: div(gained, totalEdges - trans),
            carriersAlive: ageN, origins: origins.length, founderOrigins, mutationOrigins: mutOrigins,
            originsExtinct: extinct, originsAlive: aliveOrigins, maxSpread,
            persistenceMedian: persist.length ? median(persist) : null, persistenceMean: div(persistSum, persistN),
            alleleAgeGenerations: div(ageG, ageN), alleleAgeTicks: div(ageT, ageN),
            aliveOriginsByOutput: aliveByOut.map(a => a.origins), aliveFoundersByOutput: aliveByOut.map(a => a.founders.size),
            aliveCarriersByOutput: aliveByOut.map(a => a.carriers),
            aliveMutationOriginsByOutput: aliveByOut.map(a => a.mutOrigins),
            lineagesByOutput: aliveByOut.map(a => a.lineages), mutationLineagesByOutput: aliveByOut.map(a => a.mutLineages),
            // Repeated acquisition: ≥2 separate mutations created the same allele and each still has ≥ minConv
            // living carriers (single re-acquired copies are everywhere under mutation pressure and are not counted).
            convergent: aliveByOut.some(a => a.mutCarriersBig >= 2),
            // Convergence across lineages: the allele has ≥ minConv living carriers in ≥2 founder lineages and in
            // at least one of them those carriers got it mainly by mutation. Lineages that both inherited it from
            // their random founder genomes share an initial draw, which is not convergent evolution.
            convergentAcrossFounders: aliveByOut.some(a => a.lineages >= 2 && a.mutLineages >= 1),
        });
    }
    return {rows, series, nWin, windowTicks: W, aliveAt: T, minConvergentCarriers: minConv, organisms: L, edges: totalEdges, alive: aliveIds.length,
        reconstruction: nS ? {ticks: ST.slice(), live: Array.from(liveAt), carriers: carriersAt, carrierOut: carrierOutAt} : null,
        maxGeneration: gen.reduce((a, b) => Math.max(a, b), 0)};
}
// Organisms alive at the start of tick T (born before T, not dead before T) — the same
// convention as the genome cluster explorer and run.js snapshots taken at sample tick T.
function aliveAt(log, T) { const out = []; for (let id = 0; id < log.birth.length; id++) if (log.birth[id] < T && (log.death[id] < 0 || log.death[id] >= T)) out.push(id); return out; }
function genomeOf(log, id, ncond, into) {
    const g = into || new Int8Array(ncond); g.fill(-1);
    const chain = []; for (let a = id; a >= 0; a = log.parent[a]) chain.push(a);
    for (let k = chain.length - 1; k >= 0; k--) { const a = chain[k]; for (let d = log.deltaStart[a]; d < log.deltaStart[a + 1]; d++) g[log.deltaCond[d]] = log.deltaVal[d]; }
    return g;
}
// Classifies one parent→child genome comparison.
function compareParentChild(parent, child) {
    const r = {inherited: [], gained: [], lost: [], outputChanged: []};
    for (let c = 0; c < parent.length; c++) {
        const p = parent[c], q = child[c];
        if (p !== -1 && q === p) r.inherited.push(c);
        else if (p !== -1 && q === -1) r.lost.push(c);
        else if (p === -1 && q !== -1) r.gained.push(c);
        else if (p !== -1 && q !== p) r.outputChanged.push(c);
    }
    return r;
}
// Population patterns from per-window evolution series + sample series.
function evolutionPatterns(evo, samples, opts = {}) {
    const ncond = evo.rows.length, W = evo.nWin, per = [];
    for (let w = 0; w < W; w++) {
        let tr = 0, un = 0, lo = 0, ga = 0, oc = 0;
        for (let c = 0; c < ncond; c++) { const k = w * ncond + c; tr += evo.series.transmissions[k]; un += evo.series.unchanged[k]; lo += evo.series.lost[k]; ga += evo.series.gained[k]; oc += evo.series.outputChanged[k]; }
        per.push({window: w, tickStart: w * evo.windowTicks, conservation: div(un, tr), gainsPerTransmission: div(ga, tr), lossesPerTransmission: div(lo, tr), outputChangesPerTransmission: div(oc, tr)});
    }
    const sizes = samples ? samples.map(s => s.meanGenome) : [];
    const minSpread = opts.minSpread || 20;
    const repeatedAcq = evo.rows.filter(r => r.mutationOrigins >= 3 && r.maxSpread >= minSpread).sort((a, b) => b.mutationOrigins - a.mutationOrigins).slice(0, 30).map(r => ({c: r.c, mutationOrigins: r.mutationOrigins, maxSpread: r.maxSpread}));
    const repeatedLoss = evo.rows.filter(r => r.lost > 0).sort((a, b) => b.lost - a.lost).slice(0, 30).map(r => ({c: r.c, lost: r.lost, lossRate: r.lossRate}));
    const convergent = evo.rows.filter(r => r.convergentAcrossFounders).map(r => ({c: r.c, aliveOriginsByOutput: r.aliveOriginsByOutput, aliveMutationOriginsByOutput: r.aliveMutationOriginsByOutput, aliveFoundersByOutput: r.aliveFoundersByOutput, aliveCarriersByOutput: r.aliveCarriersByOutput}));
    return {
        perWindow: per,
        conservationTrend: trend(per.map(p => p.conservation)),
        genomeSizeTrend: samples ? trend(sizes, samples.map(s => s.tick)) : null,
        netGainTrend: trend(per.map(p => (p.gainsPerTransmission ?? NaN) - (p.lossesPerTransmission ?? NaN))),
        repeatedAcquisition: repeatedAcq, repeatedLoss, convergentAlleles: convergent,
    };
}
// Within- vs between-founder genetic distance among living organisms (divergence of
// descendants of one founder vs convergence of unrelated lineages). genomes: Int8Array[],
// founders: number[]; samples at most maxPairs pairs with a seeded RNG.
function founderDivergence(genomes, founders, {maxPairs = 20000, seed = 1} = {}) {
    const r = mulberry32(seed), m = genomes.length, within = [], between = [];
    if (m < 2) return {within: null, between: null, nWithin: 0, nBetween: 0};
    const total = m * (m - 1) / 2, all = total <= maxPairs;
    const visit = (i, j) => { const d = pairDistance(genomes[i], genomes[j]).fine; (founders[i] === founders[j] ? within : between).push(d); };
    if (all) { for (let i = 0; i < m; i++) for (let j = i + 1; j < m; j++) visit(i, j); }
    else for (let k = 0; k < maxPairs; k++) { const i = Math.floor(r() * m); let j = Math.floor(r() * (m - 1)); if (j >= i) j++; visit(i, j); }
    return {within: within.length ? mean(within) : null, between: between.length ? mean(between) : null, nWithin: within.length, nBetween: between.length, exhaustive: all};
}
Object.assign(FGEA, {generations, evolutionFromLog, aliveAt, genomeOf, compareParentChild, evolutionPatterns, founderDivergence});

// ═════════════════════════════════════════════════════════════ 4. functional similarity (C)
function pairDistance(a, b) {
    let presence = 0, output = 0, shared = 0;
    for (let c = 0; c < a.length; c++) {
        const x = a[c], y = b[c];
        if ((x === -1) !== (y === -1)) presence++;
        else if (x !== -1) { shared++; if (x !== y) output++; }
    }
    return {presence, output, fine: presence + output, shared};
}
// org: {genome: Int8Array, enc: Map(c → count)}. Behaviour is compared only on conditions both
// organisms met ≥ minExposure times; with fewer than minShared such conditions the pair is unobserved.
function behaviourDistance(a, b, {minExposure = 1, minShared = 3} = {}) {
    let shared = 0, diff = 0, union = 0, inter = 0, dot = 0, na = 0, nb = 0;
    for (const [c, ea] of a.enc) { na += ea * ea; const eb = b.enc.get(c) || 0; if (eb) { inter++; dot += ea * eb; } if (ea >= minExposure && eb >= minExposure) { shared++; if (a.genome[c] !== b.genome[c]) diff++; } }
    for (const [, eb] of b.enc) nb += eb * eb;
    union = a.enc.size + b.enc.size - inter;
    return {sharedObserved: shared, behaviourDiffs: diff, behaviourDistance: shared >= minShared ? diff / shared : null,
        nicheOverlap: union ? inter / union : null, usageSimilarity: na && nb ? dot / Math.sqrt(na * nb) : null};
}
function functionalSignature(org, minExposure = 1) {
    const parts = [];
    for (const [c, e] of org.enc) if (e >= minExposure) parts.push(c + ':' + org.genome[c]);
    return parts.sort((x, y) => parseInt(x) - parseInt(y)).join(' ');
}
// Lineage relation of two organisms in one family tree.
function lineageRelation(log, a, b, gen) {
    if (log.founder[a] !== log.founder[b]) return {sameFounder: false, mrca: null, generations: null, mrcaAgeTicks: null};
    const anc = new Map(); let x = a, d = 0;
    while (x >= 0) { anc.set(x, d++); x = log.parent[x]; }
    let y = b, e = 0;
    while (y >= 0 && !anc.has(y)) { y = log.parent[y]; e++; }
    if (y < 0) return {sameFounder: true, mrca: null, generations: null, mrcaAgeTicks: null};
    return {sameFounder: true, mrca: y, generations: anc.get(y) + e, mrcaAgeTicks: Math.max(log.birth[a], log.birth[b]) - log.birth[y]};
}
// Builds organisms from one profile snapshot (profiles.jsonl row) and the genome snapshot of the same tick.
function organismsFromProfile(profileRow, snapshot) {
    const idx = Object.fromEntries(profileRow.columns.map((k, i) => [k, i]));
    const genomes = snapshot.genomes.map(([g]) => decodeGenome(g));
    return profileRow.rows.map(r => {
        const enc = new Map(), pairs = r[idx.encounters];
        for (let k = 0; k < pairs.length; k += 2) enc.set(pairs[k], pairs[k + 1]);
        return {id: r[idx.organismId], founder: r[idx.founderId], birth: r[idx.birthTick], genomeIndex: r[idx.genomeIndex],
            genome: genomes[r[idx.genomeIndex]], offspring: r[idx.offspring], censored: !!r[idx.censored], enc};
    });
}
// Pairwise comparison of a sample of organisms. Returns pair rows, correlations and
// "interesting" quadrants. opts: {sample, seed, minExposure, minShared, log, gen, minAge, tick}.
function functionalComparison(orgs, opts = {}) {
    const r = mulberry32(opts.seed || 1), minAge = opts.minAge || 0;
    let pool = orgs.filter(o => !o.censored && (opts.tick === undefined || opts.tick - o.birth >= minAge));
    const sampleN = Math.min(opts.sample || 150, pool.length);
    pool = pool.slice();
    for (let i = pool.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [pool[i], pool[j]] = [pool[j], pool[i]]; }
    const S = pool.slice(0, sampleN), pairs = [];
    for (let i = 0; i < S.length; i++) for (let j = i + 1; j < S.length; j++) {
        const a = S[i], b = S[j], g = pairDistance(a.genome, b.genome), f = behaviourDistance(a, b, opts);
        const lin = opts.log ? lineageRelation(opts.log, a.id, b.id, opts.gen) : null;
        pairs.push({a: a.id, b: b.id, founderA: a.founder, founderB: b.founder, sameGenome: g.fine === 0,
            presence: g.presence, output: g.output, fine: g.fine, ...f,
            sameFounder: a.founder === b.founder, lineageGenerations: lin ? lin.generations : null, mrcaAgeTicks: lin ? lin.mrcaAgeTicks : null});
    }
    const obs = pairs.filter(p => p.behaviourDistance !== null);
    const gq = [quantile(obs.map(p => p.fine), 0.25), quantile(obs.map(p => p.fine), 0.75)];
    const fq = [quantile(obs.map(p => p.behaviourDistance), 0.25), quantile(obs.map(p => p.behaviourDistance), 0.75)];
    const pick = (f, sortKey, k = 15) => obs.filter(f).sort(sortKey).slice(0, k);
    const lineagePairs = pairs.filter(p => p.lineageGenerations !== null);
    return {
        sampled: S.map(o => o.id), pairs, observedPairs: obs.length, unobservedPairs: pairs.length - obs.length,
        quartiles: {genetic: gq, behaviour: fq},
        correlations: {
            geneticVsBehaviour: spearman(obs.map(p => p.fine), obs.map(p => p.behaviourDistance)),
            geneticVsLineage: spearman(lineagePairs.map(p => p.fine), lineagePairs.map(p => p.lineageGenerations)),
            behaviourVsLineage: spearman(lineagePairs.filter(p => p.behaviourDistance !== null).map(p => p.behaviourDistance), lineagePairs.filter(p => p.behaviourDistance !== null).map(p => p.lineageGenerations)),
        },
        cases: {
            geneticallySimilarBehaviourallyDifferent: pick(p => p.fine <= gq[0] && p.behaviourDistance >= fq[1] && p.behaviourDistance > 0, (x, y) => y.behaviourDistance - x.behaviourDistance || x.fine - y.fine),
            geneticallyDifferentBehaviourallySimilar: pick(p => p.fine >= gq[1] && p.behaviourDistance <= fq[0], (x, y) => x.behaviourDistance - y.behaviourDistance || y.fine - x.fine),
            unrelatedSimilarFunction: pick(p => !p.sameFounder && p.behaviourDistance <= fq[0], (x, y) => x.behaviourDistance - y.behaviourDistance || y.sharedObserved - x.sharedObserved),
            relatedButDiverged: pick(p => p.lineageGenerations !== null && p.fine >= gq[1], (x, y) => x.lineageGenerations - y.lineageGenerations || y.fine - x.fine),
        },
    };
}
// Many genomes → few behaviours? Groups organisms by functional signature.
function functionalRedundancy(orgs, {minExposure = 1, minAge = 0, tick} = {}) {
    const pool = orgs.filter(o => !o.censored && (tick === undefined || tick - o.birth >= minAge));
    const sig = new Map();
    for (const o of pool) {
        const s = functionalSignature(o, minExposure);
        let e = sig.get(s); if (!e) sig.set(s, e = {signature: s, organisms: 0, genomes: new Set(), founders: new Set()});
        e.organisms++; e.genomes.add(o.genomeIndex); e.founders.add(o.founder);
    }
    const groups = [...sig.values()].map(e => ({signature: e.signature, size: e.signature ? e.signature.split(' ').length : 0, organisms: e.organisms, genomes: e.genomes.size, founders: e.founders.size})).sort((a, b) => b.organisms - a.organisms);
    return {organisms: pool.length, distinctGenomes: new Set(pool.map(o => o.genomeIndex)).size, distinctSignatures: groups.length,
        effectiveGenomes: hill1([...countBy(pool, o => o.genomeIndex).values()]), effectiveSignatures: hill1(groups.map(g => g.organisms)),
        multiGenomeSignatures: groups.filter(g => g.genomes > 1).length, groups: groups.slice(0, 50)};
}
function countBy(arr, f) { const m = new Map(); for (const x of arr) { const k = f(x); m.set(k, (m.get(k) || 0) + 1); } return m; }
Object.assign(FGEA, {pairDistance, behaviourDistance, functionalSignature, lineageRelation, organismsFromProfile, functionalComparison, functionalRedundancy});

// ═════════════════════════════════════════════════════════════ 5. phases and transitions (D)
FGEA.METRIC_GROUPS = {
    population: ['pop', 'colorR', 'colorG', 'colorB', 'births', 'deaths', 'turnover', 'cluster'],
    genetic: ['meanGenome', 'effGenomes', 'distinctGenomes', 'entropy', 'pi', 'velocity', 'meanDistFromConsensus'],
    functional: ['functionalDiversity', 'realizedBehaviours', 'transitionsPerLive', 'energyPerLive', 'coverageMean'],
    lineage: ['foundersAlive', 'effFounders', 'topFounderShare'],
};
// Builds aligned metric series from samples.json (and activity records when present).
function buildSeries(samples, activity) {
    const byTick = new Map((activity || []).map(r => [r.tick, r]));
    const s = {tick: samples.map(x => x.tick)};
    const put = (k, f) => { s[k] = samples.map(f); };
    put('pop', x => x.pop);
    ['R', 'G', 'B', 'Y', 'C', 'M'].forEach((ch, k) => { if (samples[0] && samples[0].colors.length > k) put('color' + ch, x => x.colors[k]); });
    put('births', x => x.births); put('deaths', x => (x.ruleDeaths || 0) + (x.randomDeaths || 0));
    put('turnover', x => x.pop > 0 ? ((x.births || 0) + (x.ruleDeaths || 0) + (x.randomDeaths || 0)) / (x.pop * 6000) : null);
    put('cluster', x => x.cluster); put('meanGenome', x => x.meanGenome); put('effGenomes', x => x.effGenomes);
    put('distinctGenomes', x => x.distinctGenomes); put('entropy', x => x.entropy); put('pi', x => x.pi); put('velocity', x => x.velocity);
    put('meanDistFromConsensus', x => x.meanDistFromConsensus); put('foundersAlive', x => x.foundersAlive);
    put('effFounders', x => x.effFounders ?? null); put('topFounderShare', x => x.topFounderShare);
    if (activity && activity.length) {
        const A = t => byTick.get(t);
        put('functionalDiversity', x => A(x.tick) ? functionalDiversity(A(x.tick)) : null);
        put('realizedBehaviours', x => A(x.tick) ? realizedBehaviours(A(x.tick)) : null);
        put('transitionsPerLive', x => { const a = A(x.tick); return a ? div(a.scalars.transitions, a.scalars.liveTicks) : null; });
        put('energyPerLive', x => { const a = A(x.tick); return a ? div(a.scalars.energy, a.scalars.liveTicks) : null; });
        put('coverageMean', x => { const a = A(x.tick); if (!a) return null; return div(sum(a.fields.activation), sum(a.fields.exposure)); });
        put('reproSuccessRate', x => { const a = A(x.tick); return a ? div(a.scalars.reproSuccess, a.scalars.reproQueued) : null; });
    }
    return s;
}
// turnover above uses a fixed grid size guess; callers pass N via opts when known.
function fixTurnover(series, samples, N) { series.turnover = samples.map(x => x.pop > 0 ? ((x.births || 0) + (x.ruleDeaths || 0) + (x.randomDeaths || 0)) / (x.pop * N) : null); return series; }

// Robust noise scale: MAD of first differences / (0.6745·√2).
function noiseScale(y) {
    const d = []; for (let i = 1; i < y.length; i++) if (Number.isFinite(y[i]) && Number.isFinite(y[i - 1])) d.push(Math.abs(y[i] - y[i - 1]));
    const m = median(d); return Number.isFinite(m) && m > 0 ? m / (0.6745 * Math.SQRT2) : null;
}
// Standardises selected metrics; drops metrics that are constant or mostly missing.
function standardise(series, metrics) {
    const T = series.tick.length, used = [], cols = [];
    for (const k of metrics) {
        const y = series[k]; if (!y) continue;
        const finite = y.filter(Number.isFinite); if (finite.length < T * 0.8) continue;
        const sc = noiseScale(y); if (!sc) continue;
        const m = median(finite);
        cols.push(y.map(v => Number.isFinite(v) ? (v - m) / sc : 0)); used.push(k);
    }
    return {used, cols, T};
}
// Exact optimal partitioning with least-squares cost (multivariate mean shifts).
// Returns change indices (a change at index i means segment boundary before sample i).
function optimalPartition(cols, T, {penalty, minSeg = 3}) {
    const d = cols.length; if (!d || T < 2 * minSeg) return [];
    const cs = cols.map(y => { const a = new Float64Array(T + 1); for (let i = 0; i < T; i++) a[i + 1] = a[i] + y[i]; return a; });
    const cs2 = cols.map(y => { const a = new Float64Array(T + 1); for (let i = 0; i < T; i++) a[i + 1] = a[i] + y[i] * y[i]; return a; });
    const cost = (s, e) => { let c = 0; const len = e - s; for (let k = 0; k < d; k++) { const S = cs[k][e] - cs[k][s]; c += cs2[k][e] - cs2[k][s] - S * S / len; } return c; };
    const F = new Float64Array(T + 1).fill(Infinity), prev = new Int32Array(T + 1).fill(-1); F[0] = -penalty;
    for (let e = minSeg; e <= T; e++) for (let s = 0; s <= e - minSeg; s++) {
        if (s !== 0 && s < minSeg) continue; if (!Number.isFinite(F[s])) continue;
        const v = F[s] + cost(s, e) + penalty; if (v < F[e]) { F[e] = v; prev[e] = s; }
    }
    const cps = []; let e = T; while (e > 0 && prev[e] > 0) { cps.push(prev[e]); e = prev[e]; }
    return cps.reverse();
}
function detectChangePoints(series, {metrics, penaltyMult = 3, minSeg = 3} = {}) {
    const all = metrics || [].concat(...Object.values(FGEA.METRIC_GROUPS));
    const {used, cols, T} = standardise(series, all);
    const penalty = penaltyMult * Math.max(1, used.length) * Math.log(Math.max(T, 2));
    const idx = optimalPartition(cols, T, {penalty, minSeg});
    return {metrics: used, penalty, minSeg, changeIndices: idx, changeTicks: idx.map(i => series.tick[i])};
}
FGEA.DEFAULT_CP_GRID = {penaltyMults: [1.5, 3, 6, 12], minSegs: [3, 5], metricSets: ['all', 'population', 'genetic', 'functional', 'lineage'], tolerance: 2};
// Runs the detector over a grid of settings and clusters the change points that agree within
// ±tolerance samples. support = share of configurations finding a change in that cluster.
function robustTransitions(series, grid = FGEA.DEFAULT_CP_GRID) {
    const configs = [];
    for (const pm of grid.penaltyMults) for (const ms of grid.minSegs) for (const set of grid.metricSets) {
        const metrics = set === 'all' ? null : FGEA.METRIC_GROUPS[set];
        const r = detectChangePoints(series, {metrics, penaltyMult: pm, minSeg: ms});
        if (!r.metrics.length) continue;
        configs.push({penaltyMult: pm, minSeg: ms, metricSet: set, metrics: r.metrics, changeIndices: r.changeIndices});
    }
    const pts = []; configs.forEach((cfg, k) => cfg.changeIndices.forEach(i => pts.push([i, k])));
    pts.sort((a, b) => a[0] - b[0]);
    const clusters = [];
    for (const [i, k] of pts) {
        const last = clusters[clusters.length - 1];
        if (last && i - last.max <= grid.tolerance) { last.members.push(i); last.configs.add(k); last.max = i; }
        else clusters.push({members: [i], configs: new Set([k]), max: i});
    }
    const tol = grid.tolerance;
    const out = clusters.map(cl => {
        const at = Math.round(median(cl.members)), cfgs = [...cl.configs].map(k => configs[k]);
        const sets = {}; for (const c of cfgs) sets[c.metricSet] = (sets[c.metricSet] || 0) + 1;
        // Which individual metrics shift here: per-metric detector with the middle penalty.
        const shifts = [];
        for (const m of [].concat(...Object.values(FGEA.METRIC_GROUPS))) {
            if (!series[m]) continue;
            const r = detectChangePoints(series, {metrics: [m], penaltyMult: 3, minSeg: 3});
            if (r.changeIndices.some(i => Math.abs(i - at) <= tol)) {
                const y = series[m], pre = y.slice(Math.max(0, at - 5), at).filter(Number.isFinite), post = y.slice(at, at + 5).filter(Number.isFinite);
                shifts.push({metric: m, before: mean(pre), after: mean(post)});
            }
        }
        return {index: at, tick: series.tick[at], support: cfgs.length / configs.length, configurations: cfgs.length,
            spread: [series.tick[Math.min(...cl.members)], series.tick[Math.max(...cl.members)]], byMetricSet: sets, metricShifts: shifts};
    });
    return {configurations: configs.length, grid, transitions: out};
}
// Operational threshold phases (analyze.js definition, configurable).
function thresholdPhases(samples, {present = 0.08, full = 0.95, minPhase = 5, extinct = 0.01} = {}) {
    const label = s => {
        if (s.pop < extinct) return 'extinct';
        const cols = s.colors.map((f, i) => f > present ? SYM[i] : '').join('') || '?';
        return cols + (s.pop >= full ? ' full' : '');
    };
    let raw = [];
    samples.forEach((s, i) => { const l = label(s); if (raw.length && raw[raw.length - 1].label === l) raw[raw.length - 1].end = i; else raw.push({label: l, start: i, end: i}); });
    let changed = true;
    while (changed && raw.length > 1) {
        changed = false;
        for (let k = 0; k < raw.length; k++) {
            const p = raw[k]; if (p.end - p.start + 1 >= minPhase) continue;
            const into = k > 0 ? k - 1 : k + 1;
            raw[into].start = Math.min(raw[into].start, p.start); raw[into].end = Math.max(raw[into].end, p.end);
            raw.splice(k, 1); changed = true; break;
        }
        for (let k = raw.length - 1; k > 0; k--) if (raw[k].label === raw[k - 1].label) { raw[k - 1].end = raw[k].end; raw.splice(k, 1); }
    }
    return raw.map(p => ({label: p.label, start: p.start, end: p.end, startTick: samples[p.start].tick, endTick: samples[p.end].tick}));
}
FGEA.DEFAULT_THRESHOLD_GRID = {present: [0.05, 0.08, 0.12], full: [0.9, 0.95, 0.98], minPhase: [3, 5]};
function thresholdSensitivity(samples, grid = FGEA.DEFAULT_THRESHOLD_GRID, tolerance = 2) {
    const runs = [];
    for (const present of grid.present) for (const full of grid.full) for (const minPhase of grid.minPhase) {
        const ph = thresholdPhases(samples, {present, full, minPhase});
        runs.push({present, full, minPhase, boundaries: ph.slice(1).map(p => p.start), sequence: ph.map(p => p.label).join(' → ')});
    }
    const pts = []; runs.forEach((r, k) => r.boundaries.forEach(i => pts.push([i, k]))); pts.sort((a, b) => a[0] - b[0]);
    const clusters = [];
    for (const [i, k] of pts) { const last = clusters[clusters.length - 1]; if (last && i - last.max <= tolerance) { last.m.push(i); last.k.add(k); last.max = i; } else clusters.push({m: [i], k: new Set([k]), max: i}); }
    return {settings: runs, boundaries: clusters.map(c => { const at = Math.round(median(c.m)); return {index: at, tick: samples[at].tick, support: c.k.size / runs.length}; }),
        sequences: [...countBy(runs, r => r.sequence).entries()].map(([sequence, k]) => ({sequence, settings: k})).sort((a, b) => b.settings - a.settings)};
}
// Windows around a transition tick. offsets in ticks, e.g. [-5000,-2500,0,2500,5000] and a
// half-width for the transition window itself.
function transitionWindows(T, {edges = [-5000, -2500, 2500, 5000], halfWidth = 1000} = {}) {
    const e = edges.slice().sort((a, b) => a - b), pre = e.filter(x => x < 0), post = e.filter(x => x > 0), w = [];
    for (let i = 0; i < pre.length; i++) w.push({name: `${pre[i]}…${i + 1 < pre.length ? pre[i + 1] : -halfWidth}`, from: T + pre[i], to: T + (i + 1 < pre.length ? pre[i + 1] : -halfWidth), role: 'before'});
    w.push({name: `±${halfWidth}`, from: T - halfWidth, to: T + halfWidth, role: 'during'});
    for (let i = 0; i < post.length; i++) w.push({name: `+${i ? post[i - 1] : halfWidth}…+${post[i]}`, from: T + (i ? post[i - 1] : halfWidth), to: T + post[i], role: 'after'});
    return w;
}
// Compares two aggregated windows rule by rule; returns sorted change lists.
function compareWindows(aggA, aggB, info, {top = 15, minCarriers = 0} = {}) {
    if (!aggA || !aggB) return null;
    const ta = ruleActivityTable(aggA, {info}), tb = ruleActivityTable(aggB, {info});
    const rows = ta.map((a, c) => {
        const b = tb[c];
        return {c, rule: info[c].label, prevalenceA: a.prevalence, prevalenceB: b.prevalence, dPrevalence: (b.prevalence ?? 0) - (a.prevalence ?? 0),
            activationShareA: a.activationShare, activationShareB: b.activationShare, dActivationShare: (b.activationShare ?? 0) - (a.activationShare ?? 0),
            activationA: a.activation, activationB: b.activation, reproAssocA: a.reproAssociation, reproAssocB: b.reproAssociation,
            unchangedRateA: a.unchangedRate, unchangedRateB: b.unchangedRate,
            stoppedActivating: a.activation > 0 && b.activation === 0, startedActivating: a.activation === 0 && b.activation > 0};
    }).filter(r => (r.prevalenceA || 0) >= minCarriers || (r.prevalenceB || 0) >= minCarriers);
    const by = (k, dir) => rows.slice().sort((x, y) => dir * (y[k] - x[k])).slice(0, top);
    const SA = aggA.scalars, SB = aggB.scalars;
    const scal = s => ({births: s.births, deathsCompleted: s.deaths, reproRate: div(s.reproducedDead, s.deaths), meanLifespan: div(s.lifespanDead, s.deaths),
        transitionsPerLive: div(s.transitions, s.liveTicks), reproSuccess: div(s.reproSuccess, s.reproQueued), liveMean: div(s.liveTicks, s.ticks)});
    return {rows, increasedPrevalence: by('dPrevalence', 1), decreasedPrevalence: by('dPrevalence', -1),
        moreActive: by('dActivationShare', 1), lessActive: by('dActivationShare', -1),
        stopped: rows.filter(r => r.stoppedActivating), started: rows.filter(r => r.startedActivating),
        functionalDiversity: {A: hill1(aggA.output), B: hill1(aggB.output)}, scalars: {A: scal(SA), B: scal(SB)}};
}
// When does each metric first leave its baseline? baseline = samples with tick in [b0, b1).
function leadLag(series, T, {baseline = [-5000, -1000], zCrit = 3, consecutive = 2, metrics, halfWidth = 1000} = {}) {
    const out = [], ticks = series.tick;
    for (const m of metrics || [].concat(...Object.values(FGEA.METRIC_GROUPS))) {
        const y = series[m]; if (!y) continue;
        const base = []; for (let i = 0; i < ticks.length; i++) if (ticks[i] >= T + baseline[0] && ticks[i] < T + baseline[1] && Number.isFinite(y[i])) base.push(y[i]);
        if (base.length < 3) { out.push({metric: m, firstDeparture: null, reason: 'baseline too short'}); continue; }
        const mu = median(base), sc = noiseScale(y) || sd(base) || null;
        if (!sc) { out.push({metric: m, firstDeparture: null, reason: 'no variation'}); continue; }
        let run = 0, first = null;
        for (let i = 0; i < ticks.length; i++) {
            if (ticks[i] < T + baseline[1]) continue;
            if (Number.isFinite(y[i]) && Math.abs(y[i] - mu) / sc > zCrit) { run++; if (run >= consecutive) { first = ticks[i - consecutive + 1]; break; } } else run = 0;
        }
        out.push({metric: m, firstDeparture: first, relative: first === null ? null : first - T, timing: first === null ? 'no departure' : first < T - halfWidth ? 'before' : first <= T + halfWidth ? 'during' : 'after'});
    }
    return out;
}
Object.assign(FGEA, {buildSeries, fixTurnover, noiseScale, detectChangePoints, optimalPartition, robustTransitions, thresholdPhases, thresholdSensitivity, transitionWindows, compareWindows, leadLag});

// ═════════════════════════════════════════════════════════════ 6. cross-run convergence
// Colour relabeling over the complete condition table: permutation p maps colour k → p[k]; a
// condition (own colour s, counts m_k) maps to (p[s], counts moved to p's labels); an output o maps
// to p[o]. History conditions (s, prev, counts) map prev too.
function colourSpace(conds, n, useHistory) {
    const off = useHistory ? 2 : 1, key = c => c.join(',');
    const index = new Map(conds.map((c, i) => [key(c), i]));
    const perms = permutations(n);
    const condMaps = perms.map(p => conds.map(cond => {
        const m = new Array(n).fill(0); for (let k = 0; k < n; k++) m[p[k]] = cond[off + k];
        const head = useHistory ? [p[cond[0]], p[cond[1]]] : [p[cond[0]]];
        const j = index.get(key([...head, ...m])); if (j === undefined) throw new Error('relabeling left the condition table'); return j;
    }));
    const permName = pi => perms[pi].map(k => SYM[k]).join('');
    // Genome (Int8Array, -1 none) under relabeling pi.
    const relabelGenome = (g, pi) => { const p = perms[pi], cm = condMaps[pi], o = new Int8Array(g.length).fill(-1); for (let c = 0; c < g.length; c++) o[cm[c]] = g[c] < 0 ? -1 : p[g[c]]; return o; };
    // Per-condition vector (one value per condition).
    const relabelVector = (v, pi) => { const cm = condMaps[pi], o = new Array(v.length); for (let c = 0; c < v.length; c++) o[cm[c]] = v[c]; return o; };
    // Per-(condition, colour) flat vector of length ncond·n.
    const relabelCondOut = (v, pi) => { const p = perms[pi], cm = condMaps[pi], o = new Array(v.length).fill(0); for (let c = 0; c < conds.length; c++) for (let k = 0; k < n; k++) o[cm[c] * n + p[k]] = v[c * n + k]; return o; };
    const canonicalPerm = order => { const p = new Array(n), used = new Set(); order.forEach((k, r) => { p[k] = r; used.add(k); }); let nx = order.length; for (let k = 0; k < n; k++) if (!used.has(k)) p[k] = nx++; return perms.findIndex(q => q.every((v, i) => v === p[i])); };
    return {perms, condMaps, permName, relabelGenome, relabelVector, relabelCondOut, canonicalPerm, identity: perms.findIndex(p => p.every((v, i) => v === i))};
}
// Run profile used for cross-run comparison: rule output distribution per condition
// (presence) and execution distribution (function), both ncond × (n+1) / ncond × n.
function runProfile(agg) {
    // Presence: carriers by output at the end of the window ÷ living organisms then.
    const ncond = agg.ncond, n = agg.n, liveEnd = Math.max(1, agg.liveEnd || agg.scalars.liveTicks / Math.max(1, agg.scalars.ticks));
    const presence = new Float64Array(ncond * (n + 1)), activity = new Float64Array(ncond * n);
    for (let c = 0; c < ncond; c++) {
        let car = 0; for (let k = 0; k < n; k++) car += agg.carrierOut[c * n + k];
        presence[c * (n + 1)] = Math.max(0, 1 - car / liveEnd);
        for (let k = 0; k < n; k++) presence[c * (n + 1) + 1 + k] = Math.min(1, agg.carrierOut[c * n + k] / liveEnd);
    }
    const tot = sum(agg.output) || 1;
    for (let q = 0; q < activity.length; q++) activity[q] = agg.output[q] / tot;
    return {presence, activity, ncond, n};
}
function relabelPresence(P, cs, pi, n) {
    const p = cs.perms[pi], cm = cs.condMaps[pi], ncond = cm.length, nO = n + 1, Q = new Float64Array(P.length);
    for (let c = 0; c < ncond; c++) { const j = cm[c]; Q[j * nO] = P[c * nO]; for (let k = 0; k < n; k++) Q[j * nO + 1 + p[k]] = P[c * nO + 1 + k]; }
    return Q;
}
// Weighted per-condition TV similarity of presence profiles (weight = share carrying in either).
function presenceSimilarity(A, B, n) {
    const nO = n + 1, ncond = A.length / nO; let num = 0, den = 0;
    for (let c = 0; c < ncond; c++) {
        const w = Math.max(1 - A[c * nO], 1 - B[c * nO]); if (w <= 0) continue;
        let tv = 0; for (let o = 0; o < nO; o++) tv += Math.abs(A[c * nO + o] - B[c * nO + o]);
        num += w * tv / 2; den += w;
    }
    return den ? 1 - num / den : null;
}
// Similarity of execution distributions: 1 − TV over (condition, output).
function activitySimilarity(A, B) { let tv = 0; for (let q = 0; q < A.length; q++) tv += Math.abs(A[q] - B[q]); return 1 - tv / 2; }
// Compares runs. runs: [{name, profile, info, conditions, n, useHistory, phaseLabel?}].
function compareRuns(runs, {nullReps = 50, seed = 1, prevalenceThreshold = 0.5, prior} = {}) {
    const n = runs[0].n, cs = colourSpace(runs[0].conditions, n, runs[0].useHistory);
    for (const r of runs) if (r.profile.ncond !== runs[0].profile.ncond || r.n !== n) throw new Error('runs use different rule spaces');
    const rnd = mulberry32(seed), info = runs[0].info;
    // Null: shuffle condition labels within (self, nDead) classes.
    const classes = new Map(); info.forEach(ci => { const k = ci.self + ':' + ci.nDead; if (!classes.has(k)) classes.set(k, []); classes.get(k).push(ci.c); });
    const shuffledMap = () => { const m = new Int32Array(info.length); for (const ids of classes.values()) { const s = ids.slice(); for (let i = s.length - 1; i > 0; i--) { const j = Math.floor(rnd() * (i + 1)); [s[i], s[j]] = [s[j], s[i]]; } ids.forEach((c, i) => { m[c] = s[i]; }); } return m; };
    const applyMapP = (P, m) => { const nO = n + 1, Q = new Float64Array(P.length); for (let c = 0; c < m.length; c++) for (let o = 0; o < nO; o++) Q[m[c] * nO + o] = P[c * nO + o]; return Q; };
    const pairs = [];
    for (let i = 0; i < runs.length; i++) for (let j = i + 1; j < runs.length; j++) {
        const A = runs[i].profile, B = runs[j].profile;
        let best = {pi: cs.identity, presence: -1, activity: null};
        const raw = {presence: presenceSimilarity(A.presence, B.presence, n), activity: activitySimilarity(A.activity, B.activity)};
        const all = [];
        for (let pi = 0; pi < cs.perms.length; pi++) {
            const pr = presenceSimilarity(A.presence, relabelPresence(B.presence, cs, pi, n), n);
            const ac = activitySimilarity(A.activity, cs.relabelCondOut(Array.from(B.activity), pi));
            all.push({perm: cs.permName(pi), presence: pr, activity: ac});
            if (pr > best.presence) best = {pi, presence: pr, activity: ac};
        }
        const nulls = [];
        for (let k = 0; k < nullReps; k++) nulls.push(presenceSimilarity(A.presence, applyMapP(relabelPresence(B.presence, cs, best.pi, n), shuffledMap()), n));
        const mu = mean(nulls), s = sd(nulls);
        pairs.push({a: runs[i].name, b: runs[j].name, rawPresence: raw.presence, rawActivity: raw.activity,
            bestPerm: cs.permName(best.pi), relabeledPresence: best.presence, relabeledActivity: best.activity, allRelabelings: all,
            nullMean: mu, nullSD: s, z: s > 0 ? (best.presence - mu) / s : null, samePhaseLabel: runs[i].phaseLabel !== undefined && runs[i].phaseLabel === runs[j].phaseLabel});
    }
    // Canonical relabeling per run (dominant colours → R, G, …) then rule recurrence.
    const recurrence = info.map(ci => ({c: ci.c, rule: ci.label, runsCarrying: 0, runsActive: 0, outputs: [], prior: prior ? prior[ci.c] : null}));
    const canon = runs.map(r => {
        const order = r.colourOrder || [...Array(n).keys()];
        const pi = cs.canonicalPerm(order), P = relabelPresence(r.profile.presence, cs, pi, n), Aa = cs.relabelCondOut(Array.from(r.profile.activity), pi);
        for (let c = 0; c < info.length; c++) {
            const nO = n + 1, carry = 1 - P[c * nO];
            if (carry >= prevalenceThreshold) {
                recurrence[c].runsCarrying++;
                let bo = 0; for (let k = 1; k < n; k++) if (P[c * nO + 1 + k] > P[c * nO + 1 + bo]) bo = k;
                recurrence[c].outputs.push(SYM[bo]);
            }
            let act = 0; for (let k = 0; k < n; k++) act += Aa[c * n + k];
            if (act >= 0.005) recurrence[c].runsActive++;
        }
        return {name: r.name, perm: cs.permName(pi)};
    });
    for (const r of recurrence) { const m = countBy(r.outputs, x => x); r.consensusOutput = [...m.entries()].sort((a, b) => b[1] - a[1])[0]?.[0] ?? null; r.outputAgreement = r.outputs.length ? Math.max(...m.values()) / r.outputs.length : null; delete r.outputs; }
    const vals = k => pairs.map(p => p[k]).filter(Number.isFinite);
    return {pairs, canonical: canon, recurrence: recurrence.filter(r => r.runsCarrying > 0 || r.runsActive > 0).sort((a, b) => b.runsCarrying - a.runsCarrying || b.runsActive - a.runsActive),
        variation: {relabeledPresence: {mean: mean(vals('relabeledPresence')), sd: sd(vals('relabeledPresence'))}, relabeledActivity: {mean: mean(vals('relabeledActivity')), sd: sd(vals('relabeledActivity'))}, z: {mean: mean(vals('z')), sd: sd(vals('z'))}},
        runs: runs.length};
}
Object.assign(FGEA, {colourSpace, runProfile, relabelPresence, presenceSimilarity, activitySimilarity, compareRuns});

// ═════════════════════════════════════════════════════════════ 7. experiment summaries
// result: {arms: {control: [rep...], ablation: [...], addback: [...]}} where each rep has
// {seed, metrics: {name: value}}. Pairs arms by seed and summarises differences vs control.
function summarizeExperiment(result, {seed = 1} = {}) {
    const arms = Object.keys(result.arms), control = result.arms.control || [];
    const metricNames = [...new Set([].concat(...arms.map(a => [].concat(...result.arms[a].map(r => Object.keys(r.metrics))))))];
    const byArm = {};
    for (const a of arms) {
        byArm[a] = {};
        for (const m of metricNames) {
            const v = result.arms[a].map(r => r.metrics[m]).filter(x => x !== null && x !== undefined && Number.isFinite(+x)).map(Number);
            const ci = bootstrapCI(v, mean, {seed});
            byArm[a][m] = {n: v.length, mean: v.length ? mean(v) : null, sd: v.length > 1 ? sd(v) : null, lo: ci.lo, hi: ci.hi, values: v};
        }
    }
    const effects = {};
    for (const a of arms) {
        if (a === 'control') continue;
        effects[a] = {};
        for (const m of metricNames) {
            const d = [];
            for (const r of result.arms[a]) { const c = control.find(x => x.seed === r.seed); if (c && Number.isFinite(+r.metrics[m]) && Number.isFinite(+c.metrics[m]) && r.metrics[m] !== null && c.metrics[m] !== null) d.push(r.metrics[m] - c.metrics[m]); }
            const ci = bootstrapCI(d, mean, {seed});
            const pos = d.filter(x => x > 0).length, neg = d.filter(x => x < 0).length;
            effects[a][m] = {pairs: d.length, meanDiff: d.length ? mean(d) : null, lo: ci.lo, hi: ci.hi, positive: pos, negative: neg, zero: d.length - pos - neg,
                consistent: d.length >= 3 && (pos === d.length || neg === d.length), ciExcludesZero: ci.lo !== null && (ci.lo > 0 || ci.hi < 0)};
        }
    }
    return {arms, metrics: metricNames, byArm, effects};
}
Object.assign(FGEA, {summarizeExperiment});

// ═════════════════════════════════════════════════════════════ 8. genealogy files (.hxlg) in bounded memory
// Format "hex-ca-lineage-genomes-v1", as written by organismlog.js toArrayBuffer (the source of truth):
//   "HXLG" | u32 version (1) | u32 headerBytes | header JSON (UTF-8) | pad to 4 | sections
// header.sections = [{name, type, length, offset}] for parent, founder, birth, death (Int32, one per
// organism), deltaStart (Uint32, organisms+1), deltaCond (Uint16), deltaVal (Int8); offsets are from
// the padded start of the data. Organism ids are in birth order; a genome is its parent's plus deltas.
const HXLG_SECTIONS = {parent: 'Int32Array', founder: 'Int32Array', birth: 'Int32Array', death: 'Int32Array', deltaStart: 'Uint32Array', deltaCond: 'Uint16Array', deltaVal: 'Int8Array'};
const HXLG_BYTES = {Int32Array: 4, Uint32Array: 4, Uint16Array: 2, Int8Array: 1};
function isHxlg(u8) { return u8.length >= 4 && u8[0] === 72 && u8[1] === 88 && u8[2] === 76 && u8[3] === 71; }
// First 12 bytes → {version, headerLength}.
function hxlgPrefix(u8) {
    if (!isHxlg(u8)) throw new Error('not a lineage + genomes file (it does not start with the HXLG marker)');
    if (u8.length < 12) throw new Error('file is too short to be a lineage + genomes file');
    const dv = new DataView(u8.buffer, u8.byteOffset, 12), version = dv.getUint32(4, true), headerLength = dv.getUint32(8, true);
    if (version !== 1) throw new Error(`unsupported lineage + genomes file version ${version} (this page reads version 1)`);
    return {version, headerLength, dataStart: (12 + headerLength + 3) & ~3};
}
// Header bytes → header; checks every section against the format and the file size.
function hxlgHeader(headerBytes, fileSize, dataStart) {
    let H;
    try { H = JSON.parse(new TextDecoder().decode(headerBytes)); } catch (e) { throw new Error('the file header is damaged (its JSON does not parse: ' + e.message + ')'); }
    if (H.format !== 'hex-ca-lineage-genomes-v1') throw new Error(`unknown genealogy format ${JSON.stringify(H.format)}`);
    if (!(H.organisms >= 0) || !(H.ncond > 0) || !Array.isArray(H.sections)) throw new Error('the file header lacks organisms, ncond or sections');
    const sec = {};
    for (const s of H.sections) sec[s.name] = s;
    for (const [name, type] of Object.entries(HXLG_SECTIONS)) {
        const s = sec[name];
        if (!s) throw new Error(`section ${name} is missing`);
        if (s.type !== type) throw new Error(`section ${name} has type ${s.type}, expected ${type}`);
        const want = name === 'deltaStart' ? H.organisms + 1 : name === 'deltaCond' || name === 'deltaVal' ? H.deltas : H.organisms;
        if (want !== undefined && s.length !== want) throw new Error(`section ${name} has ${s.length} entries, expected ${want}`);
        if (fileSize !== undefined && dataStart + s.offset + s.length * HXLG_BYTES[type] > fileSize) throw new Error(`the file is truncated: section ${name} ends past the end of the file (incomplete download?)`);
    }
    if (!H.n && !(H.params && H.params.n)) throw new Error('the file header does not give the number of colours (n)');
    return {header: H, sections: sec};
}

// Streams organisms in id order and keeps a genome only while its organism is alive (a parent is
// alive when its child is born), plus the organisms alive at export: memory is bounded by the
// population, not by the length of the history. Computes the same inheritance counts, carriers
// and sample-tick reconstruction as evolutionFromLog / analysis/prepare.js, and generations.
// Chunk c: {start, count, parent, founder, birth, death, deltaStart (count+1 absolute entries),
// deltaBase (= deltaStart[0]), deltaCond, deltaVal}.
class GenealogyStream {
    constructor({ncond, n, organisms, exportTick, windowTicks, sampleTicks = []}) {
        Object.assign(this, {ncond, n, organisms, T: exportTick, W: windowTicks, ST: sampleTicks});
        this.nWin = Math.floor(exportTick / windowTicks) + 1; this.nS = sampleTicks.length;
        this.series = {}; for (const k of ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained']) this.series[k] = new Float64Array(this.nWin * ncond);
        this.carriersAlive = new Float64Array(ncond); this.aliveByOut = new Float64Array(ncond * n);
        this.live = new Int32Array(this.nS + 1); this.dOut = new Int32Array((this.nS + 1) * ncond * n);
        this.cap = 0; this.genomes = new Int8Array(0); this.gen = new Int32Array(0); this.fdr = new Int32Array(0); this.free = [];
        this.slotOf = new Map(); this.release = new Map(); this.relTick = -1;
        this.done = 0; this.edges = 0; this.founders = 0; this.maxGeneration = 0; this.aliveIds = []; this.lastBirth = -Infinity; this.peakSlots = 0;
    }
    _alloc() {
        if (this.free.length) return this.free.pop();
        if (this.slotOf.size >= this.cap) {
            const cap = Math.max(1024, this.cap * 2), g = new Int8Array(cap * this.ncond), ge = new Int32Array(cap), f = new Int32Array(cap);
            g.set(this.genomes); ge.set(this.gen); f.set(this.fdr);
            for (let s = cap - 1; s >= this.cap; s--) this.free.push(s);
            this.genomes = g; this.gen = ge; this.fdr = f; this.cap = cap;
        }
        return this.free.pop();
    }
    _firstAbove(x) { const ST = this.ST; let lo = 0, hi = this.nS; while (lo < hi) { const m = (lo + hi) >> 1; if (ST[m] > x) hi = m; else lo = m + 1; } return lo; }
    add(c) {
        const {ncond, n, T, W, nWin, nS} = this, S = this.series;
        if (c.start !== this.done) throw new Error(`chunk starts at organism ${c.start}, expected ${this.done}`);
        for (let i = 0; i < c.count; i++) {
            const id = c.start + i, b = c.birth[i], dth = c.death[i], p = c.parent[i];
            if (b < this.lastBirth) throw new Error(`organism ${id} is born at tick ${b}, before organism ${id - 1} (tick ${this.lastBirth}): the file is not in birth order or is damaged`);
            this.lastBirth = b;
            // Free organisms that died before this birth: they can no longer be parents.
            for (; this.relTick < b; this.relTick++) {
                const list = this.release.get(this.relTick);
                if (list) { for (const x of list) { this.free.push(this.slotOf.get(x)); this.slotOf.delete(x); } this.release.delete(this.relTick); }
            }
            const s = this._alloc(), o = s * ncond, G = this.genomes;
            let ps = -1;
            if (p < 0) { G.fill(-1, o, o + ncond); this.gen[s] = 0; this.founders++; }
            else {
                ps = this.slotOf.get(p);
                if (ps === undefined) throw new Error(`organism ${id}'s parent ${p} is not alive at its birth (tick ${b}): the file is damaged`);
                G.copyWithin(o, ps * ncond, ps * ncond + ncond); this.gen[s] = this.gen[ps] + 1; this.edges++;
            }
            this.fdr[s] = c.founder[i];
            if (this.gen[s] > this.maxGeneration) this.maxGeneration = this.gen[s];
            for (let d = c.deltaStart[i] - c.deltaBase, e = c.deltaStart[i + 1] - c.deltaBase; d < e; d++) {
                const cc = c.deltaCond[d], v = c.deltaVal[d];
                if (cc >= ncond || v < -1 || v >= n) throw new Error(`organism ${id} has an invalid rule change (condition ${cc}, output ${v}): the file is damaged`);
                G[o + cc] = v;
            }
            if (ps >= 0) {
                const po = ps * ncond, w0 = Math.min(nWin - 1, Math.floor(b / W)) * ncond;
                for (let cc = 0; cc < ncond; cc++) {
                    const pv = G[po + cc], v = G[o + cc], w = w0 + cc;
                    if (pv !== -1) { S.transmissions[w]++; if (v === pv) S.unchanged[w]++; else if (v === -1) S.lost[w]++; else S.outputChanged[w]++; }
                    else if (v !== -1) S.gained[w]++;
                }
            }
            const alive = b < T && (dth < 0 || dth >= T);
            if (alive) { this.aliveIds.push(id); for (let cc = 0; cc < ncond; cc++) { const v = G[o + cc]; if (v !== -1) { this.carriersAlive[cc]++; this.aliveByOut[cc * n + v]++; } } }
            if (nS) {
                const s0 = this._firstAbove(b), s1 = dth < 0 ? nS : this._firstAbove(dth);
                if (s1 > s0) {
                    this.live[s0]++; this.live[s1]--;
                    const A = s0 * ncond * n, B = s1 * ncond * n;
                    for (let cc = 0; cc < ncond; cc++) { const v = G[o + cc]; if (v !== -1) { this.dOut[A + cc * n + v]++; this.dOut[B + cc * n + v]--; } }
                }
            }
            this.slotOf.set(id, s);
            if (dth >= 0 && !alive) { let l = this.release.get(dth); if (!l) this.release.set(dth, l = []); l.push(id); }
        }
        this.done += c.count;
        if (this.slotOf.size > this.peakSlots) this.peakSlots = this.slotOf.size;
    }
    genome(id) { const s = this.slotOf.get(id); if (s === undefined) throw new Error(`genome of organism ${id} is not held (not alive at export)`); return this.genomes.slice(s * this.ncond, (s + 1) * this.ncond); }
    founder(id) { return this.fdr[this.slotOf.get(id)]; }
    // Bytes held for genomes, generations and founders (the bounded part of the memory).
    heldBytes() { return this.cap * (this.ncond + 8); }
    finish() {
        if (this.done !== this.organisms) throw new Error(`read ${this.done} of ${this.organisms} organisms`);
        const {ncond, n, nWin, nS} = this, div = (a, b) => b > 0 ? a / b : null, rows = [];
        for (let c = 0; c < ncond; c++) {
            const t = {};
            for (const k of Object.keys(this.series)) { let s = 0; for (let w = 0; w < nWin; w++) s += this.series[k][w * ncond + c]; t[k] = s; }
            rows.push({c, ...t, unchangedRate: div(t.unchanged, t.transmissions), lossRate: div(t.lost, t.transmissions), gainRate: div(t.gained, this.edges - t.transmissions),
                carriersAlive: this.carriersAlive[c], aliveCarriersByOutput: Array.from(this.aliveByOut.subarray(c * n, c * n + n))});
        }
        const live = [], carriers = new Int32Array(nS * ncond), run = new Int32Array(ncond * n);
        for (let k = 0, l = 0; k < nS; k++) {
            l += this.live[k]; live.push(l);
            for (let j = 0; j < ncond * n; j++) run[j] += this.dOut[k * ncond * n + j];
            for (let c = 0; c < ncond; c++) { let s = 0; for (let o = 0; o < n; o++) s += run[c * n + o]; carriers[k * ncond + c] = s; }
        }
        return {rows, series: Object.fromEntries(Object.entries(this.series).map(([k, v]) => [k, Array.from(v)])), nWin, windowTicks: this.W,
            organisms: this.organisms, edges: this.edges, founders: this.founders, maxGeneration: this.maxGeneration, exportTick: this.T,
            aliveIds: this.aliveIds, reconstruction: nS ? {ticks: this.ST.slice(), live, carriers} : null, peakSlots: this.peakSlots};
    }
}

// Population series exported with a browser .hxlg, as samples (same as analysis/fgea.js).
function samplesFromHxlgSeries(H) {
    const ser = H.series; if (!ser) return null;
    return ser.population.map((p, i) => ({tick: (i + 1) * ser.reportingPeriod, pop: p, colors: ser.colors.map(c => c[i]), meanGenome: ser.meanGenomeSize[i],
        births: ser.births[i], ruleDeaths: ser.ruleDeaths[i], randomDeaths: null, velocity: ser.velocity[i]}));
}
const round6 = (v, d = 6) => v === null || v === undefined || !Number.isFinite(v) ? v : +v.toPrecision(d);
function defaultAnalysisConfig(params) {
    return {windowTicks: (params && params.reportingPeriod) || 1000, sample: 150, minExposure: 2, minShared: 3, minAge: 0, seed: 1,
        cpGrid: FGEA.DEFAULT_CP_GRID, thresholdGrid: FGEA.DEFAULT_THRESHOLD_GRID, edges: null, halfWidth: null,
        distanceMetrics: 'genetic: presence/output/fine Hamming; behaviour: share of jointly-observed conditions with different outputs'};
}
// bundle.evolution from inheritance counts computed without allele origins (prepared dataset or
// streamed .hxlg). src: {rows, series, nWin, windowTicks, organisms, edges, maxGeneration, exportTick,
// reconstruction, aliveIds, genome(id), founder(id)}.
function evolutionWithoutOrigins(src, samples, cfg) {
    const patterns = evolutionPatterns({rows: src.rows, series: src.series, nWin: src.nWin, windowTicks: src.windowTicks}, samples);
    patterns.repeatedAcquisition = null; patterns.convergentAlleles = null;   // need allele origins
    const r = mulberry32(cfg.seed), pick = src.aliveIds.slice();
    for (let i = pick.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [pick[i], pick[j]] = [pick[j], pick[i]]; }
    const sub = pick.slice(0, 400);
    patterns.founderDivergence = founderDivergence(sub.map(id => src.genome(id)), sub.map(id => src.founder(id)), {seed: cfg.seed});
    const rec = src.reconstruction;
    return {
        rows: src.rows.map(row => Object.fromEntries(Object.entries(row).map(([k, v]) => [k, typeof v === 'number' ? round6(v) : v]))),
        series: src.series, nWin: src.nWin, windowTicks: src.windowTicks,
        organisms: src.organisms, edges: src.edges, aliveAtExport: src.aliveIds.length, exportTick: src.exportTick, maxGeneration: src.maxGeneration,
        reconstruction: rec && rec.ticks.length ? {ticks: rec.ticks, live: rec.live, carriers: Array.from(rec.carriers)} : null,
        patterns,
    };
}
// bundle.phases from the population series (shared by analysis/fgea.js and the page).
function phasesFromSeries(series, samples, activity, info, params, cfg) {
    const robust = robustTransitions(series, cfg.cpGrid);
    const thr = samples[0].colors ? thresholdSensitivity(samples, cfg.thresholdGrid) : null;
    const defaultPhases = samples[0].colors ? thresholdPhases(samples) : null;
    const span = series.tick[series.tick.length - 1], rp = params.reportingPeriod;
    const scale = Math.max(1, Math.round(span / 20 / rp)) * rp;
    const edges = cfg.edges || [-2 * scale, -scale, scale, 2 * scale], halfWidth = cfg.halfWidth || Math.max(rp, Math.round(scale / 2 / rp) * rp);
    const transitions = robust.transitions.map(tr => {
        const out = {...tr, windows: transitionWindows(tr.tick, {edges, halfWidth})};
        out.leadLag = leadLag(series, tr.tick, {baseline: [edges[0], -halfWidth], halfWidth});
        if (activity) {
            const before = aggregateActivity(activity, {fromTick: tr.tick + edges[0], toTick: tr.tick - halfWidth});
            const after = aggregateActivity(activity, {fromTick: tr.tick + halfWidth, toTick: tr.tick + edges[edges.length - 1]});
            const cmp = compareWindows(before, after, info, {top: 12});
            if (cmp) { delete cmp.rows; out.beforeAfter = cmp; } else out.beforeAfter = null;
        }
        return out;
    });
    return {changePoints: {...robust, transitions}, thresholds: thr, defaultThresholdPhases: defaultPhases, windowEdges: edges, halfWidth};
}
const PREPARED_NOTE = 'inheritance counts, carriers and reconstruction are exact; allele origins, persistence, allele age and convergence are not computed on this path';
// A whole fgea-bundle-v1 for a lone .hxlg (what `fgea.js analyze file.hxlg --prepared` writes),
// from its header and a finished GenealogyStream.
function genealogyBundle(H, streamed, {name, sources = {}, software = {analysisVersion: FGEA.VERSION}, cfg} = {}) {
    const params = H.params, n = H.n || params.n, useHistory = !!params.historyRules, conds = H.conditions, ncond = conds.length;
    cfg = cfg || defaultAnalysisConfig(params);
    const info = conditionInfo(conds, n, useHistory), prior = initialPrior(info, params), samples = samplesFromHxlgSeries(H);
    const bundle = {
        format: 'fgea-bundle-v1', name,
        meta: {runId: name, seed: params.seed ?? null, params, ticks: H.exportedAtTick, stopReason: null, instrumented: false, sources,
            analysisConfig: cfg, software, reportingPeriod: params.reportingPeriod, gridCells: params.gridCols * params.gridRows, notes: []},
        n, ncond, useHistory, conditions: conds, ruleLabels: info.map(i => i.label), prior: Array.from(prior, v => round6(v)),
        availability: {populationSeries: !!samples, activation: false, outcomes: false, mutationMechanisms: false, profiles: false, genealogy: true, snapshots: false,
            presenceSeries: true, exposureSeries: false},
    };
    const notes = bundle.meta.notes;
    notes.push('Not instrumented: exposure-by-carrier, activation, outcomes and mutation mechanisms are unavailable. Rerun with run.js --instrument.');
    if (samples) notes.push('Population series taken from the .hxlg header (browser export); random deaths and genome-diversity series are not in it.');
    if (samples) {
        const series = fixTurnover(buildSeries(samples, null), samples, bundle.meta.gridCells);
        bundle.series = Object.fromEntries(Object.entries(series).map(([k, v]) => [k, Array.from(v, x => round6(x, 6))]));
    }
    bundle.evolution = evolutionWithoutOrigins(streamed, samples, cfg);
    notes.push('Genealogy streamed from the .hxlg: ' + PREPARED_NOTE + '.');
    if (bundle.series) bundle.phases = phasesFromSeries(bundle.series, samples, null, info, params, cfg);
    return bundle;
}
// Reads a .hxlg from a Blob/File (browser upload, or fs.openAsBlob in Node) a chunk at a time with
// blob.slice — only one chunk's ranges are in memory — and returns its fgea-bundle-v1.
// opts: {name, chunk (organisms, default 100000), onProgress(done, total, stream, ms) (may be async)}.
async function readHxlgBlob(blob, opts = {}) {
    const chunk = opts.chunk || 100000, now = () => (typeof performance !== 'undefined' ? performance.now() : Date.now()), t0 = now();
    const read = async (off, len) => new Uint8Array(await blob.slice(off, off + len).arrayBuffer());
    const pre = hxlgPrefix(await read(0, 12));
    if (12 + pre.headerLength > blob.size) throw new Error('the file is truncated inside its header');
    const {header: H, sections} = hxlgHeader(await read(12, pre.headerLength), blob.size, pre.dataStart);
    const params = H.params || {}, L = H.organisms;
    if (!H.conditions || !params.reportingPeriod) throw new Error('the header lacks the condition table or simulation parameters (export from an older version?)');
    const cfg = defaultAnalysisConfig(params), samples = samplesFromHxlgSeries(H);
    const sampleTicks = samples ? samples.map(s => s.tick).filter(t => t <= H.exportedAtTick) : [];
    const types = {Int32Array, Uint32Array, Uint16Array, Int8Array};
    const sec = async (name, start, count) => {
        const s = sections[name], Ty = types[s.type], b = Ty.BYTES_PER_ELEMENT, u8 = await read(pre.dataStart + s.offset + start * b, count * b);
        return new Ty(u8.buffer, u8.byteOffset, count);
    };
    const gs = new GenealogyStream({ncond: H.ncond, n: H.n || params.n, organisms: L, exportTick: H.exportedAtTick, windowTicks: cfg.windowTicks, sampleTicks});
    for (let start = 0; start < L; start += chunk) {
        const count = Math.min(chunk, L - start);
        const c = {start, count, parent: await sec('parent', start, count), founder: await sec('founder', start, count),
            birth: await sec('birth', start, count), death: await sec('death', start, count), deltaStart: await sec('deltaStart', start, count + 1)};
        c.deltaBase = c.deltaStart[0];
        const nd = c.deltaStart[count] - c.deltaBase;
        if (nd < 0 || c.deltaBase + nd > H.deltas) throw new Error(`organisms ${start}–${start + count - 1} point outside the rule changes: the file is damaged`);
        c.deltaCond = await sec('deltaCond', c.deltaBase, nd); c.deltaVal = await sec('deltaVal', c.deltaBase, nd);
        gs.add(c);
        if (opts.onProgress) await opts.onProgress(start + count, L, gs, now() - t0);
    }
    const streamed = gs.finish();
    streamed.genome = id => gs.genome(id); streamed.founder = id => gs.founder(id);
    const name = opts.name || 'lineage-genomes';
    const bundle = genealogyBundle(H, streamed, {name: name.replace(/\.hxlg$/i, ''), cfg,
        sources: {hxlg: {file: name, bytes: blob.size, lastModified: blob.lastModified ?? null, sha256: null}},
        software: {analysisVersion: FGEA.VERSION, computedInPage: true, reader: `streamed (blob.slice, ${chunk} organisms per chunk)`}});
    bundle.meta.readStats = {seconds: +((now() - t0) / 1000).toFixed(2), chunk, peakGenomesHeld: streamed.peakSlots, genomeBytesHeld: gs.heldBytes(), organisms: L, deltas: H.deltas};
    return bundle;
}
Object.assign(FGEA, {readHxlgBlob, HXLG_SECTIONS, isHxlg, hxlgPrefix, hxlgHeader, GenealogyStream, samplesFromHxlgSeries, defaultAnalysisConfig, evolutionWithoutOrigins, phasesFromSeries, genealogyBundle, PREPARED_NOTE});

if (typeof module !== 'undefined' && module.exports) module.exports = FGEA; else root.FGEA = FGEA;
})(typeof globalThis !== 'undefined' ? globalThis : this);
