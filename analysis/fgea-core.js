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
    M('emergence', 'Emergence events', 'inferred', 'Mutation origins of a rule (condition + output), classed at the child\'s birth: novel (no living organism carried that rule), independent (carried only by other founder lineages) or within lineage (already carried in the child\'s own founder lineage).',
        'Streaming family-tree pass over organisms in birth order, keeping carrier counts of every rule per lineage among organisms alive at that birth.', '.hxlg (complete genealogy)',
        'Lineage = founder. Organisms alive at a birth = earlier in birth order and not dead before that tick (an organism dying at the birth tick still counts, as in the alive-at-tick definition: death ≥ t).', 'Identity is by state (same condition and output), not by descent: an independent emergence is a separate mutation that made the same rule, not a copy. Presence only: says nothing about execution, survival or reproduction.'),
    M('originDepth', 'Origin depth', 'inferred', 'How many generations one origin was passed down unchanged: deepest carrier\'s generation − the origin organism\'s generation.',
        'Family-tree pass; every carrier\'s parent carries the same origin one generation earlier, so the origin reached every generation in between.', '.hxlg', '', 'Depth counts generations of descent, not ticks.'),
    M('ruleHistory', 'Rule history', 'inferred', 'Per rule (condition + output): first and last tick and generation at which any organism carried it, the number of distinct generations observed, whether it is carried at export, carriers ever, times its living carrier count fell to zero (lost) and times it came back after that (reappearances).',
        'Family-tree pass over all organisms (alive between birth and death).', '.hxlg', 'Generations are counted from each organism\'s founder (founders = generation 0).', 'A reappearance is a new origin of the same rule after every carrier had died: a re-emergence, never a survival through the gap.'),
    M('ruleAge', 'Rule age vs carrier age', 'inferred', 'Rule age = export tick − first tick any organism carried the rule (rules carried at export). Carrier age = mean over living carriers of export tick − carrier\'s birth.',
        'Rule histories from the family-tree pass.', '.hxlg', '', 'An old rule can be carried only by young organisms: rule age is not genome age.'),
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
    // ── functional activity (instrumentation v2; see FGEA.md "Functional rule activity")
    M('executions', 'Executions', 'observed', 'Times the rule was applied: a living organism met the condition and its genome had an entry for it, so its next colour became the rule\'s output.',
        'Counted in the compute pass of hexca.js at the moment the genome entry is applied (instrumentation.js encounter()).', 'activity.jsonl (run.js --instrument or analysis/replay.js)',
        'None.', 'Not derivable from genome presence, genome snapshots or the .hxlg: those record which rules organisms carried, not which they used.'),
    M('relFrequency', 'Relative execution frequency', 'derived', 'Share of all executions in the range that were executions of this rule.', 'executions / Σ executions.', 'activity.jsonl', 'None.', ''),
    M('distinctBounds', 'Distinct organisms executing', 'observed', 'How many different organisms executed the rule. Exact inside one recording window; over several windows the exact number lies between the bounds shown.',
        'Lower bound = max(largest single-window count, organisms whose first-ever execution of the rule fell in the range); upper bound = sum of the per-window counts (an organism executing in k windows is counted k times).',
        'activity.jsonl (v2 for the first-execution count)', 'Per-organism flags reset at birth and at each window boundary.', 'The exact count over arbitrary ranges would need per-organism event logs, which are deliberately not kept.'),
    M('opportunities', 'Opportunities (encounters)', 'observed', 'Encounters with the condition by any living organism. An encounter is the only way a rule can be selected: each organism meets exactly one condition per tick (a deterministic table lookup, no competing matches).',
        'Counted for every living cell every tick, before the genome is consulted.', 'activity.jsonl', 'None.', 'Activation per opportunity is 1 for carriers by construction; it is not an informative rate here.'),
    M('dormant', 'Carried but rarely executed', 'derived', 'Rules carried by at least the chosen share of the population on average, whose carriers executed them at most the chosen rate per carrier-tick (or never) in the range.',
        'prevalence ≥ threshold and executions / carrier-ticks ≤ threshold.', 'activity.jsonl', 'Thresholds are settings, shown on the page.', 'Rarely executed is not useless: a rule met rarely may still matter when it is met.'),
    M('genomeShareUsed', 'Share of the genome executed', 'observed', 'For organisms that died in the range: rules executed at least once during the life ÷ rules carried. Population value = Σ executed ÷ Σ carried; the histogram counts organisms by their own share (deciles).',
        'At death, from the per-organism fired flags (hexca.js firedSelf) and the genome (instrumentation.js died()).', 'activity.jsonl (v2)', 'Completed lifetimes only; organisms alive at the end are not included.', 'Short-lived organisms meet few conditions, so their share is low regardless of the rules.'),
    M('effectiveActiveRules', 'Effective number of active rules', 'derived', 'Functional diversity of the population: Hill number of order 1 (exp of Shannon entropy) of the distribution of executions over conditions.',
        'hill1(executions per condition).', 'activity.jsonl', 'None.', 'Counts how evenly use is spread, not which outputs are produced (see functional diversity for condition × output).'),
    M('meanExecGeneration', 'Mean generation of executors', 'observed', 'Average generation (founders = 0, child = parent + 1) of the organisms performing the executions.',
        'Σ generation over executions ÷ executions; generation tracked per cell by the instrumentation from births.', 'activity.jsonl (v2)', 'Unknown (n/a) when instrumentation was attached mid-run.', ''),
    M('executionsByGeneration', 'Executions by generation', 'observed', 'Executions grouped by the generation of the executing organism, in bins of genBin generations.',
        'Per-window sparse counts (bin, condition) summed over the range.', 'activity.jsonl (v2)', 'A generation bin spans many ticks and windows; bins near the edges of the range are partial.', ''),
    M('stratRepro', 'Reproduction difference, lifespan-matched', 'association', 'Difference in the share of completed lives that produced at least one offspring between organisms that executed the rule and organisms that carried it without executing it, compared within lifespan strata and pooled (Mantel–Haenszel).',
        'Strata by lifespan (instrumentation lifeEdges, default 10, 30, 100, 300, 1000, 3000 ticks); MH weights n1·n0/(n1+n0); normal-approximation interval.',
        'activity.jsonl (v2)', 'Lives treated as independent; the range is a set of recording windows (time is also held roughly fixed).',
        'Not causal. Executing a rule requires meeting its condition, which depends on where and with whom the organism lived. Matching on lifespan removes the largest bias, not every bias.'),
    M('stratOffspring', 'Offspring difference, lifespan-matched', 'association', 'Same comparison for the mean number of offspring per completed life.', 'Mantel–Haenszel-weighted difference of stratum means.', 'activity.jsonl (v2)', 'As above.', 'Not causal; no interval (offspring counts are not binomial).'),
    M('fidelitySplit', 'Fidelity: parent executed vs not', 'observed', 'Share of transmissions in which the child kept the parent\'s output, split by whether the parent executed the rule in its own life.',
        'At reproduction, from the parent\'s fired flag for that condition (instrumentation.js inherit()).', 'activity.jsonl (v2)', 'None.',
        'A difference is partly mechanical: atrophy can only remove rules the parent never executed (hexca.js), so lower fidelity for unexecuted rules is built into the engine, not evidence of selection.'),
    M('functionalSimilarity', 'Functional similarity', 'derived', 'Similarity of what two populations (ranges, stages) did: 1 − total-variation distance between their distributions of executions over (condition, output).',
        '1 − ½ Σ |pA − pB|.', 'activity.jsonl', 'Same rule space and colour labels.', 'Colour relabelling across runs is handled in the cross-run tab, not here.'),
    M('geneticSimilarity', 'Genetic similarity', 'derived', 'Similarity of what two populations carried: 1 − mean over conditions of the absolute difference in carrier frequency (prevalence).',
        '1 − (1/ncond) Σ |prevalenceA − prevalenceB|.', 'activity.jsonl', 'Prevalence = carrier-ticks / live-ticks in the range.', 'Ignores which output is carried.'),
    M('lineageActiveSets', 'Active rule sets of founder lineages', 'derived', 'For each founder lineage alive at a profile tick: rules executed by at least half of its living organisms (active set) and rules carried by at least half (present set); pairs compared by Jaccard index.',
        'From per-organism lifetime encounter profiles (living organisms; every encounter of a living organism was an execution) and their genomes.', 'profiles.jsonl + genome lists', 'Lineages with at least 20 living organisms.', 'Late in a run often only one founder lineage survives; then there is nothing to compare.'),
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

// ═════════════════════════════════════════════════════════════ 2b. functional activity
// What rules DO, measured by the instrumented engine and never inferred from genome presence.
// Definitions (hexca.js): an encounter is one living organism meeting one condition in one tick
// (exactly one per organism per tick, from a deterministic table lookup, so no two rules ever
// compete). If the organism carries a rule for it, the rule EXECUTES; otherwise the organism dies.
// So an organism's opportunities to execute a rule are its encounters with that condition, and
// for carriers activation per opportunity is 1 by construction. The informative rates are how
// often carriers meet the condition (usage = executions / carrier-ticks) and what share of all
// encounters met a carrier (coverage = executions / encounters).
// Records need the fields added in instrumentation v2 (FA_REQUIRES and record.ext). Older
// records give null for those parts.
FGEA.FA_REQUIRES = ['newActivators', 'execGenSum', 'transFired', 'unchangedFired'];
function faHasV2(records) { return !!(records && records.length && records[0].ext && FGEA.FA_REQUIRES.every(f => f in records[0].fields)); }
function faSelect(records, fromTick = -Infinity, toTick = Infinity) { return records.filter(r => r.tickStart >= fromTick && r.tickEnd <= toTick); }
function sumArrays(arrs) { if (!arrs.length) return null; const o = new Array(arrs[0].length).fill(0); for (const a of arrs) for (let i = 0; i < a.length; i++) o[i] += a[i]; return o; }
// Lifespan-stratified outcome counts summed over records (dense: nLife × ncond × 6).
function faStrat(sel, ncond) {
    if (!sel.length || !sel[0].ext) return null;
    const nLife = sel[0].ext.lifeEdges.length + 1, a = new Float64Array(nLife * ncond * 6);
    for (const r of sel) { const s = r.ext.strat; for (let q = 0; q < s.length; q += 2) a[s[q]] += s[q + 1]; }
    return {a, nLife, edges: sel[0].ext.lifeEdges};
}
// Executions by generation bin summed over records.
function faByGeneration(sel, ncond) {
    if (!sel.length || !sel[0].ext) return null;
    const byBin = new Map();
    for (const r of sel) for (const [b, pairs] of r.ext.gen) {
        let row = byBin.get(b); if (!row) byBin.set(b, row = new Float64Array(ncond));
        for (let q = 0; q < pairs.length; q += 2) row[pairs[q]] += pairs[q + 1];
    }
    const bins = [...byBin.keys()].sort((x, y) => x - y), total = new Map(bins.map(b => [b, sum(byBin.get(b))]));
    return {genBin: sel[0].ext.genBin, bins, byBin, total};
}
// Mantel–Haenszel risk difference across strata (weights w = n1·n0/(n1+n0)); the interval uses
// the variance of the weighted sum of per-stratum differences (normal approximation).
function mhRiskDiff(strata) {
    let num = 0, den = 0, v = 0, n1 = 0, n0 = 0, used = 0;
    for (const s of strata) {
        if (s.n1 <= 0 || s.n0 <= 0) continue;
        const w = s.n1 * s.n0 / (s.n1 + s.n0), p1 = s.k1 / s.n1, p0 = s.k0 / s.n0;
        num += w * (p1 - p0); den += w; v += w * w * (p1 * (1 - p1) / s.n1 + p0 * (1 - p0) / s.n0);
        n1 += s.n1; n0 += s.n0; used++;
    }
    if (!den) return {diff: null, lo: null, hi: null, strata: 0, n1, n0};
    const d = num / den, se = Math.sqrt(v) / den;
    return {diff: d, lo: d - 1.96 * se, hi: d + 1.96 * se, strata: used, n1, n0};
}
// The same weights for a difference of means (offspring per completed life); no interval.
function mhMeanDiff(strata) {
    let num = 0, den = 0;
    for (const s of strata) { if (s.n1 <= 0 || s.n0 <= 0) continue; const w = s.n1 * s.n0 / (s.n1 + s.n0); num += w * (s.m1 - s.m0); den += w; }
    return den ? num / den : null;
}

// Everything the functional-activity views need for one tick range.
function functionalActivity(records, {fromTick = -Infinity, toTick = Infinity, info, minPrevalence = 0.05, rareUsage = 0.001} = {}) {
    const sel = faSelect(records || [], fromTick, toTick);
    if (!sel.length) return null;
    const agg = aggregateActivity(sel), F = agg.fields, S = agg.scalars, ncond = agg.ncond, v2 = faHasV2(sel);
    const totalExec = sum(F.activation), live = S.liveTicks;
    const maxDistinct = new Float64Array(ncond);
    for (const r of sel) { const d = r.fields.distinctActivators; for (let c = 0; c < ncond; c++) if (d[c] > maxDistinct[c]) maxDistinct[c] = d[c]; }
    const strat = v2 ? faStrat(sel, ncond) : null, gen = v2 ? faByGeneration(sel, ncond) : null;
    const genKnown = v2 && S.execGenUnknown === 0;
    const rows = [];
    for (let c = 0; c < ncond; c++) {
        const prevalence = div(F.carrierTicks[c], live), exec = F.activation[c];
        const row = {c, rule: info ? info[c].label : String(c),
            // executions: counted when the genome entry is applied, never derived from presence
            executions: exec, relFrequency: div(exec, totalExec), executionsPerLive: div(exec, live),
            // distinct organisms: exact within a window; over several windows only bounds are exact
            distinctMaxWindow: maxDistinct[c], distinctSumWindows: F.distinctActivators[c],
            distinctFirstInRange: v2 ? F.newActivators[c] : null,
            distinctLower: v2 ? Math.max(maxDistinct[c], F.newActivators[c]) : maxDistinct[c], distinctUpper: F.distinctActivators[c],
            // opportunities and activation
            opportunities: F.exposure[c], fatalEncounters: F.fatal[c],
            coverage: div(exec, F.exposure[c]), prevalence, carrierTicks: F.carrierTicks[c], usageRate: div(exec, F.carrierTicks[c]),
            present: F.carrierTicks[c] > 0, active: exec > 0,
            meanExecGeneration: genKnown ? div(F.execGenSum[c], exec) : null,
            transitionShare: div(F.transition[c], exec), energyShare: div(F.energy[c], S.energy),
        };
        row.dormant = row.present && (prevalence ?? 0) >= minPrevalence && (exec === 0 || (row.usageRate ?? 0) <= rareUsage);
        // outcomes of completed lifetimes, crude and lifespan-stratified (associations only)
        const fD = F.firedDeaths[c], cnfD = F.carriedDeaths[c] - fD;
        row.executedDeaths = fD; row.notExecutedDeaths = cnfD;
        row.executedReproRate = div(F.firedReproduced[c], fD); row.notExecutedReproRate = div(F.carriedReproduced[c] - F.firedReproduced[c], cnfD);
        row.executedOffspringMean = div(F.firedOffspring[c], fD); row.notExecutedOffspringMean = div(F.carriedOffspring[c] - F.firedOffspring[c], cnfD);
        row.crudeRepro = propDiff(F.firedReproduced[c], fD, F.carriedReproduced[c] - F.firedReproduced[c], cnfD).diff;
        row.stratRepro = row.stratReproLo = row.stratReproHi = row.stratOffspring = null; row.stratStrata = 0;
        if (strat) {
            const st = [], a = strat.a;
            for (let b = 0; b < strat.nLife; b++) {
                const q = (b * ncond + c) * 6;
                st.push({n1: a[q], k1: a[q + 1], m1: a[q] ? a[q + 2] / a[q] : 0, n0: a[q + 3], k0: a[q + 4], m0: a[q + 3] ? a[q + 5] / a[q + 3] : 0});
            }
            const mh = mhRiskDiff(st);
            row.stratRepro = mh.diff; row.stratReproLo = mh.lo; row.stratReproHi = mh.hi; row.stratStrata = mh.strata;
            row.stratOffspring = mhMeanDiff(st);
        }
        // inheritance split by whether the parent executed the rule in its own life
        row.fidelityExecuted = row.fidelityNotExecuted = null; row.transExecuted = row.transNotExecuted = null;
        if (v2) {
            const tf = F.transFired[c], tn = F.transmissions[c] - tf;
            row.fidelityExecuted = div(F.unchangedFired[c], tf); row.fidelityNotExecuted = div(F.unchanged[c] - F.unchangedFired[c], tn);
            row.transExecuted = tf; row.transNotExecuted = tn;
        }
        rows.push(row);
    }
    const diversity = {activeRules: rows.filter(r => r.active).length, presentRules: rows.filter(r => r.present).length,
        presentInactive: rows.filter(r => r.present && !r.active).length,
        effectiveActiveRules: hill1(Array.from(F.activation)), effectiveBehaviours: hill1(agg.output),
        genomeShareUsed: v2 ? div(S.usedRulesDead, S.genomeSizeDead) : null, usedHist: v2 ? sumArrays(sel.map(r => r.ext.usedHist)) : null,
        meanGenomeSizeDead: v2 ? div(S.genomeSizeDead, S.deaths - S.emptyGenomeDead) : null, completedLives: S.deaths};
    let generation = null;
    if (gen && gen.bins.length) {
        const top = rows.filter(r => r.executions > 0).sort((x, y) => y.executions - x.executions).slice(0, 8).map(r => r.c);
        generation = {genBin: gen.genBin, known: genKnown, topRules: top,
            bins: gen.bins.map(b => { const row = gen.byBin.get(b), tot = gen.total.get(b);
                return {bin: b, from: b * gen.genBin, to: (b + 1) * gen.genBin - 1, executions: tot,
                    activeRules: Array.from(row).filter(v => v > 0).length, effectiveActiveRules: hill1(Array.from(row)),
                    topShares: top.map(c => div(row[c], tot))}; })};
    }
    return {fromTick: agg.tickStart, toTick: agg.tickEnd, windows: sel.length, v2, rows, diversity, generation, scalars: S, totalExecutions: totalExec,
        dormant: rows.filter(r => r.dormant).sort((x, y) => (y.prevalence ?? 0) - (x.prevalence ?? 0))};
}

// One summary per record (window) for time series.
function functionalSeries(records) {
    return (records || []).map(r => {
        const F = r.fields, S = r.scalars, nc = F.activation.length, ex = sum(F.activation);
        let active = 0, present = 0, presentInactive = 0;
        for (let c = 0; c < nc; c++) { const p = F.carrierTicks[c] > 0, a = F.activation[c] > 0; if (p) present++; if (a) active++; if (p && !a) presentInactive++; }
        return {tickStart: r.tickStart, tickEnd: r.tickEnd, executions: ex, executionsPerLive: div(ex, S.liveTicks),
            activeRules: active, presentRules: present, presentInactive, effectiveActiveRules: hill1(F.activation), effectiveBehaviours: hill1(r.output),
            genomeShareUsed: 'usedRulesDead' in S ? div(S.usedRulesDead, S.genomeSizeDead) : null,
            meanExecGeneration: F.execGenSum && S.execGenUnknown === 0 ? div(sum(F.execGenSum), ex) : null,
            liveMean: div(S.liveTicks, S.ticks), births: S.births, reproRate: div(S.reproducedDead, S.deaths)};
    });
}

// Functional and genetic similarity of two aggregated ranges, on the same conditions:
// functional = 1 − total-variation distance of executions over (condition, output);
// genetic    = 1 − mean over conditions of |prevalence A − prevalence B| (carrier frequencies);
// plus Jaccard indices of the active and of the present rule sets.
function rangeSimilarity(aggA, aggB) {
    const nc = aggA.ncond, pa = new Array(nc), pb = new Array(nc);
    for (let c = 0; c < nc; c++) { pa[c] = div(aggA.fields.carrierTicks[c], aggA.scalars.liveTicks) || 0; pb[c] = div(aggB.fields.carrierTicks[c], aggB.scalars.liveTicks) || 0; }
    const ta = sum(aggA.output) || 1, tb = sum(aggB.output) || 1;
    let tv = 0; for (let q = 0; q < aggA.output.length; q++) tv += Math.abs(aggA.output[q] / ta - aggB.output[q] / tb);
    let md = 0; for (let c = 0; c < nc; c++) md += Math.abs(pa[c] - pb[c]);
    const jac = f => { let i = 0, u = 0; for (let c = 0; c < nc; c++) { const x = f(aggA, c), y = f(aggB, c); if (x || y) u++; if (x && y) i++; } return u ? i / u : null; };
    return {functional: 1 - tv / 2, genetic: 1 - md / nc,
        activeJaccard: jac((g, c) => g.fields.activation[c] > 0), presentJaccard: jac((g, c) => g.fields.carrierTicks[c] > 0)};
}
// stages = [{name, from, to}]: per-stage summaries, pairwise similarity, and for consecutive
// stages the rules that became more or less active, stopped executing while still carried, or
// started executing.
function stageComparison(records, stages, info, {top = 12} = {}) {
    const ok = stages.map(s => ({...s, agg: aggregateActivity(records, {fromTick: s.from, toTick: s.to})})).filter(s => s.agg);
    const sim = ok.map(a => ok.map(b => rangeSimilarity(a.agg, b.agg)));
    const summary = ok.map(s => { const fa = functionalActivity(records, {fromTick: s.from, toTick: s.to, info});
        return {name: s.name, from: s.agg.tickStart, to: s.agg.tickEnd, diversity: fa.diversity, executions: fa.totalExecutions,
            executionsPerLive: div(fa.totalExecutions, s.agg.scalars.liveTicks), live: div(s.agg.scalars.liveTicks, s.agg.scalars.ticks)}; });
    const steps = [];
    for (let i = 1; i < ok.length; i++) {
        const A = ok[i - 1].agg, B = ok[i].agg, nc = A.ncond, tA = sum(A.fields.activation) || 1, tB = sum(B.fields.activation) || 1, rows = [];
        for (let c = 0; c < nc; c++) {
            const sa = A.fields.activation[c] / tA, sb = B.fields.activation[c] / tB;
            rows.push({c, rule: info ? info[c].label : String(c), shareA: sa, shareB: sb, dShare: sb - sa,
                prevalenceA: div(A.fields.carrierTicks[c], A.scalars.liveTicks), prevalenceB: div(B.fields.carrierTicks[c], B.scalars.liveTicks),
                usageA: div(A.fields.activation[c], A.fields.carrierTicks[c]), usageB: div(B.fields.activation[c], B.fields.carrierTicks[c]),
                disusedWhilePresent: A.fields.activation[c] > 0 && B.fields.activation[c] === 0 && B.fields.carrierTicks[c] > 0,
                newlyActive: A.fields.activation[c] === 0 && B.fields.activation[c] > 0});
        }
        const by = d => rows.slice().sort((x, y) => d * (y.dShare - x.dShare)).slice(0, top);
        steps.push({from: ok[i - 1].name, to: ok[i].name, moreActive: by(1), lessActive: by(-1),
            disusedWhilePresent: rows.filter(r => r.disusedWhilePresent).sort((x, y) => (y.prevalenceB ?? 0) - (x.prevalenceB ?? 0)),
            newlyActive: rows.filter(r => r.newlyActive),
            dEffectiveActive: summary[i].diversity.effectiveActiveRules - summary[i - 1].diversity.effectiveActiveRules,
            similarity: sim[i - 1][i]});
    }
    return {stages: summary, similarity: sim, steps,
        finalVsEarlier: ok.length > 1 ? ok.slice(0, -1).map((s, i) => ({name: s.name, ...sim[ok.length - 1][i]})) : []};
}
// Active and present rule sets of founder lineages in one profile dump (living organisms; for a
// living organism every encounter was an execution). genomeOf(row) → decoded genome or null.
function lineageActiveSets(profileRows, genomeOf, ncond, {minOrganisms = 20, share = 0.5} = {}) {
    const groups = new Map();
    for (const row of profileRows) { const f = row[1]; if (!groups.has(f)) groups.set(f, []); groups.get(f).push(row); }
    const lin = [];
    for (const [founder, rows] of groups) {
        if (rows.length < minOrganisms) continue;
        const ex = new Float64Array(ncond), car = new Float64Array(ncond); let withGenome = 0;
        for (const row of rows) {
            const p = row[6]; for (let q = 0; q < p.length; q += 2) ex[p[q]]++;
            const g = genomeOf(row); if (g) { withGenome++; for (let c = 0; c < ncond; c++) if (g[c] !== -1) car[c]++; }
        }
        const active = new Set(), present = new Set();
        for (let c = 0; c < ncond; c++) { if (ex[c] / rows.length >= share) active.add(c); if (withGenome && car[c] / withGenome >= share) present.add(c); }
        lin.push({founder, organisms: rows.length, active, present});
    }
    const jac = (a, b) => { let i = 0; for (const x of a) if (b.has(x)) i++; const u = a.size + b.size - i; return u ? i / u : null; };
    const pairs = [];
    for (let i = 0; i < lin.length; i++) for (let j = i + 1; j < lin.length; j++)
        pairs.push({a: lin[i].founder, b: lin[j].founder, activeJaccard: jac(lin[i].active, lin[j].active), presentJaccard: jac(lin[i].present, lin[j].present)});
    return {lineages: lin.map(l => ({founder: l.founder, organisms: l.organisms, activeRules: l.active.size, presentRules: l.present.size})), pairs, share, minOrganisms};
}
Object.assign(FGEA, {faHasV2, functionalActivity, functionalSeries, rangeSimilarity, stageComparison, lineageActiveSets, mhRiskDiff, mhMeanDiff});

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
// and sample-tick reconstruction as evolutionFromLog / analysis/prepare.js, generations, and (with
// origins: true, the default) the same allele-origin statistics as evolutionFromLog plus the rule
// history, persistence distributions and emergence events described in FGEA.md ("Rule origins").
//
// Allele origins, as in evolutionFromLog: an organism is the origin of its allele at condition c when
// its output there differs from its parent's (a founder: when it has a rule there). This is exactly
// when organismlog.js records a delta, so packed genomes and deltas give the same origins. Each
// living organism holds the origin of each of its alleles; an origin's statistics are final once
// its last carrier has died (no later organism can inherit it), so it is then folded into the
// per-condition totals and forgotten. Memory: living organisms × conditions, plus open origins.
//
// Chunk c: {start, count, parent, founder, birth, death} plus either deltas {deltaStart (count+1
// absolute entries), deltaBase (= deltaStart[0]), deltaCond, deltaVal} or decodeGenome(i, into, off)
// (writes organism start+i's outputs, -1 = no rule, into into[off..off+ncond)).
const INF32 = 2147483647, LOG_BINS = 32, PERSIST_DENSE = 4096;
const log2bin = x => Math.min(LOG_BINS - 1, 31 - Math.clz32(x + 1));
const GS_TYPES = {Int8Array, Uint8Array, Uint16Array, Int32Array, Uint32Array, Float64Array};
const GS_ARRAYS = {   // name → [type, length(stream)]; everything that state() saves besides meta
    sGenomes: ['Int8Array', s => s.cap * s.ncond], sGen: ['Int32Array', s => s.cap], sFdr: ['Int32Array', s => s.cap], sId: ['Int32Array', s => s.cap],
    sBirth: ['Int32Array', s => s.cap], sDeath: ['Int32Array', s => s.cap], sAlive: ['Uint8Array', s => s.cap], sLin: ['Int32Array', s => s.cap],
    sOrig: ['Int32Array', s => s.withOrigins ? s.cap * s.ncond : 0],
    oOrg: ['Int32Array', s => s.oCap], oC: ['Uint16Array', s => s.oCap], oV: ['Int8Array', s => s.oCap], oBirth: ['Int32Array', s => s.oCap], oGen: ['Int32Array', s => s.oCap],
    oFdr: ['Int32Array', s => s.oCap], oIsF: ['Uint8Array', s => s.oCap], oAlive: ['Int32Array', s => s.oCap],
    oRec: ['Int32Array', s => 4 * s.oCap],   // per origin, interleaved for cache locality: carriers ever, last tick (INF32 = never died), max generation, sweep mark
    linId: ['Int32Array', s => s.linCap], linLive: ['Int32Array', s => s.linCap], linK: ['Int32Array', s => s.withOrigins ? s.linCap * s.K : 0],
    transmissions: ['Float64Array', s => s.nWin * s.ncond], unchanged: ['Float64Array', s => s.nWin * s.ncond], outputChanged: ['Float64Array', s => s.nWin * s.ncond],
    lost: ['Float64Array', s => s.nWin * s.ncond], gained: ['Float64Array', s => s.nWin * s.ncond],
    carriersAlive: ['Float64Array', s => s.ncond], aliveByOut: ['Float64Array', s => s.K], live: ['Int32Array', s => s.nS + 1], dOut: ['Int32Array', s => (s.nS + 1) * s.K],
    cOrig: ['Float64Array', s => s.ncond], cFO: ['Float64Array', s => s.ncond], cMO: ['Float64Array', s => s.ncond], cExt: ['Float64Array', s => s.ncond],
    cPSum: ['Float64Array', s => s.ncond], cPN: ['Float64Array', s => s.ncond], cSpread: ['Float64Array', s => s.ncond], cAgeG: ['Float64Array', s => s.ncond], cAgeT: ['Float64Array', s => s.ncond],
    pDense: ['Uint32Array', s => s.withOrigins ? s.ncond * PERSIST_DENSE : 0], pLog: ['Float64Array', s => s.ncond * LOG_BINS], dLog: ['Float64Array', s => s.ncond * LOG_BINS],
    evNovel: ['Float64Array', s => s.nWin * s.ncond], evIndep: ['Float64Array', s => s.nWin * s.ncond], evWithin: ['Float64Array', s => s.nWin * s.ncond],
    rFirstBirth: ['Int32Array', s => s.K], rFirstGen: ['Int32Array', s => s.K], rLastGen: ['Int32Array', s => s.K], rLast: ['Int32Array', s => s.K],
    rCarr: ['Float64Array', s => s.K], rMut: ['Float64Array', s => s.K], rFO: ['Float64Array', s => s.K], rLive: ['Int32Array', s => s.K], rLost: ['Float64Array', s => s.K],
    rReap: ['Float64Array', s => s.K], rNov: ['Float64Array', s => s.K], rInd: ['Float64Array', s => s.K], rWit: ['Float64Array', s => s.K], rEver: ['Uint8Array', s => s.K], rAgeSum: ['Float64Array', s => s.K], gBits: ['Uint8Array', s => s.K * s.gRow],
};
const GS_SERIES = ['transmissions', 'unchanged', 'outputChanged', 'lost', 'gained'];
const GS_META = ['ncond', 'n', 'organisms', 'T', 'W', 'ST', 'withOrigins', 'minConvOpt', 'K', 'nWin', 'nS', 'cap', 'oCap', 'linCap', 'gRow',
    'relTick', 'done', 'edges', 'founders', 'maxGeneration', 'lastBirth', 'peakSlots', 'peakOrigins', 'peakLineages'];
class GenealogyStream {
    constructor({ncond, n, organisms, exportTick, windowTicks, sampleTicks = [], origins = true, minConvergentCarriers = null}) {
        // Every field is created here by name, in a fixed order, so V8 keeps fast properties (fields added
        // with computed keys put the object in slow dictionary mode, 4× slower); fromState only overwrites.
        this.ncond = ncond; this.n = n; this.organisms = organisms; this.T = exportTick; this.W = windowTicks; this.ST = sampleTicks;
        this.withOrigins = !!origins; this.minConvOpt = minConvergentCarriers;
        this.K = ncond * n; this.nWin = Math.floor(exportTick / windowTicks) + 1; this.nS = sampleTicks.length;
        this.cap = 0; this.oCap = 0; this.linCap = 0; this.gRow = 0;
        this.relTick = -1; this.done = 0; this.edges = 0; this.founders = 0; this.maxGeneration = 0; this.lastBirth = -1;
        this.peakSlots = 0; this.peakOrigins = 0; this.peakLineages = 0;
        const mk = k => new GS_TYPES[GS_ARRAYS[k][0]](GS_ARRAYS[k][1](this));
        this.sGenomes = mk('sGenomes');
        this.sGen = mk('sGen');
        this.sFdr = mk('sFdr');
        this.sId = mk('sId');
        this.sBirth = mk('sBirth');
        this.sDeath = mk('sDeath');
        this.sAlive = mk('sAlive');
        this.sLin = mk('sLin');
        this.sOrig = mk('sOrig');
        this.oOrg = mk('oOrg');
        this.oC = mk('oC');
        this.oV = mk('oV');
        this.oBirth = mk('oBirth');
        this.oGen = mk('oGen');
        this.oFdr = mk('oFdr');
        this.oIsF = mk('oIsF');
        this.oAlive = mk('oAlive');
        this.oRec = mk('oRec');
        this.linId = mk('linId');
        this.linLive = mk('linLive');
        this.linK = mk('linK');
        this.transmissions = mk('transmissions');
        this.unchanged = mk('unchanged');
        this.outputChanged = mk('outputChanged');
        this.lost = mk('lost');
        this.gained = mk('gained');
        this.carriersAlive = mk('carriersAlive');
        this.aliveByOut = mk('aliveByOut');
        this.live = mk('live');
        this.dOut = mk('dOut');
        this.cOrig = mk('cOrig');
        this.cFO = mk('cFO');
        this.cMO = mk('cMO');
        this.cExt = mk('cExt');
        this.cPSum = mk('cPSum');
        this.cPN = mk('cPN');
        this.cSpread = mk('cSpread');
        this.cAgeG = mk('cAgeG');
        this.cAgeT = mk('cAgeT');
        this.pDense = mk('pDense');
        this.pLog = mk('pLog');
        this.dLog = mk('dLog');
        this.evNovel = mk('evNovel');
        this.evIndep = mk('evIndep');
        this.evWithin = mk('evWithin');
        this.rFirstBirth = mk('rFirstBirth');
        this.rFirstGen = mk('rFirstGen');
        this.rLastGen = mk('rLastGen');
        this.rLast = mk('rLast');
        this.rCarr = mk('rCarr');
        this.rMut = mk('rMut');
        this.rFO = mk('rFO');
        this.rLive = mk('rLive');
        this.rLost = mk('rLost');
        this.rReap = mk('rReap');
        this.rNov = mk('rNov');
        this.rInd = mk('rInd');
        this.rWit = mk('rWit');
        this.rEver = mk('rEver');
        this.rAgeSum = mk('rAgeSum');
        this.gBits = mk('gBits');
        this.slotOf = null; this.free = null; this.release = null; this.oFree = null; this.linOf = null; this.linFree = null; this.pOver = null; this.aliveIds = null; this.cAlive = null;
        this.rFirstBirth.fill(INF32); this.rFirstGen.fill(INF32); this.rLastGen.fill(-1); this.rLast.fill(-1);
        this._rebuild();
    }
    // Maps and free lists, rebuilt from the arrays (after construction or restore). Slot, origin and
    // lineage indices may be assigned differently after a restore; no result depends on them.
    _rebuild() {
        this.slotOf = new Map(); this.free = []; this.release = new Map(); this.oFree = []; this.linOf = new Map(); this.linFree = [];
        if (!this.pOver) this.pOver = new Map();
        if (!this.aliveIds) this.aliveIds = [];
        for (let s = this.cap - 1; s >= 0; s--) {
            const id = this.sId[s];
            if (id < 0) { this.free.push(s); continue; }
            this.slotOf.set(id, s);
            const d = this.sDeath[s];
            if (d >= 0 && !this.sAlive[s]) { let l = this.release.get(d); if (!l) this.release.set(d, l = []); l.push(id); }
        }
        for (const l of this.release.values()) l.sort((a, b) => a - b);
        for (let o = this.oCap - 1; o >= 0; o--) if (this.oOrg[o] < 0) this.oFree.push(o);
        for (let l = this.linCap - 1; l >= 0; l--) { if (this.linId[l] < 0) this.linFree.push(l); else this.linOf.set(this.linId[l], l); }
    }
    // Checkpoint: typed arrays + JSON meta (analysis/data/job.js saves this after every chunk).
    state() {
        const st = {meta: {}};
        for (const k of GS_META) st.meta[k] = this[k];
        st.meta.pOver = [...this.pOver.entries()];
        for (const k of Object.keys(GS_ARRAYS)) st[k] = this[k];
        st.aliveIds = Int32Array.from(this.aliveIds);
        return st;
    }
    static fromState(st) {
        const M = st.meta, g = new GenealogyStream({ncond: M.ncond, n: M.n, organisms: M.organisms, exportTick: M.T, windowTicks: M.W, sampleTicks: M.ST, origins: M.withOrigins, minConvergentCarriers: M.minConvOpt});
        for (const k of GS_META) g[k] = st.meta[k];
        for (const k of Object.keys(GS_ARRAYS)) g[k] = st[k];
        g.pOver = new Map(st.meta.pOver); g.aliveIds = Array.from(st.aliveIds);
        g._rebuild();
        return g;
    }
    _growSlots() {
        const cap = Math.max(1024, this.cap * 2), nc = this.ncond, old = this.cap;
        const grow = (k, per) => { const a = new this[k].constructor(cap * per); a.set(this[k]); this[k] = a; };
        grow('sGenomes', nc); grow('sGen', 1); grow('sFdr', 1); grow('sId', 1); grow('sBirth', 1); grow('sDeath', 1); grow('sAlive', 1); grow('sLin', 1);
        if (this.withOrigins) grow('sOrig', nc);
        this.sId.fill(-1, old); this.cap = cap;
        for (let s = cap - 1; s >= old; s--) this.free.push(s);
    }
    _growOrigins() {
        const cap = Math.max(4096, this.oCap * 2), old = this.oCap;
        for (const k of ['oOrg', 'oC', 'oV', 'oBirth', 'oGen', 'oFdr', 'oIsF', 'oAlive']) { const a = new this[k].constructor(cap); a.set(this[k]); this[k] = a; }
        { const a = new Int32Array(4 * cap); a.set(this.oRec); this.oRec = a; }
        this.oOrg.fill(-1, old); this.oCap = cap;
        for (let o = cap - 1; o >= old; o--) this.oFree.push(o);
    }
    _growLineages() {
        const cap = Math.max(256, this.linCap * 2), old = this.linCap;
        for (const k of ['linId', 'linLive']) { const a = new this[k].constructor(cap); a.set(this[k]); this[k] = a; }
        if (this.withOrigins) { const a = new Int32Array(cap * this.K); a.set(this.linK); this.linK = a; }
        this.linId.fill(-1, old); this.linCap = cap;
        for (let l = cap - 1; l >= old; l--) this.linFree.push(l);
    }
    _growBits(g) {
        const row = Math.max(this.gRow * 2, (g >> 3) + 1, 64), K = this.K, b = new Uint8Array(K * row);
        for (let k = 0; k < K; k++) b.set(this.gBits.subarray(k * this.gRow, (k + 1) * this.gRow), k * row);
        this.gBits = b; this.gRow = row;
    }
    _firstAbove(x) { const ST = this.ST; let lo = 0, hi = this.nS; while (lo < hi) { const m = (lo + hi) >> 1; if (ST[m] > x) hi = m; else lo = m + 1; } return lo; }
    add(c) {
        const {ncond, n, T, W, nWin, nS, K} = this, OR = this.withOrigins;
        if (c.start !== this.done) throw new Error(`chunk starts at organism ${c.start}, expected ${this.done}`);
        for (let i = 0; i < c.count; i++) {
            const id = c.start + i, b = c.birth[i], dth = c.death[i], p = c.parent[i], f = c.founder[i];
            if (b < this.lastBirth) throw new Error(`organism ${id} is born at tick ${b}, before organism ${id - 1} (tick ${this.lastBirth}): the file is not in birth order or is damaged`);
            this.lastBirth = b;
            // Free organisms that died before this birth: they can no longer be parents.
            for (; this.relTick < b; this.relTick++) {
                const list = this.release.get(this.relTick);
                if (list) { for (const x of list) this._free(this.slotOf.get(x)); this.release.delete(this.relTick); }
            }
            if (!this.free.length) this._growSlots();
            const s = this.free.pop(), o = s * ncond;
            let ps = -1;
            if (p >= 0) { ps = this.slotOf.get(p); if (ps === undefined) throw new Error(`organism ${id}'s parent ${p} is not alive at its birth (tick ${b}): the file is damaged`); }
            const G = this.sGenomes;   // after any growth
            const g = p < 0 ? 0 : this.sGen[ps] + 1;
            if (p < 0) this.founders++; else this.edges++;
            if (c.decodeGenome) c.decodeGenome(i, G, o);
            else {
                if (p < 0) G.fill(-1, o, o + ncond); else G.copyWithin(o, ps * ncond, ps * ncond + ncond);
                for (let d = c.deltaStart[i] - c.deltaBase, e = c.deltaStart[i + 1] - c.deltaBase; d < e; d++) {
                    const cc = c.deltaCond[d], v = c.deltaVal[d];
                    if (cc >= ncond || v < -1 || v >= n) throw new Error(`organism ${id} has an invalid rule change (condition ${cc}, output ${v}): the file is damaged`);
                    G[o + cc] = v;
                }
            }
            this.sId[s] = id; this.sGen[s] = g; this.sFdr[s] = f; this.sBirth[s] = b; this.sDeath[s] = dth;
            const alive = b < T && (dth < 0 || dth >= T);
            this.sAlive[s] = alive ? 1 : 0;
            if (g > this.maxGeneration) this.maxGeneration = g;
            // lineage (founder) index, recycled when the lineage has no living member
            let lin = this.linOf.get(f);
            if (lin === undefined) { if (!this.linFree.length) this._growLineages(); lin = this.linFree.pop(); this.linOf.set(f, lin); this.linId[lin] = f; this.linLive[lin] = 0; if (OR) this.linK.fill(0, lin * K, lin * K + K); }
            this.sLin[s] = lin; this.linLive[lin]++;
            const w0 = Math.min(nWin - 1, Math.floor(b / W)) * ncond, po = ps * ncond;
            if (ps >= 0) {
                const TR = this.transmissions, UN = this.unchanged, LO = this.lost, OC = this.outputChanged, GA = this.gained;
                for (let cc = 0; cc < ncond; cc++) {
                    const pv = G[po + cc], v = G[o + cc], w = w0 + cc;
                    if (pv !== -1) { TR[w]++; if (v === pv) UN[w]++; else if (v === -1) LO[w]++; else OC[w]++; }
                    else if (v !== -1) GA[w]++;
                }
            }
            if (alive) { this.aliveIds.push(id); const CA = this.carriersAlive, AB = this.aliveByOut; for (let cc = 0; cc < ncond; cc++) { const v = G[o + cc]; if (v !== -1) { CA[cc]++; AB[cc * n + v]++; } } }
            if (nS) {
                const s0 = this._firstAbove(b), s1 = dth < 0 ? nS : this._firstAbove(dth);
                if (s1 > s0) {
                    this.live[s0]++; this.live[s1]--;
                    const A = s0 * K, B = s1 * K, DO = this.dOut;
                    for (let cc = 0; cc < ncond; cc++) { const v = G[o + cc]; if (v !== -1) { DO[A + cc * n + v]++; DO[B + cc * n + v]--; } }
                }
            }
            if (OR) this._origins(id, s, ps, o, po, b, dth, g, f, lin, alive, w0);
            this.slotOf.set(id, s);
            if (dth >= 0 && !alive) { let l = this.release.get(dth); if (!l) this.release.set(dth, l = []); l.push(id); }
        }
        this.done += c.count;
        if (this.slotOf.size > this.peakSlots) this.peakSlots = this.slotOf.size;
        const openO = this.oCap - this.oFree.length; if (openO > this.peakOrigins) this.peakOrigins = openO;
        if (this.linOf.size > this.peakLineages) this.peakLineages = this.linOf.size;
    }
    // Per carrier only what must be counted per carrier happens here; everything that depends only
    // on an origin (rule first/last tick and generation, carriers ever, generations observed) is
    // folded in when the origin is created or closed. Births are monotone and a carrier's parent is
    // alive at its birth, so an inherited allele always has a living carrier (rLive > 0), the origin
    // organism is the origin's earliest carrier, and the generations an origin reaches are exactly
    // oGen..oMaxGen (each carrier's parent carries the same origin one generation earlier).
    _origins(id, s, ps, o, po, b, dth, g, f, lin, alive, w0) {
        const {ncond, n, K, T} = this, G = this.sGenomes, last = dth < 0 ? INF32 : dth, lk = lin * K, so = s * ncond, pso = ps * ncond;
        const sOrig = this.sOrig, rLive = this.rLive, linK = this.linK;
        let R = this.oRec, oAlive = this.oAlive, oGen = this.oGen, oBirth = this.oBirth;
        for (let cc = 0; cc < ncond; cc++) {
            const v = G[o + cc];
            if (v === -1) { sOrig[so + cc] = -1; continue; }
            const k = cc * n + v;
            let og;
            if (ps < 0 || G[po + cc] !== v) {
                // A new origin. Mutation origins are classed by whether the allele (condition, output)
                // was carried, at this birth, by no living organism / only other lineages / this lineage.
                if (ps >= 0) {
                    const w = w0 + cc;
                    if (rLive[k] === 0) { this.evNovel[w]++; this.rNov[k]++; } else if (linK[lk + k] > 0) { this.evWithin[w]++; this.rWit[k]++; } else { this.evIndep[w]++; this.rInd[k]++; }
                    this.rMut[k]++; this.cMO[cc]++;
                } else { this.rFO[k]++; this.cFO[cc]++; }
                this.cOrig[cc]++;
                if (rLive[k] === 0 && this.rEver[k]) this.rReap[k]++;
                this.rEver[k] = 1;
                if (b < this.rFirstBirth[k]) this.rFirstBirth[k] = b;
                if (g < this.rFirstGen[k]) this.rFirstGen[k] = g;
                if (!this.oFree.length) { this._sweepOrigins(); R = this.oRec; oAlive = this.oAlive; oGen = this.oGen; oBirth = this.oBirth; }
                og = this.oFree.pop();
                this.oOrg[og] = id; this.oC[og] = cc; this.oV[og] = v; oBirth[og] = b; oGen[og] = g; this.oFdr[og] = f; this.oIsF[og] = ps < 0 ? 1 : 0;
                R[4 * og] = 0; R[4 * og + 1] = 0; R[4 * og + 2] = g; R[4 * og + 3] = 0; oAlive[og] = 0;
            } else og = sOrig[pso + cc];
            sOrig[so + cc] = og;
            const r = 4 * og; R[r]++;
            if (last > R[r + 1]) R[r + 1] = last;
            if (g > R[r + 2]) R[r + 2] = g;
            rLive[k]++; linK[lk + k]++;
            if (alive) { oAlive[og]++; this.cAgeG[cc] += g - oGen[og]; this.cAgeT[cc] += T - oBirth[og]; this.rAgeSum[k] += T - b; }
        }
    }
    // Releases a dead organism's slot. Per allele only the carrier counts change (small arrays that stay
    // in cache); its origins are closed later by _sweepOrigins, once no held organism refers to them.
    _free(s) {
        const id = this.sId[s], lin = this.sLin[s];
        if (this.withOrigins) {
            const {ncond, n, K} = this, so = s * ncond, G = this.sGenomes, rLive = this.rLive, rLost = this.rLost, linK = this.linK, lk = lin * K;
            for (let cc = 0; cc < ncond; cc++) {
                const v = G[so + cc];
                if (v === -1) continue;
                const k = cc * n + v;
                if (--rLive[k] === 0) rLost[k]++;
                linK[lk + k]--;
            }
        }
        if (--this.linLive[lin] === 0) { this.linOf.delete(this.linId[lin]); this.linId[lin] = -1; this.linFree.push(lin); }
        this.slotOf.delete(id); this.sId[s] = -1; this.free.push(s);
    }
    // Closes every open origin that no held organism carries (its carriers have all died and been
    // released, so its record is final), then grows the pool if it is still over three-quarters full.
    // Run only when the pool is full; when an origin is closed does not change any result.
    _sweepOrigins() {
        const {ncond, cap, oCap} = this, R = this.oRec, S = this.sOrig, sId = this.sId;
        for (let og = 0; og < oCap; og++) R[4 * og + 3] = 0;
        for (let s = 0; s < cap; s++) {
            if (sId[s] < 0) continue;
            for (let cc = 0, so = s * ncond; cc < ncond; cc++) { const og = S[so + cc]; if (og >= 0) R[4 * og + 3] = 1; }
        }
        for (let og = 0; og < oCap; og++) if (this.oOrg[og] >= 0 && R[4 * og + 3] === 0) this._closeOrigin(og);
        if (this.oFree.length <= oCap / 4) this._growOrigins();
    }
    // Folds a finished origin into the per-condition totals (definitions as in evolutionFromLog).
    _closeOrigin(og) {
        const R = this.oRec, carr = R[4 * og], oLast = R[4 * og + 1];
        const cc = this.oC[og], k = cc * this.n + this.oV[og], g0 = this.oGen[og], g1 = R[4 * og + 2];
        this.rCarr[k] += carr;
        if (oLast > this.rLast[k]) this.rLast[k] = oLast;
        if (g1 > this.rLastGen[k]) this.rLastGen[k] = g1;
        // generations g0..g1 observed: set those bits of rule k's bitset
        if ((g1 >> 3) >= this.gRow) this._growBits(g1);
        const B = this.gBits, base = k * this.gRow;
        for (let x = g0; x <= g1;) {
            if ((x & 7) === 0 && x + 7 <= g1) { const e = (g1 + 1) >> 3; B.fill(255, base + (x >> 3), base + e); x = e << 3; }
            else { B[base + (x >> 3)] |= 1 << (x & 7); x++; }
        }
        if (carr > this.cSpread[cc]) this.cSpread[cc] = carr;
        this.dLog[cc * LOG_BINS + log2bin(g1 - g0)]++;
        if (this.oAlive[og] === 0 && oLast !== INF32) {
            const life = oLast - this.oBirth[og];
            this.cExt[cc]++; this.cPSum[cc] += life; this.cPN[cc]++;
            if (life < PERSIST_DENSE) this.pDense[cc * PERSIST_DENSE + life]++;
            else { const key = cc * 1e9 + life; this.pOver.set(key, (this.pOver.get(key) || 0) + 1); }
            this.pLog[cc * LOG_BINS + log2bin(life)]++;
        }
        this.oOrg[og] = -1; this.oFree.push(og);
    }
    // k-th smallest (0-based) extinct-origin lifetime at condition cc, from the exact histogram.
    _persistOrder(cc, k) {
        const base = cc * PERSIST_DENSE;
        for (let v = 0; v < PERSIST_DENSE; v++) { k -= this.pDense[base + v]; if (k < 0) return v; }
        const over = [...this.pOver.entries()].filter(([key]) => Math.floor(key / 1e9) === cc).map(([key, cnt]) => [key - cc * 1e9, cnt]).sort((a, b) => a[0] - b[0]);
        for (const [v, cnt] of over) { k -= cnt; if (k < 0) return v; }
        return NaN;
    }
    genome(id) { const s = this.slotOf.get(id); if (s === undefined) throw new Error(`genome of organism ${id} is not held (not alive at export)`); return this.sGenomes.slice(s * this.ncond, (s + 1) * this.ncond); }
    founder(id) { return this.sFdr[this.slotOf.get(id)]; }
    // Bytes held for living organisms, open origins and lineages (the bounded part of the memory).
    heldBytes() { return this.cap * (this.ncond * (this.withOrigins ? 5 : 1) + 29) + this.oCap * 40 + this.linCap * (8 + 4 * (this.withOrigins ? this.K : 0)); }
    finish() {
        if (this.done !== this.organisms) throw new Error(`read ${this.done} of ${this.organisms} organisms`);
        const {ncond, n, nWin, nS, K, T} = this, div = (a, b) => b > 0 ? a / b : null, rows = [];
        const minConv = this.minConvOpt ?? Math.max(1, Math.round(0.01 * this.aliveIds.length));
        let byOut = null;
        if (this.withOrigins) {
            // Organisms that died after the last birth: release them so their alleles' losses are counted.
            for (let s = 0; s < this.cap; s++) if (this.sId[s] >= 0 && this.sDeath[s] >= 0 && !this.sAlive[s]) this._free(s);
            // Origins still carried at the end: alive at export → convergence tables; then fold in.
            byOut = Array.from({length: K}, () => ({origins: 0, mutOrigins: 0, founders: new Set(), carriers: 0, byFounder: new Map(), mutCarriersBig: 0}));
            this.cAlive = new Float64Array(ncond);
            for (let og = 0; og < this.oCap; og++) {
                if (this.oOrg[og] < 0) continue;
                const al = this.oAlive[og];
                if (al > 0) {
                    const cc = this.oC[og], a = byOut[cc * n + this.oV[og]], fd = this.oFdr[og], mut = !this.oIsF[og];
                    this.cAlive[cc]++; a.origins++; a.founders.add(fd); a.carriers += al;
                    if (mut) a.mutOrigins++;
                    let e = a.byFounder.get(fd); if (!e) a.byFounder.set(fd, e = {mut: 0, inherited: 0});
                    if (mut) e.mut += al; else e.inherited += al;
                    if (mut && al >= minConv) a.mutCarriersBig++;
                }
                this._closeOrigin(og);
            }
            for (const a of byOut) { let lin = 0, ml = 0; for (const e of a.byFounder.values()) if (e.mut + e.inherited >= minConv) { lin++; if (e.mut >= e.inherited) ml++; } a.lineages = lin; a.mutLineages = ml; }
        }
        for (let c = 0; c < ncond; c++) {
            const t = {};
            for (const k of GS_SERIES) { let s = 0; for (let w = 0; w < nWin; w++) s += this[k][w * ncond + c]; t[k] = s; }
            const row = {c, ...t, unchangedRate: div(t.unchanged, t.transmissions), lossRate: div(t.lost, t.transmissions), gainRate: div(t.gained, this.edges - t.transmissions),
                carriersAlive: this.carriersAlive[c], aliveCarriersByOutput: Array.from(this.aliveByOut.subarray(c * n, c * n + n))};
            if (this.withOrigins) {
                const N = this.cPN[c], A = byOut.slice(c * n, c * n + n);
                let median = null;
                if (N > 0) { const q = (N - 1) / 2, lo = this._persistOrder(c, Math.floor(q)), hi = this._persistOrder(c, Math.ceil(q)); median = lo + (hi - lo) * (q - Math.floor(q)); }
                Object.assign(row, {origins: this.cOrig[c], founderOrigins: this.cFO[c], mutationOrigins: this.cMO[c], originsExtinct: this.cExt[c], originsAlive: this.cAlive[c], maxSpread: this.cSpread[c],
                    persistenceMedian: median, persistenceMean: div(this.cPSum[c], N),
                    alleleAgeGenerations: div(this.cAgeG[c], this.carriersAlive[c]), alleleAgeTicks: div(this.cAgeT[c], this.carriersAlive[c]),
                    aliveOriginsByOutput: A.map(a => a.origins), aliveFoundersByOutput: A.map(a => a.founders.size), aliveMutationOriginsByOutput: A.map(a => a.mutOrigins),
                    lineagesByOutput: A.map(a => a.lineages), mutationLineagesByOutput: A.map(a => a.mutLineages),
                    convergent: A.some(a => a.mutCarriersBig >= 2), convergentAcrossFounders: A.some(a => a.lineages >= 2 && a.mutLineages >= 1)});
            }
            rows.push(row);
        }
        const live = [], carriers = new Int32Array(nS * ncond), carrierOut = new Int32Array(nS * K), run = new Int32Array(K);
        for (let k = 0, l = 0; k < nS; k++) {
            l += this.live[k]; live.push(l);
            for (let j = 0; j < K; j++) { run[j] += this.dOut[k * K + j]; carrierOut[k * K + j] = run[j]; }
            for (let c = 0; c < ncond; c++) { let s = 0; for (let o = 0; o < n; o++) s += run[c * n + o]; carriers[k * ncond + c] = s; }
        }
        const out = {rows, series: Object.fromEntries(GS_SERIES.map(k => [k, Array.from(this[k])])), nWin, windowTicks: this.W,
            organisms: this.organisms, edges: this.edges, founders: this.founders, maxGeneration: this.maxGeneration, exportTick: T,
            aliveIds: this.aliveIds, reconstruction: nS ? {ticks: this.ST.slice(), live, carriers, carrierOut} : null,
            // memory diagnostics (depend on chunking and on resume; not results)
            peakSlots: this.peakSlots, peakOrigins: this.peakOrigins, peakLineages: this.peakLineages,
            minConvergentCarriers: minConv};
        if (this.withOrigins) out.origins = this._originsSummary(byOut);
        return out;
    }
    // Rule histories (one per condition and output), persistence and depth distributions, and
    // mutation-origin events per window. See FGEA.md "Rule origins" for the definitions.
    _originsSummary(byOut) {
        const {ncond, n, K, T} = this, popcount = x => { let c = 0; while (x) { x &= x - 1; c++; } return c; };
        const rules = [];
        for (let k = 0; k < K; k++) {
            if (!this.rEver[k]) continue;
            let gens = 0; for (let j = 0; j < this.gRow; j++) gens += popcount(this.gBits[k * this.gRow + j]);
            const aliveC = this.aliveByOut[k], lastTick = this.rLast[k] === INF32 ? T : this.rLast[k];
            rules.push({c: Math.floor(k / n), output: k % n, firstTick: this.rFirstBirth[k], lastTick, presentAtEnd: aliveC > 0, carriersAtEnd: aliveC,
                firstGeneration: this.rFirstGen[k], lastGeneration: this.rLastGen[k], generationsObserved: gens, durationTicks: lastTick - this.rFirstBirth[k],
                ruleAgeTicks: aliveC > 0 ? T - this.rFirstBirth[k] : null, meanCarrierAgeTicks: aliveC > 0 ? this.rAgeSum[k] / aliveC : null,
                carriersEver: this.rCarr[k], mutationOrigins: this.rMut[k], founderOrigins: this.rFO[k],
                novelEmergences: this.rNov[k], independentEmergences: this.rInd[k], withinLineageEmergences: this.rWit[k],
                timesLost: this.rLost[k], reappearances: this.rReap[k],
                aliveOrigins: byOut[k].origins, aliveFounderLineages: byOut[k].founders.size, lineages: byOut[k].lineages, mutationLineages: byOut[k].mutLineages});
        }
        const sumC = (arr, bins) => { const o = new Array(bins).fill(0); for (let c = 0; c < ncond; c++) for (let j = 0; j < bins; j++) o[j] += arr[c * bins + j]; return o; };
        return {rules, logBins: LOG_BINS, persistenceLog2: Array.from(this.pLog), depthLog2: Array.from(this.dLog),
            persistenceLog2All: sumC(this.pLog, LOG_BINS), depthLog2All: sumC(this.dLog, LOG_BINS),
            events: {novel: Array.from(this.evNovel), independent: Array.from(this.evIndep), withinLineage: Array.from(this.evWithin)}};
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
// bundle.evolution from a bounded-memory pass (prepared dataset or streamed .hxlg). src: {rows,
// series, nWin, windowTicks, organisms, edges, maxGeneration, exportTick, reconstruction, aliveIds,
// genome(id), founder(id), origins? (GenealogyStream rule histories etc.), minConvergentCarriers?}.
// Rows carry the allele-origin columns when the pass computed them.
// Rule histories with numbers rounded as in bundle rows (6 significant digits).
function roundOrigins(o) {
    return {...o, rules: o.rules.map(x => Object.fromEntries(Object.entries(x).map(([k, v]) => [k, typeof v === 'number' ? round6(v) : v])))};
}
function evolutionFromStream(src, samples, cfg) {
    const hasOrigins = !!(src.rows[0] && 'origins' in src.rows[0]);
    const patterns = evolutionPatterns({rows: src.rows, series: src.series, nWin: src.nWin, windowTicks: src.windowTicks}, samples);
    if (!hasOrigins) { patterns.repeatedAcquisition = null; patterns.convergentAlleles = null; }   // need allele origins
    const r = mulberry32(cfg.seed), pick = src.aliveIds.slice();
    for (let i = pick.length - 1; i > 0; i--) { const j = Math.floor(r() * (i + 1)); [pick[i], pick[j]] = [pick[j], pick[i]]; }
    const sub = pick.slice(0, 400);
    patterns.founderDivergence = founderDivergence(sub.map(id => src.genome(id)), sub.map(id => src.founder(id)), {seed: cfg.seed});
    const rec = src.reconstruction, rnd = v => typeof v === 'number' ? round6(v) : v;
    const out = {
        rows: src.rows.map(row => Object.fromEntries(Object.entries(row).map(([k, v]) => [k, rnd(v)]))),
        series: src.series, nWin: src.nWin, windowTicks: src.windowTicks,
        organisms: src.organisms, edges: src.edges, aliveAtExport: src.aliveIds.length, exportTick: src.exportTick, maxGeneration: src.maxGeneration,
        reconstruction: rec && rec.ticks.length ? {ticks: rec.ticks, live: rec.live, carriers: Array.from(rec.carriers)} : null,
        patterns,
    };
    if (out.reconstruction && rec.carrierOut) out.reconstruction.carrierOut = Array.from(rec.carrierOut);
    if (src.origins) out.origins = roundOrigins(src.origins);
    if (src.minConvergentCarriers !== undefined) out.minConvergentCarriers = src.minConvergentCarriers;
    return out;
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
const PREPARED_ORIGINS_NOTE = 'inheritance counts, carriers, reconstruction and allele-origin statistics (origins, persistence, allele age, convergence, rule histories) are exact and use the same definitions as the in-memory pass';
const STREAM_NOTE = 'organisms read in birth order in bounded memory; inheritance counts, carriers, reconstruction and allele-origin statistics (origins, persistence, allele age, convergence, rule histories) are exact and use the same definitions as the in-memory pass';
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
    bundle.evolution = evolutionFromStream(streamed, samples, cfg);
    notes.push('Genealogy streamed from the .hxlg: ' + (bundle.evolution.origins ? STREAM_NOTE : PREPARED_NOTE) + '.');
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
    bundle.meta.readStats = {seconds: +((now() - t0) / 1000).toFixed(2), chunk, peakGenomesHeld: streamed.peakSlots, peakOriginsHeld: streamed.peakOrigins, peakLineages: streamed.peakLineages, genomeBytesHeld: gs.heldBytes(), organisms: L, deltas: H.deltas};
    return bundle;
}
Object.assign(FGEA, {readHxlgBlob, HXLG_SECTIONS, isHxlg, hxlgPrefix, hxlgHeader, GenealogyStream, samplesFromHxlgSeries, defaultAnalysisConfig, evolutionFromStream, roundOrigins, phasesFromSeries, genealogyBundle, PREPARED_NOTE, PREPARED_ORIGINS_NOTE, STREAM_NOTE});

if (typeof module !== 'undefined' && module.exports) module.exports = FGEA; else root.FGEA = FGEA;
})(typeof globalThis !== 'undefined' ? globalThis : this);
