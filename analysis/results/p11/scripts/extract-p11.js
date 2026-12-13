// Reads the existing tools' outputs for run p11 (samples.json, phase-genomes*.json, fgea-bundle.json)
// and writes compact tables (CSV + summary.json) for the report. Computes nothing new: every number
// is copied from those outputs. One JSON is held in memory at a time.
const fs = require('fs');
const path = require('path');
const dir = path.resolve(process.argv[2] || path.join(__dirname, 'p11'));
const out = path.join(dir, 'report');
fs.mkdirSync(out, {recursive: true});
const csv = (file, rows) => {
    const cols = Object.keys(rows[0]);
    const esc = v => { const s = v == null ? '' : String(v); return /[",\n]/.test(s) ? '"' + s.replace(/"/g, '""') + '"' : s; };
    fs.writeFileSync(path.join(out, file), [cols.join(','), ...rows.map(r => cols.map(c => esc(r[c])).join(','))].join('\n') + '\n');
};
const r4 = v => v == null || Number.isNaN(v) ? null : Math.round(v * 1e4) / 1e4;
const summary = {};

// Population series straight from samples.json (the runner's per-sample record).
const S = JSON.parse(fs.readFileSync(path.join(dir, 'samples.json'), 'utf8'));
const run = JSON.parse(fs.readFileSync(path.join(dir, 'run.json'), 'utf8'));
summary.run = {seed: run.seed, ticks: run.ticks, stopReason: run.stopReason, samples: run.sampleCount,
    software: run.software, params: run.params, quietThreshold: run.quietThreshold, stableSamples: run.stableSamples,
    checkpoints: run.checkpoints.map(c => c.tick)};
const series = S.samples.map(s => ({tick: s.tick, occupancy: r4(s.pop), R: r4(s.colors[0]), G: r4(s.colors[1]), B: r4(s.colors[2]),
    birthsPerTick: r4(s.births), ruleDeathsPerTick: r4(s.ruleDeaths), randomDeathsPerTick: r4(s.randomDeaths),
    meanGenomeSize: r4(s.meanGenome), distinctGenomes: s.distinctGenomes, effGenomes: r4(s.effGenomes),
    domGenomeShare: r4(s.domGenomeShare), foundersAlive: s.foundersAlive, effFounders: r4(s.effFounders),
    consensusSize: s.consensusSize, meanDistFromConsensus: r4(s.meanDistFromConsensus), organismsRecorded: s.organismsRecorded}));
csv('population-series.csv', series);
summary.series = series;

const variants = [
    {key: 'popOnly', file: 'phase-genomes.popOnly.json', title: 'Population-only boundaries (population family support ≥ 0.5)'},
    {key: 'popStrong', file: 'phase-genomes.popStrong.json', title: 'Strong population boundaries (population family support = 1)'},
    {key: 'default', file: 'phase-genomes.json', title: 'Tool default (corroborated: ≥ 2 evidence families, incl. genetic)'},
];
summary.variants = {};
for (const v of variants) {
    const j = JSON.parse(fs.readFileSync(path.join(dir, v.file), 'utf8'));
    const phases = j.units.filter(u => u.kind === 'phase');
    const dom = (u, t) => { const d = (u.dominance || []).find(x => x.t === t); return d ? r4(d.largestShare) : null; };
    const phaseRows = phases.map(u => ({phase: u.id, label: u.label, firstTick: u.span ? u.span[0] : null, lastTick: u.span ? u.span[1] : null,
        sampleTicks: (u.ticks || []).join(' '), organismSamples: u.N, uniqueGenomes: u.unique, meanRules: r4(u.meanRules),
        piFine: r4(u.piFine), piPresence: r4(u.piPresence), alleleRichness: u.alleleRichness, fixedAlleles: u.fixedAlleles,
        largestCluster_t4: dom(u, 4), largestCluster_t8: dom(u, 8), largestCluster_t16: dom(u, 16), largestCluster_t32: dom(u, 32),
        clusters_t8: u.clusters ? u.clusters.clusters : null, founders: u.lineage ? u.lineage.founders : null,
        effFounders: u.lineage ? r4(u.lineage.effFounders) : null, meanGeneration: u.lineage ? r4(u.lineage.meanGeneration) : null,
        functionalDiversity: u.activity ? r4(u.activity.functionalDiversity) : null}));
    const cons = j.pairs.filter(p => p.why === 'consecutive phases').map(p => {
        const set = (p.rules && p.rules.sets || []).find(s => s.theta === 0.5) || {};
        const f = p.clusters && p.clusters.summary || {};
        return {from: p.a, to: p.b, betweenFine: r4(p.compare.betweenFine), netDivergence: r4(p.compare.netFine),
            differentiation: r4(p.compare.differentiation), geneticSimilarity: r4(p.compare.geneticSimilarity),
            profileSimilarity: r4(p.compare.profileSimilarity), functionalSimilarity: r4(p.compare.functionalSimilarity),
            coreShared_theta50: set.shared, coreLost_theta50: set.lost, coreGained_theta50: set.gained, coreJaccard_theta50: r4(set.jaccard),
            topGained: (p.rules.gained || []).slice(0, 3).map(g => `${g.rule} (${Math.round(g.fa * 100)}→${Math.round(g.fb * 100)}%)`).join('; '),
            topLost: (p.rules.lost || []).slice(0, 3).map(g => `${g.rule} (${Math.round(g.fa * 100)}→${Math.round(g.fb * 100)}%)`).join('; '),
            clustersPersisted: f.persisted, clustersSplit: f.split, clustersMerged: f.merged, clustersDispersed: f.dispersed,
            clustersDisappeared: f.disappeared, clustersNewInB: f.newInB, unmatchedShareOfB: r4(f.unmatchedShareOfB)};
    });
    const wvb = j.withinVsBetween;
    const bounds = j.boundaries.boundaries.map(b => ({tick: b.tick, tier: b.tier, families: (b.families || []).join(' '),
        population: r4(b.support ? b.support.population : b.population), operational: r4(b.support ? b.support.operational : b.operational),
        genetic: r4(b.support ? b.support.genetic : b.genetic)}));
    const timing = j.transitions.map(t => ({boundary: t.tick, order: t.timing && t.timing.order,
        diversityBefore: t.diversity && r4(t.diversity.before), diversityAfter: t.diversity && r4(t.diversity.after),
        diversityReading: t.diversity && t.diversity.reading}));
    const trends = ['increasing', 'decreasing'].flatMap(k => (j.ruleTrends[k] || []).map(r => ({direction: k, rule: r.rule, condition: r.c, output: r.o,
        first: r4(r.first), last: r4(r.last), rho: r4(r.rho), byPhase: r.values.map(x => r4(x)).join(' ')})));
    const fl = j.founderLineages;
    const founderPairs = (fl.pairs || []).map(p => ({a: p.a, b: p.b, trend: p.trend || p.reading, first: r4(p.first), last: r4(p.last)}));
    summary.variants[v.key] = {title: v.title, chosen: j.boundaries.chosen.map(b => b.tick != null ? b.tick : b),
        withinVsBetween: {excess: r4(wvb.excess), nullMean: r4(wvb.nullExcess.mean), nullSd: r4(wvb.nullExcess.sd),
            reps: wvb.nullExcess.reps, p: r4(wvb.p), byLag: wvb.byLag},
        phases: phaseRows, consecutive: cons, timing, trends, boundaries: bounds,
        founderPairsSummary: founderPairs.length ? founderPairs : null, peakRssMB: j.software.peakRssMB, seconds: j.software.seconds,
        answers: j.answers.map(a => ({q: a.q, a: a.a, caveat: a.caveat}))};
    if (v.key === 'popOnly') {
        // Sample-level genome composition (exact, from genome snapshots) for the time-series figure.
        const c = j.composition;
        summary.composition = c.tick.map((t, i) => ({tick: t, N: c.N[i], piFine: r4(c.piFine[i]), meanRules: r4(c.meanRules[i]),
            alleleRichness: c.alleleRichness[i], turnover: r4(c.turnover[i]), netDivFromFinal: r4(c.netDivFromFinal[i]),
            effGenomes: r4(c.effGenomes[i]), uniqueGenomes: c.uniqueGenomes[i], topGenomeShare: r4(c.topGenomeShare[i])}));
        csv('genome-composition-series.csv', summary.composition);
        summary.familySupport = bounds;
        summary.founderLineages = {founders: fl.founders, note: fl.note, pairs: (fl.pairs || []).slice(0, 40)};
        summary.functionalSeries = j.seriesFull.tick.map((t, i) => ({tick: t, functionalDiversity: r4(j.seriesFull.functionalDiversity[i]),
            realizedBehaviours: r4(j.seriesFull.realizedBehaviours[i]), coverageMean: r4(j.seriesFull.coverageMean[i])}));
        csv('functional-series.csv', summary.functionalSeries);
    }
    csv(`phases-${v.key}.csv`, phaseRows);
    csv(`consecutive-phases-${v.key}.csv`, cons);
    csv(`boundary-timing-${v.key}.csv`, timing);
    if (trends.length) csv(`rule-trends-${v.key}.csv`, trends);
    csv(`within-vs-across-by-lag-${v.key}.csv`, wvb.byLag.map(b => ({lag_samples: b.lag, within: r4(b.within), across: r4(b.across), nWithin: b.nWithin, nAcross: b.nAcross})));
}
csv('boundary-evidence.csv', summary.familySupport);
csv('phase-test-summary.csv', Object.entries(summary.variants).map(([k, v]) => ({variant: k, definition: v.title,
    boundaries: v.chosen.join(' '), phases: v.phases.length, excess: v.withinVsBetween.excess, nullMean: v.withinVsBetween.nullMean,
    nullSd: v.withinVsBetween.nullSd, placements: v.withinVsBetween.reps, p: v.withinVsBetween.p})));

// FGEA bundle: change points and rule-activity headline (from fgea.js analyze --prepared).
const B = JSON.parse(fs.readFileSync(path.join(dir, 'fgea-bundle.json'), 'utf8'));
summary.fgea = {available: B.available || null, keys: Object.keys(B)};
fs.writeFileSync(path.join(out, 'summary.json'), JSON.stringify(summary));
console.log('wrote', out, Object.keys(summary));
console.log('fgea keys', Object.keys(B).join(', '));
