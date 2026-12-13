// Draws the p11 figures (SVG) from report/summary.json, which holds only numbers copied from the
// existing tools' outputs (see extract-p11.js). Writes report/fig-*.svg and report/figures.html.
const fs = require('fs');
const path = require('path');
const out = path.join(path.resolve(process.argv[2] || path.join(__dirname, 'p11')), 'report');
const S = JSON.parse(fs.readFileSync(path.join(out, 'summary.json'), 'utf8'));

const C = {text: '#191919', text2: '#666666', grid: '#e6e6e6', axis: '#bdbdbd', surface: '#ffffff',
    R: '#ec4647', G: '#008a17', B: '#257de0', neutral: '#4d4d4d', s1: '#257de0', s2: '#f47230', s3: '#00b894',
    seq: ['#f4f8fe', '#cce3fd', '#9dc8f7', '#6aabf1', '#338ced', '#2370cd', '#1757ac', '#0e3d7e']};
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
const fmt = (v, d = 2) => v == null ? 'n/a' : (Math.abs(v) >= 1000 ? Math.round(v).toLocaleString('en-US') : (+v).toFixed(d));

function niceTicks(lo, hi, n = 5) {
    const span = hi - lo || 1, step0 = span / n, mag = 10 ** Math.floor(Math.log10(step0));
    const step = [1, 2, 2.5, 5, 10].map(m => m * mag).find(s => span / s <= n) || 10 * mag;
    const t = []; for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) t.push(+v.toFixed(10));
    return t;
}
const popBounds = S.familySupport.filter(b => b.population >= 0.5).map(b => ({tick: b.tick, strong: b.population >= 1}));

// Line chart. series: [{name, color, points:[[x,y]], dash}], opts: {title, ylab, xlab, w, h, ymin, ymax, bounds, yfmt}
function lineChart(series, o) {
    const w = o.w || 760, h = o.h || 300, m = {l: 58, r: 120, t: 34, b: 44};
    const xs = series.flatMap(s => s.points.map(p => p[0])), ys = series.flatMap(s => s.points.map(p => p[1])).filter(v => v != null);
    const x0 = o.xmin ?? Math.min(...xs), x1 = o.xmax ?? Math.max(...xs);
    let y0 = o.ymin ?? Math.min(0, ...ys), y1 = o.ymax ?? Math.max(...ys) * 1.05;
    const X = x => m.l + (x - x0) / (x1 - x0) * (w - m.l - m.r), Y = y => h - m.b - (y - y0) / (y1 - y0) * (h - m.t - m.b);
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="system-ui,Segoe UI,Arial,sans-serif" role="img" aria-label="${esc(o.title)}">`;
    s += `<rect width="${w}" height="${h}" fill="${C.surface}"/><text x="${m.l}" y="20" font-size="14" font-weight="600" fill="${C.text}">${esc(o.title)}</text>`;
    for (const t of niceTicks(y0, y1)) s += `<line x1="${m.l}" x2="${w - m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="${C.grid}"/><text x="${m.l - 6}" y="${Y(t) + 4}" font-size="11" text-anchor="end" fill="${C.text2}">${o.yfmt ? o.yfmt(t) : t}</text>`;
    for (const t of niceTicks(x0, x1, 8)) s += `<text x="${X(t)}" y="${h - m.b + 16}" font-size="11" text-anchor="middle" fill="${C.text2}">${o.xfmt ? o.xfmt(t) : t / 1000 + 'k'}</text>`;
    s += `<line x1="${m.l}" x2="${w - m.r}" y1="${h - m.b}" y2="${h - m.b}" stroke="${C.axis}"/>`;
    s += `<text x="${(m.l + w - m.r) / 2}" y="${h - 8}" font-size="11" text-anchor="middle" fill="${C.text2}">${esc(o.xlab || 'tick')}</text>`;
    s += `<text transform="translate(14 ${(m.t + h - m.b) / 2}) rotate(-90)" font-size="11" text-anchor="middle" fill="${C.text2}">${esc(o.ylab || '')}</text>`;
    for (const b of (o.bounds || [])) s += `<line x1="${X(b.tick)}" x2="${X(b.tick)}" y1="${m.t}" y2="${h - m.b}" stroke="#8c8c8c" stroke-width="1" ${b.strong ? '' : 'stroke-dasharray="4 3"'}><title>boundary ${b.tick}${b.strong ? ' (population support 1)' : ' (population support 0.5–0.75)'}</title></line>`;
    const ends = [];
    for (const se of series) {
        const pts = se.points.filter(p => p[1] != null);
        s += `<polyline fill="none" stroke="${se.color}" stroke-width="2" ${se.dash ? 'stroke-dasharray="6 4"' : ''} stroke-linejoin="round" points="${pts.map(p => X(p[0]).toFixed(1) + ',' + Y(p[1]).toFixed(1)).join(' ')}"/>`;
        for (const p of pts) s += `<circle cx="${X(p[0]).toFixed(1)}" cy="${Y(p[1]).toFixed(1)}" r="6" fill="transparent"><title>${esc(se.name)} · tick ${p[0]}: ${fmt(p[1], 3)}</title></circle>`;
        const last = pts[pts.length - 1]; ends.push({y: Y(last[1]), name: se.name, color: se.color, x: X(last[0])});
    }
    ends.sort((a, b) => a.y - b.y);
    for (let i = 1; i < ends.length; i++) if (ends[i].y - ends[i - 1].y < 13) ends[i].y = ends[i - 1].y + 13;
    for (const e of ends) s += `<circle cx="${e.x + 8}" cy="${e.y}" r="4" fill="${e.color}"/><text x="${e.x + 16}" y="${e.y + 4}" font-size="11" fill="${C.text}">${esc(e.name)}</text>`;
    return s + '</svg>';
}

// Horizontal-category dot/bar chart over phases.
function barChart(cats, vals, o) {
    const w = o.w || 760, h = o.h || 260, m = {l: 58, r: 20, t: 34, b: 50};
    const y1 = o.ymax ?? Math.max(...vals) * 1.1, y0 = 0;
    const bw = (w - m.l - m.r) / cats.length;
    const Y = y => h - m.b - (y - y0) / (y1 - y0) * (h - m.t - m.b);
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="system-ui,Segoe UI,Arial,sans-serif" role="img" aria-label="${esc(o.title)}">`;
    s += `<rect width="${w}" height="${h}" fill="${C.surface}"/><text x="${m.l}" y="20" font-size="14" font-weight="600" fill="${C.text}">${esc(o.title)}</text>`;
    for (const t of niceTicks(y0, y1)) s += `<line x1="${m.l}" x2="${w - m.r}" y1="${Y(t)}" y2="${Y(t)}" stroke="${C.grid}"/><text x="${m.l - 6}" y="${Y(t) + 4}" font-size="11" text-anchor="end" fill="${C.text2}">${t}</text>`;
    cats.forEach((c, i) => {
        const x = m.l + i * bw + bw * 0.2, bwid = bw * 0.6, v = vals[i];
        s += `<path d="M${x},${Y(0)} V${Y(v) + 4} q0,-4 4,-4 h${bwid - 8} q4,0 4,4 V${Y(0)} Z" fill="${o.color || C.s1}"><title>${esc(c)}: ${fmt(v, 3)}</title></path>`;
        s += `<text x="${x + bwid / 2}" y="${Y(v) - 5}" font-size="10" text-anchor="middle" fill="${C.text}">${fmt(v, o.dp ?? 3)}</text>`;
        s += `<text x="${x + bwid / 2}" y="${h - m.b + 15}" font-size="10" text-anchor="middle" fill="${C.text2}">${esc(c)}</text>`;
    });
    s += `<line x1="${m.l}" x2="${w - m.r}" y1="${Y(0)}" y2="${Y(0)}" stroke="${C.axis}"/>`;
    s += `<text transform="translate(14 ${(m.t + h - m.b) / 2}) rotate(-90)" font-size="11" text-anchor="middle" fill="${C.text2}">${esc(o.ylab || '')}</text>`;
    if (o.xlab) s += `<text x="${(m.l + w - m.r) / 2}" y="${h - 8}" font-size="11" text-anchor="middle" fill="${C.text2}">${esc(o.xlab)}</text>`;
    return s + '</svg>';
}

// Excess vs null for each phase definition: dot = observed, bar = null mean ± 2 sd.
function nullChart(rows) {
    const w = 760, h = 230, m = {l: 300, r: 40, t: 34, b: 40};
    const lo = Math.min(...rows.map(r => r.nullMean - 2 * r.nullSd)) - 0.5, hi = Math.max(...rows.map(r => Math.max(r.excess, r.nullMean + 2 * r.nullSd))) + 0.5;
    const X = x => m.l + (x - lo) / (hi - lo) * (w - m.l - m.r);
    const rowH = (h - m.t - m.b) / rows.length;
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="system-ui,Segoe UI,Arial,sans-serif" role="img" aria-label="excess vs null">`;
    s += `<rect width="${w}" height="${h}" fill="${C.surface}"/><text x="12" y="20" font-size="14" font-weight="600" fill="${C.text}">Lag-matched excess divergence across boundaries vs random boundary placements</text>`;
    for (const t of niceTicks(lo, hi, 8)) s += `<line x1="${X(t)}" x2="${X(t)}" y1="${m.t}" y2="${h - m.b}" stroke="${t === 0 ? C.axis : C.grid}"/><text x="${X(t)}" y="${h - m.b + 15}" font-size="11" text-anchor="middle" fill="${C.text2}">${t}</text>`;
    s += `<text x="${(m.l + w - m.r) / 2}" y="${h - 6}" font-size="11" text-anchor="middle" fill="${C.text2}">excess net divergence (conditions); gray bar = null mean ± 2 sd</text>`;
    rows.forEach((r, i) => {
        const y = m.t + rowH * (i + 0.5);
        s += `<text x="12" y="${y - 2}" font-size="11" fill="${C.text}">${esc(r.label)}</text><text x="12" y="${y + 12}" font-size="10" fill="${C.text2}">${r.phases} phases · p = ${fmt(r.p, 3)} (${r.reps} placements)</text>`;
        s += `<rect x="${X(r.nullMean - 2 * r.nullSd)}" y="${y - 5}" width="${X(r.nullMean + 2 * r.nullSd) - X(r.nullMean - 2 * r.nullSd)}" height="10" rx="4" fill="#d9d9d9"><title>null ${fmt(r.nullMean, 2)} ± ${fmt(r.nullSd, 2)}</title></rect>`;
        s += `<line x1="${X(r.nullMean)}" x2="${X(r.nullMean)}" y1="${y - 8}" y2="${y + 8}" stroke="${C.text2}" stroke-width="2"/>`;
        s += `<circle cx="${X(r.excess)}" cy="${y}" r="6" fill="${C.s2}" stroke="${C.surface}" stroke-width="2"><title>observed excess ${fmt(r.excess, 2)}</title></circle><text x="${X(r.excess)}" y="${y - 10}" font-size="11" text-anchor="middle" fill="${C.text}">${fmt(r.excess, 2)}</text>`;
    });
    return s + '</svg>';
}

// Heatmap: alleles (rows) × phases (columns), share of the phase carrying the allele.
function heatmap(trends, phases) {
    const cw = 52, rh = 24, m = {l: 240, t: 50, r: 20, b: 50};
    const w = m.l + cw * phases.length + m.r, h = m.t + rh * trends.length + m.b;
    const col = v => C.seq[Math.min(C.seq.length - 1, Math.floor(v * C.seq.length))];
    let s = `<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 ${w} ${h}" width="${w}" height="${h}" font-family="system-ui,Segoe UI,Arial,sans-serif" role="img" aria-label="rule trends heatmap">`;
    s += `<rect width="${w}" height="${h}" fill="${C.surface}"/><text x="12" y="20" font-size="14" font-weight="600" fill="${C.text}">Alleles with steady trends: share of each phase carrying them</text>`;
    phases.forEach((p, j) => s += `<text x="${m.l + cw * j + cw / 2}" y="${m.t - 8}" font-size="11" text-anchor="middle" fill="${C.text2}">${p}</text>`);
    trends.forEach((t, i) => {
        const vals = t.byPhase.split(' ').map(Number);
        s += `<text x="${m.l - 8}" y="${m.t + rh * i + rh / 2 + 4}" font-size="11" text-anchor="end" fill="${C.text}">${esc(t.rule)} ${t.direction === 'increasing' ? '↑' : '↓'}</text>`;
        vals.forEach((v, j) => {
            s += `<rect x="${m.l + cw * j + 1}" y="${m.t + rh * i + 1}" width="${cw - 2}" height="${rh - 2}" rx="3" fill="${col(v)}"><title>${esc(t.rule)} · ${phases[j]}: ${Math.round(v * 100)}%</title></rect>`;
            s += `<text x="${m.l + cw * j + cw / 2}" y="${m.t + rh * i + rh / 2 + 4}" font-size="10" text-anchor="middle" fill="${v > 0.55 ? '#ffffff' : C.text}">${Math.round(v * 100)}</text>`;
        });
    });
    s += `<text x="${m.l}" y="${h - 18}" font-size="11" fill="${C.text2}">cell = % of the phase's organism-samples carrying the allele (rule label: own colour | neighbour counts → output; · = empty)</text>`;
    return s + '</svg>';
}

const ser = S.series, comp = S.composition, V = S.variants;
const figs = [];
const add = (name, caption, svg) => { fs.writeFileSync(path.join(out, name + '.svg'), svg); figs.push({name, caption, svg}); };

add('fig1-population', 'Grid occupancy and colour composition. Vertical lines: population-only boundaries (solid: all population-dynamics detector configurations agree; dashed: 50–75%).',
    lineChart([
        {name: 'occupancy', color: C.neutral, points: ser.map(s => [s.tick, s.occupancy])},
        {name: 'red share', color: C.R, points: ser.map(s => [s.tick, s.R])},
        {name: 'green share', color: C.G, points: ser.map(s => [s.tick, s.G])},
        {name: 'blue share', color: C.B, points: ser.map(s => [s.tick, s.B])},
    ], {title: 'Population: occupancy and colour shares (seed 11)', ylab: 'fraction', ymin: 0, ymax: 1, bounds: popBounds}));
add('fig2-births-deaths', 'Births and deaths per tick (mean over each 1 000-tick sample). Rule deaths dominate until the grid fills; the run stopped when births and all deaths stayed below 10 per sample-mean for 5 samples.',
    lineChart([
        {name: 'births', color: C.s1, points: ser.map(s => [s.tick, s.birthsPerTick])},
        {name: 'rule deaths', color: C.s2, points: ser.map(s => [s.tick, s.ruleDeathsPerTick]), dash: true},
        {name: 'random deaths', color: C.s3, points: ser.map(s => [s.tick, s.randomDeathsPerTick])},
    ], {title: 'Births and deaths per tick', ylab: 'per tick', ymin: 0, bounds: popBounds}));
add('fig3-diversity', 'Genome diversity at every sample (exact, from genome snapshots): mean pairwise fine distance π and the mean number of rules per genome, both in conditions out of 252.',
    lineChart([
        {name: 'diversity π (fine)', color: C.s1, points: comp.map(c => [c.tick, c.piFine])},
        {name: 'mean rules / genome', color: C.s2, points: comp.map(c => [c.tick, c.meanRules])},
    ], {title: 'Genome diversity and genome size over time', ylab: 'conditions', ymin: 0, bounds: popBounds}));
add('fig4-alleles-founders', 'Number of distinct alleles (condition → output) present in the population. Founder lineages alive drop to 1 by tick 12 000.',
    lineChart([
        {name: 'allele richness', color: C.s1, points: comp.map(c => [c.tick, c.alleleRichness])},
    ], {title: 'Allele richness over time', ylab: 'alleles present', ymin: 0, bounds: popBounds}));
add('fig4b-founders', 'Founder lineages alive (each initial organism founds one lineage).',
    lineChart([
        {name: 'founder lineages alive', color: C.neutral, points: ser.map(s => [s.tick, s.foundersAlive])},
    ], {title: 'Founder lineages alive', ylab: 'lineages', ymin: 0, bounds: popBounds}));
const P = V.popOnly.phases, PC = V.popOnly.consecutive;
add('fig5-phase-diversity', 'Within-phase diversity π for the 11 population-only phases (organism-samples pooled from up to 3 sample ticks per phase).',
    barChart(P.map(p => p.phase), P.map(p => p.piFine), {title: 'Within-phase genome diversity π (population-only phases)', ylab: 'π fine (conditions)', dp: 1}));
add('fig6-differentiation', 'Differentiation between consecutive phases = net divergence / between-phase distance (FST-like). 0 = no genetic structure separating the phases.',
    barChart(PC.map(c => c.from + '→' + c.to), PC.map(c => c.differentiation), {title: 'Differentiation between consecutive population-only phases', ylab: 'differentiation', color: C.s2}));
add('fig7-lag', 'Mean net divergence between sample pairs at the same lag, split by whether a population-only boundary separates them.',
    lineChart([
        {name: 'within a phase', color: C.s1, points: V.popOnly.withinVsBetween.byLag.map(b => [b.lag, b.within])},
        {name: 'across a boundary', color: C.s2, points: V.popOnly.withinVsBetween.byLag.map(b => [b.lag, b.across])},
    ], {title: 'Within-phase vs across-boundary divergence at matched lags', ylab: 'net divergence (conditions)', xlab: 'lag (samples of 1 000 ticks)', xfmt: t => t, ymin: 0}));
add('fig8-null', 'Observed lag-matched excess (dot) against the same number of boundaries placed at random sample positions (bar: mean ± 2 sd). None of the three phase definitions is distinguishable from random placement at the 5% level.',
    nullChart(['popOnly', 'popStrong', 'default'].map(k => ({label: V[k].title, phases: V[k].phases.length, ...V[k].withinVsBetween}))));
add('fig9-clusters', 'Largest genome cluster share per phase at presence thresholds t = 8, 16 and 32 (representative clustering, as in genome-clusters.js).',
    lineChart([
        {name: 't = 8', color: C.seq[3], points: P.map((p, i) => [i + 1, p.largestCluster_t8])},
        {name: 't = 16', color: C.seq[5], points: P.map((p, i) => [i + 1, p.largestCluster_t16])},
        {name: 't = 32', color: C.seq[7], points: P.map((p, i) => [i + 1, p.largestCluster_t32])},
    ], {title: 'Largest cluster share by phase', ylab: 'share of phase', xlab: 'phase (P1–P11)', xfmt: t => 'P' + t, ymin: 0, ymax: 1}));
add('fig10-rule-trends', 'Alleles whose share rises or falls steadily across the population-only phases (Spearman |ρ| ≥ 0.8 and change ≥ 20 pp; FGEA phase-genomes rule trends).',
    heatmap(V.popOnly.trends, P.map(p => p.phase)));

let html = `<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>p11 figures</title><style>body{font-family:system-ui,Segoe UI,Arial,sans-serif;color:${C.text};max-width:820px;margin:24px auto;padding:0 16px}figure{margin:28px 0}figcaption{color:${C.text2};font-size:13px;margin-top:6px}svg{max-width:100%;height:auto}</style></head><body>`;
html += `<h1>Seed 11 run (p11): figures</h1><p>Every number is read from the outputs of the existing tools (run.js, prepare.js, fgea.js, phase-genomes.js). Hover a point for its value. Tables: the CSV files next to this page.</p>`;
for (const f of figs) html += `<figure>${f.svg}<figcaption><b>${f.name}</b>: ${esc(f.caption)}</figcaption></figure>`;
fs.writeFileSync(path.join(out, 'figures.html'), html + '</body></html>');
console.log('wrote', figs.length, 'figures');
