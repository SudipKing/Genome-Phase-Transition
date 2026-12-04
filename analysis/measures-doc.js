// Prints the FGEA measurement registry (FGEA.MEASURES in fgea-core.js) as Markdown tables,
// one table per kind, so the documentation cannot drift from the code.
//
//   node analysis/measures-doc.js            # print to stdout
//   node analysis/measures-doc.js --write    # replace the block between the markers in analysis/FGEA.md
//
// Markers: <!-- measures:start --> ... <!-- measures:end -->

const fs = require('fs');
const path = require('path');
const FGEA = require('./fgea-core.js');

const KINDS = [
    ['observed', 'counted directly by the simulation or read from exported state'],
    ['derived', 'arithmetic on observed counts (ratios, sums over windows)'],
    ['association', 'compares groups of organisms; not evidence that a rule causes anything'],
    ['inferred', 'reconstructed from the family tree (depends on complete genealogy)'],
    ['statistical', 'a model-based detection (change points, trends, nulls)'],
    ['experimental', 'difference between intervention and control simulations'],
];

const cell = s => {
    const t = String(s || '').replace(/\r?\n/g, ' ').replace(/\|/g, '\\|').trim();
    return t || '—';
};

function render() {
    const lines = [];
    lines.push(`Generated from \`FGEA.MEASURES\` (${FGEA.VERSION}) by \`node analysis/measures-doc.js\`. Do not edit by hand; run \`node analysis/measures-doc.js --write\` after changing the registry.`);
    lines.push('');
    const known = new Set(KINDS.map(k => k[0]));
    const extra = [...new Set(FGEA.MEASURES.map(m => m.kind).filter(k => !known.has(k)))].map(k => [k, '']);
    for (const [kind, desc] of KINDS.concat(extra)) {
        const ms = FGEA.MEASURES.filter(m => m.kind === kind);
        if (!ms.length) continue;
        lines.push(`#### ${kind[0].toUpperCase() + kind.slice(1)}` + (desc ? ` — ${desc}` : ''));
        lines.push('');
        lines.push('| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |');
        lines.push('|---|---|---|---|---|---|');
        for (const m of ms) {
            lines.push(`| **${cell(m.label)}** (\`${m.id}\`) | ${cell(m.what)} | ${cell(m.how)} | ${cell(m.requires)} | ${cell(m.assumptions)} | ${cell(m.cannot)} |`);
        }
        lines.push('');
    }
    return lines.join('\n');
}

const START = '<!-- measures:start -->', END = '<!-- measures:end -->';

if (require.main === module) {
    const md = render();
    if (process.argv.includes('--write')) {
        const file = path.join(__dirname, 'FGEA.md');
        const doc = fs.readFileSync(file, 'utf8');
        const a = doc.indexOf(START), b = doc.indexOf(END);
        if (a < 0 || b < a) { console.error(file + ' has no ' + START + ' … ' + END + ' block'); process.exit(1); }
        const eol = doc.includes('\r\n') ? '\r\n' : '\n';
        const next = doc.slice(0, a + START.length) + eol + md.replace(/\n/g, eol) + eol + doc.slice(b);
        fs.writeFileSync(file, next);
        console.error(`updated ${file} (${FGEA.MEASURES.length} measures)`);
    } else process.stdout.write(md + '\n');
}

module.exports = {render};
