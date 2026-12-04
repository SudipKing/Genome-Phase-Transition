// Embeds the analysis core into the browser page so the page never drifts from the core.
//
//   node analysis/build-analyzer.js
//
// Replaces the contents of <script id="fgea-core">…</script> in functional-analyzer.html with
// analysis/fgea-core.js, byte for byte: the opening tag, a newline, the file content, then </script>.
// The page is opened from disk (file://), so it cannot load the core as a separate file.

const fs = require('fs');
const path = require('path');

const root = path.join(__dirname, '..');
const pagePath = path.join(root, 'functional-analyzer.html');
const corePath = path.join(__dirname, 'fgea-core.js');

const core = fs.readFileSync(corePath, 'utf8');
if (/<\/script/i.test(core)) throw new Error('fgea-core.js contains "</script", which would end the embedding <script> block early');
const page = fs.readFileSync(pagePath, 'utf8');
const re = /<script id="fgea-core">\n[\s\S]*?<\/script>/;
const matches = page.match(new RegExp(re.source, 'g')) || [];
if (matches.length !== 1) throw new Error(`expected exactly one <script id="fgea-core"> block followed by a newline in ${pagePath}, found ${matches.length}`);
const out = page.replace(re, () => '<script id="fgea-core">\n' + core + '</script>');
// Verify the embedded copy reads back identical.
const back = out.match(/<script id="fgea-core">\n([\s\S]*?)<\/script>/)[1];
if (back !== core) throw new Error('embedded copy does not match analysis/fgea-core.js');
if (out !== page) fs.writeFileSync(pagePath, out);
console.error(`${out === page ? 'unchanged' : 'updated'}: ${path.relative(process.cwd(), pagePath)} (fgea-core.js ${core.length} chars embedded)`);
