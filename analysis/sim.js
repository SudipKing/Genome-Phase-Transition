// Headless simulation loader shared by run.js, experiment.js and the tests.
// Loads the repo's real simulation/stat source files into a VM context with a seeded
// mulberry32 RNG (the same generator run.js has always used), so a seed reproduces a run
// exactly. The RNG state can be read and set, which is what makes checkpoints resumable.
//
//   const sim = createSim({seed: 1, params: {...}, instrument: true});
//   sim.step();               // hexca.update() + stats.update(), as run.js does
//   sim.rng.get() / sim.rng.set(state)

const fs = require('fs');
const path = require('path');
const vm = require('vm');

const SIM_FILES = ['params.js', 'util.js', 'graph.js', 'histogram.js', 'views.js', 'rulespace.js', 'stats.js',
    'organismlog.js', 'instrumentation.js', 'hexca.js'];

function createSim({seed = 1, params = {}, repo = path.join(__dirname, '..'), instrument = false, build = true} = {}) {
    const stubCtx = new Proxy({}, {get: () => () => ({width: 0})});
    const blobs = [];
    const sandbox = {
        console, TextEncoder, TextDecoder,
        document: {
            getElementById: () => ({textContent: '', value: '', checked: false}),
            createElement: () => ({getContext: () => stubCtx, click() {}, remove() {}, style: {}}),
            body: {appendChild() {}},
        },
        // Keeps each export's parts as written: strings for JSON, ArrayBuffers for binary.
        Blob: class { constructor(parts) { blobs.push(parts); } },
        URL: {createObjectURL: () => '', revokeObjectURL() {}},
        gameEngine: {ctx: stubCtx},
    };
    vm.createContext(sandbox);
    // Seeded RNG (mulberry32), defined in the same script as the sim so V8 can inline it.
    // State lives in a closure: global vars in a VM context go through a slow interceptor.
    let src = `Math.random = (function () { let s = ${seed >>> 0} ^ 0xA5A5A5A5;
    const f = function () { s = (s + 0x6D2B79F5) | 0;
        let t = Math.imul(s ^ (s >>> 15), 1 | s);
        t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
        return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
    globalThis.__rngGet = () => s; globalThis.__rngSet = v => { s = v | 0; };
    return f; })();\n`;
    src += SIM_FILES.map(f => fs.readFileSync(path.join(repo, f), 'utf8')).join('\n;\n');
    src += `
;Object.assign(PARAMETERS, ${JSON.stringify(params)});
globalThis.__PARAMETERS = PARAMETERS;
globalThis.__make = () => { const h = new HexCA(); const st = new Stats(h); return [h, st]; };
globalThis.__classes = {HexCA, Stats, OrganismLog, RuleInstrumentation};`;
    // One function scope makes the sim's top-level names locals instead of slow VM globals.
    src = `(function () { const Math = globalThis.Math, document = globalThis.document, gameEngine = globalThis.gameEngine;\n${src}\n})();`;
    vm.runInContext(src, sandbox, {filename: 'sim.js'});

    const sim = {
        sandbox, blobs, P: sandbox.__PARAMETERS, classes: sandbox.__classes,
        rng: {get: () => sandbox.__rngGet(), set: v => sandbox.__rngSet(v)},
        hexca: null, stats: null, instr: null,
        step() { this.hexca.update(); this.stats.update(); },
        attachInstrumentation(opts) {
            this.instr = new this.classes.RuleInstrumentation(this.hexca, opts);
            this.hexca.instr = this.instr;
            return this.instr;
        },
    };
    if (build) {
        [sim.hexca, sim.stats] = sandbox.__make();
        if (instrument) sim.attachInstrumentation(typeof instrument === 'object' ? instrument : undefined);
    }
    return sim;
}

module.exports = {createSim, SIM_FILES};
