// ─── Rule instrumentation ─────────────────────────────────────────────────────
// Optional, read-only measurement of what rules actually do. HexCA.update() calls
// these hooks only when `hexca.instr` is set. The hooks never call Math.random, never
// write simulation state (colours, genomes, counters, MTF, fired flags, ids) and never
// change the update order, so an instrumented run is bit-for-bit the same simulation
// as an uninstrumented one with the same seed (checked by analysis/test-fgea.js).
//
// Simulation facts these measurements rely on (hexca.js, HexCA.update):
//  • Every living cell is processed once per tick. It ENCOUNTERS exactly one condition
//    (own colour + neighbour colour counts; with history rules also its previous colour).
//  • If its genome has a rule for that condition the rule is EXECUTED: the cell's next
//    colour becomes the rule's output. If it has no rule the cell dies (rule death).
//    So for a carrier, encountering a condition always executes the rule; activation per
//    opportunity is 1 by construction. What varies is how often carriers meet the
//    condition and what fraction of all encounters were met by carriers.
//  • An execution whose output differs from the current colour is a TRANSITION and earns
//    energy = the output's depth in the cell's move-to-front colour list. Self-loops earn 0.
//  • When accumulated energy crosses a multiple of k·genomeSize, the cell is QUEUED to
//    reproduce. The execution that crossed the threshold is the "trigger"; the energy that
//    got it there came from many executions (see `energy`).
//  • After its rule executes, a living cell may die at random (pDeath), independent of rules.
//  • Queued reproductions run after all cells are processed, in random order. A queued
//    parent that died this tick is skipped; otherwise it searches empty cells within its
//    depth and fails if none. On success the child copies the parent's genome with
//    mutation (point reassignment, use-dependent atrophy, positive insertion).
//
// Counters are summed over a reporting window and returned by flush(). Per-organism
// lifetime outcomes are added when the organism dies (completed lifetimes only).
//
// Also kept (record.ext, see flush): executions by the executing organism's generation
// (founders = 0, child = parent + 1; unknown for organisms alive at a mid-run attach), the
// share of its genome an organism executed during its completed life, and outcome counts of
// carriers stratified by lifespan, so executed-vs-not comparisons can be made between
// organisms that lived about as long.

class RuleInstrumentation {
    constructor(hexca, opts) {
        opts = opts || {};
        this.hexca = hexca;
        const ncond = this.ncond = hexca.ncond;
        const n = this.n = hexca.n;
        const N = this.N = hexca.N;
        this.attachTick = hexca.tick;
        this.windowStart = hexca.tick;

        // Per-condition window counters (Float64 so long windows cannot overflow).
        this.fields = RuleInstrumentation.CONDITION_FIELDS;
        this.w = {};
        for (const f of this.fields) this.w[f] = new Float64Array(ncond);
        this.output = new Float64Array(ncond * n);        // executions by output colour
        this.scalars = {};
        for (const f of RuleInstrumentation.SCALAR_FIELDS) this.scalars[f] = 0;

        // Live carrier counts, kept exact by births and deaths.
        this.carriers = new Int32Array(ncond);
        this.carrierOut = new Int32Array(ncond * n);

        // Per-cell state (belongs to the organism in the cell; reset on birth).
        this.cellExp = new Int32Array(N * ncond);   // lifetime encounters per condition
        this.expWin = new Uint8Array(N * ncond);    // encountered in this window
        this.actWin = new Uint8Array(N * ncond);    // executed in this window
        this.offspring = new Int32Array(N);
        this.lastCond = new Int16Array(N).fill(-1); // condition executed last tick
        this.trigCond = new Int16Array(N).fill(-1); // condition whose execution queued reproduction this tick
        this.censored = new Uint8Array(N);          // alive at attach after tick 0: earlier history unknown
        this.gen = new Int32Array(N);               // generation of the organism (-1 unknown)

        // Executions by generation bin (bin = floor(generation / genBin)), sparse per window.
        this.genBin = Math.max(1, opts.genBin | 0 || 10);
        this.genRows = [];                          // bin → Float64Array(ncond), allocated on demand
        // Completed lifetimes: share of the carried rules executed (deciles; last bin = all executed).
        this.usedHist = new Float64Array(11);
        // Lifespan strata for outcome comparisons: bin b = lifespans in [edges[b-1], edges[b]).
        this.lifeEdges = (opts.lifeEdges || [10, 30, 100, 300, 1000, 3000]).slice();
        this.nLife = this.lifeEdges.length + 1;
        // strat[((b * ncond) + c) * 6 + j]: j = 0 executed n, 1 executed reproduced, 2 executed offspring,
        //                                       3 carried-not-executed n, 4 … reproduced, 5 … offspring.
        this.strat = new Float64Array(this.nLife * ncond * 6);

        const {color, genomes} = hexca;
        for (let i = 0; i < N; i++) {
            if (color[i] === -1) continue;
            if (this.attachTick > 0) { this.censored[i] = 1; this.gen[i] = -1; }
            this._addCarrier(i, genomes, 1);
        }
    }

    _addCarrier(i, genomes, sign) {
        const ncond = this.ncond, n = this.n, base = i * ncond;
        for (let c = 0; c < ncond; c++) {
            const g = genomes[base + c];
            if (g !== -1) { this.carriers[c] += sign; this.carrierOut[c * n + g] += sign; }
        }
    }

    // Genomes were edited outside update() (e.g. an ablation experiment).
    recount() {
        this.carriers.fill(0); this.carrierOut.fill(0);
        const {color, genomes} = this.hexca;
        for (let i = 0; i < this.N; i++) if (color[i] !== -1) this._addCarrier(i, genomes, 1);
    }

    // A living cell met condition c; `rule` is its genome's output there (-1 = none).
    encounter(i, c, rule) {
        const w = this.w, k = i * this.ncond + c;
        w.exposure[c]++;
        const first = this.cellExp[k] === 0;
        this.cellExp[k]++;
        if (this.expWin[k] === 0) { this.expWin[k] = 1; w.distinctExposed[c]++; }
        const lc = this.lastCond[i];
        if (lc >= 0) {
            w.followed[lc]++;
            if (rule === -1) w.ruleDeathNext[lc]++;
        }
        if (rule === -1) { w.fatal[c]++; this.lastCond[i] = -1; return; }
        w.activation[c]++;
        if (first) w.newActivators[c]++;
        const g = this.gen[i];
        if (g >= 0) {
            w.execGenSum[c] += g;
            const b = (g / this.genBin) | 0;
            let row = this.genRows[b];
            if (row === undefined) row = this.genRows[b] = new Float64Array(this.ncond);
            row[c]++;
        } else this.scalars.execGenUnknown++;
        this.output[c * this.n + rule]++;
        if (this.actWin[k] === 0) { this.actWin[k] = 1; w.distinctActivators[c]++; }
        this.lastCond[i] = c;
    }

    // The execution just recorded changed the colour and earned `energy`.
    transition(i, c, energy) {
        this.w.transition[c]++;
        this.w.energy[c] += energy;
        this.scalars.transitions++;
        this.scalars.energy += energy;
    }

    // The execution just recorded crossed the reproduction threshold.
    queued(i, c) {
        this.w.trigger[c]++;
        this.trigCond[i] = c;
        this.scalars.reproQueued++;
    }

    randomDeath(i) {
        const c = this.lastCond[i];
        if (c >= 0) this.w.randomDeathAfter[c]++;
    }

    // outcome: 0 parent died this tick, 1 no empty cell in reach, 2 offspring placed, 3 target taken
    reproOutcome(i, outcome) {
        const c = this.trigCond[i];
        this.trigCond[i] = -1;
        const s = this.scalars;
        if (outcome === 2) { s.reproSuccess++; if (c >= 0) this.w.trigSuccess[c]++; }
        else if (outcome === 1) { s.reproNoSpace++; if (c >= 0) this.w.trigNoSpace[c]++; }
        else if (outcome === 0) { s.reproParentDied++; if (c >= 0) this.w.trigParentDied[c]++; }
        else s.reproTargetTaken++;
    }

    // One condition of a newborn's genome. mech: 0 copied, 1 point reassignment,
    // 2 atrophy (locally unfired, globally encountered), 3 atrophy (globally absent), 4 positive insertion.
    // parent: the parent's cell (its firedSelf still describes the parent's own life).
    inherit(c, parentVal, childVal, mech, parent) {
        const w = this.w;
        if (mech === 1) w.pointEvents[c]++;
        if (parentVal !== -1) {
            w.transmissions[c]++;
            const pf = parent !== undefined && this.hexca.firedSelf[parent * this.ncond + c] !== 0;
            if (pf) w.transFired[c]++;
            if (childVal === parentVal) { w.unchanged[c]++; if (pf) w.unchangedFired[c]++; }
            else if (childVal === -1) {
                if (mech === 1) w.lostPoint[c]++;
                else if (mech === 2) w.lostAtrophyLocal[c]++;
                else w.lostAtrophyGlobal[c]++;
            } else w.outputChanged[c]++;
        } else if (childVal !== -1) {
            if (mech === 4) w.gainedPositive[c]++;
            else w.gainedPoint[c]++;
        }
    }

    // Offspring placed in cell `child`, parent in cell `parent`; the child's genome is final.
    born(child, parent) {
        const ncond = this.ncond, base = child * ncond;
        this.offspring[parent]++;
        this.offspring[child] = 0;
        this.cellExp.fill(0, base, base + ncond);
        this.expWin.fill(0, base, base + ncond);
        this.actWin.fill(0, base, base + ncond);
        this.lastCond[child] = -1;
        this.trigCond[child] = -1;
        this.censored[child] = 0;
        this.gen[child] = this.gen[parent] >= 0 ? this.gen[parent] + 1 : -1;
        this._addCarrier(child, this.hexca.genomes, 1);
        this.scalars.births++;
    }

    // Called before the cell is cleared. cause: 0 rule death, 1 random death.
    died(i, cause) {
        const hexca = this.hexca, ncond = this.ncond, base = i * ncond;
        const genomes = hexca.genomes, fired = hexca.firedSelf;
        this._addCarrier(i, genomes, -1);
        const s = this.scalars;
        if (cause === 0) s.ruleDeaths++; else s.randomDeaths++;
        if (this.censored[i]) { s.censoredDeaths++; return; }
        const life = hexca.tick - hexca.birthTick[i];
        const off = this.offspring[i], rep = off > 0 ? 1 : 0;
        s.deaths++; s.offspringOfDead += off; s.reproducedDead += rep; s.lifespanDead += life;
        const w = this.w, edges = this.lifeEdges;
        let lb = 0; while (lb < edges.length && life >= edges[lb]) lb++;
        const st = this.strat, sb = lb * ncond * 6;
        let carried = 0, used = 0;
        for (let c = 0; c < ncond; c++) {
            const has = genomes[base + c] !== -1, f = fired[base + c] !== 0;
            if (has) {
                w.carriedDeaths[c]++; w.carriedOffspring[c] += off; w.carriedReproduced[c] += rep; w.carriedLifespan[c] += life;
                carried++;
                const q = sb + c * 6 + (f ? 0 : 3);
                st[q]++; st[q + 1] += rep; st[q + 2] += off;
            }
            if (f) {
                w.firedDeaths[c]++; w.firedOffspring[c] += off; w.firedReproduced[c] += rep; w.firedLifespan[c] += life;
                if (has) used++;
            }
        }
        s.usedRulesDead += used; s.genomeSizeDead += carried;
        if (carried > 0) this.usedHist[Math.min(10, Math.floor(10 * used / carried))]++;
        else s.emptyGenomeDead++;
    }

    endTick(liveCount) {
        const ct = this.w.carrierTicks, car = this.carriers;
        for (let c = 0; c < this.ncond; c++) ct[c] += car[c];
        this.scalars.ticks++;
        this.scalars.liveTicks += liveCount;
    }

    // Returns this window's counters (plain arrays) and starts a new window.
    flush() {
        const rec = {tickStart: this.windowStart, tickEnd: this.hexca.tick, liveEnd: this.hexca.currentStats.liveCount,
            fields: {}, scalars: Object.assign({}, this.scalars)};
        for (const f of this.fields) { rec.fields[f] = Array.from(this.w[f]); this.w[f].fill(0); }
        rec.output = Array.from(this.output); this.output.fill(0);
        rec.carriers = Array.from(this.carriers);
        rec.carrierOut = Array.from(this.carrierOut);
        for (const f in this.scalars) this.scalars[f] = 0;
        const gen = [];
        for (let b = 0; b < this.genRows.length; b++) {
            const row = this.genRows[b]; if (row === undefined) continue;
            const pairs = []; for (let c = 0; c < this.ncond; c++) if (row[c]) pairs.push(c, row[c]);
            gen.push([b, pairs]);
        }
        // strat is sparse: [index, value, index, value, …] over the dense layout described in the constructor.
        const strat = []; for (let q = 0; q < this.strat.length; q++) if (this.strat[q]) strat.push(q, this.strat[q]);
        rec.ext = {genBin: this.genBin, gen, usedHist: Array.from(this.usedHist), lifeEdges: this.lifeEdges.slice(), strat};
        this.genRows = []; this.usedHist.fill(0); this.strat.fill(0);
        this.expWin.fill(0); this.actWin.fill(0);
        this.windowStart = this.hexca.tick;
        return rec;
    }

    // Complete counter state, for resumable replays (analysis/replay.js): typed arrays plus
    // plain JSON under meta. restore() puts it back into an instance attached to the same grid.
    state() {
        const st = {meta: {windowStart: this.windowStart, attachTick: this.attachTick, scalars: Object.assign({}, this.scalars),
            genBin: this.genBin, lifeEdges: this.lifeEdges.slice(), fields: this.fields.slice()}};
        for (const f of this.fields) st['w.' + f] = this.w[f];
        for (const k of RuleInstrumentation.STATE_ARRAYS) st[k] = this[k];
        const bins = [], rows = [];
        this.genRows.forEach((row, b) => { if (row !== undefined) { bins.push(b); rows.push(row); } });
        st.genBins = Int32Array.from(bins);
        st.genData = new Float64Array(rows.length * this.ncond);
        rows.forEach((row, j) => st.genData.set(row, j * this.ncond));
        return st;
    }
    restore(st) {
        const m = st.meta;
        if (m.genBin !== this.genBin || JSON.stringify(m.lifeEdges) !== JSON.stringify(this.lifeEdges)) throw new Error('instrumentation state was saved with other settings');
        this.windowStart = m.windowStart; this.attachTick = m.attachTick;
        Object.assign(this.scalars, m.scalars);
        for (const f of this.fields) this.w[f].set(st['w.' + f]);
        for (const k of RuleInstrumentation.STATE_ARRAYS) this[k].set(st[k]);
        this.genRows = [];
        for (let j = 0; j < st.genBins.length; j++) this.genRows[st.genBins[j]] = Float64Array.from(st.genData.subarray(j * this.ncond, (j + 1) * this.ncond));
    }

    // Lifetime encounter profile of every living organism: [cell, [c, count, c, count, ...]].
    // For a living organism every encounter executed a rule (a missing rule would have killed it).
    profiles() {
        const {color} = this.hexca, ncond = this.ncond, out = [];
        for (let i = 0; i < this.N; i++) {
            if (color[i] === -1) continue;
            const base = i * ncond, pairs = [];
            for (let c = 0; c < ncond; c++) { const v = this.cellExp[base + c]; if (v) pairs.push(c, v); }
            out.push([i, pairs, this.offspring[i], this.censored[i]]);
        }
        return out;
    }
}

RuleInstrumentation.CONDITION_FIELDS = [
    'exposure', 'activation', 'fatal', 'transition', 'energy', 'distinctExposed', 'distinctActivators',
    'trigger', 'trigSuccess', 'trigNoSpace', 'trigParentDied', 'randomDeathAfter', 'followed', 'ruleDeathNext',
    'carrierTicks',
    'transmissions', 'unchanged', 'outputChanged', 'lostPoint', 'lostAtrophyLocal', 'lostAtrophyGlobal',
    'gainedPoint', 'gainedPositive', 'pointEvents',
    'carriedDeaths', 'carriedOffspring', 'carriedReproduced', 'carriedLifespan',
    'firedDeaths', 'firedOffspring', 'firedReproduced', 'firedLifespan',
    'newActivators', 'execGenSum', 'transFired', 'unchangedFired',
];
RuleInstrumentation.SCALAR_FIELDS = [
    'ticks', 'liveTicks', 'births', 'ruleDeaths', 'randomDeaths', 'deaths', 'censoredDeaths',
    'offspringOfDead', 'reproducedDead', 'lifespanDead', 'transitions', 'energy',
    'reproQueued', 'reproSuccess', 'reproNoSpace', 'reproParentDied', 'reproTargetTaken',
    'execGenUnknown', 'usedRulesDead', 'genomeSizeDead', 'emptyGenomeDead',
];

RuleInstrumentation.STATE_ARRAYS = ['output', 'carriers', 'carrierOut', 'cellExp', 'expWin', 'actWin', 'offspring',
    'lastCond', 'trigCond', 'censored', 'gen', 'usedHist', 'strat'];

if (typeof module !== 'undefined') module.exports = RuleInstrumentation;
