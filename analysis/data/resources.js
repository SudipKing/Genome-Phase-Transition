// Resource limits, progress reporting and the one-heavy-job-at-a-time lock.
//
// Settings come from (later wins): DEFAULTS, analysis/data/config.json (optional),
// environment (FGEA_CHUNK, FGEA_MEMORY_MB, FGEA_CACHE_MB, FGEA_WORK), then command-line flags
// (--chunk, --memory, --cache, --work). Nothing here raises Node's heap limit: the point is to
// stay well under it.

const fs = require('fs');
const os = require('os');
const path = require('path');

const DEFAULTS = {
    chunk: 200000,        // organisms per chunk
    memoryMB: 768,        // target for heap + typed arrays (process.memoryUsage heapUsed + arrayBuffers)
    cacheMB: 64,          // block cache for random reads of prepared stores (parents' genomes, generations)
    progressEveryMs: 1000,
    work: null,           // where prepared data goes; default <runDir>/prepared or <file>.prepared
};

function loadConfig(args = {}) {
    const cfg = Object.assign({}, DEFAULTS);
    const file = path.join(__dirname, 'config.json');
    if (fs.existsSync(file)) Object.assign(cfg, JSON.parse(fs.readFileSync(file, 'utf8')));
    const env = process.env;
    if (env.FGEA_CHUNK) cfg.chunk = parseInt(env.FGEA_CHUNK);
    if (env.FGEA_MEMORY_MB) cfg.memoryMB = parseInt(env.FGEA_MEMORY_MB);
    if (env.FGEA_CACHE_MB) cfg.cacheMB = parseInt(env.FGEA_CACHE_MB);
    if (env.FGEA_WORK) cfg.work = env.FGEA_WORK;
    if (args.chunk) cfg.chunk = parseInt(args.chunk);
    if (args.memory) cfg.memoryMB = parseInt(args.memory);
    if (args.cache) cfg.cacheMB = parseInt(args.cache);
    if (args.work) cfg.work = args.work;
    if (!(cfg.chunk >= 1)) throw new Error('chunk must be a positive number of records');
    if (!(cfg.memoryMB >= 64)) throw new Error('memory target must be at least 64 MB');
    if (cfg.cacheMB * 2 > cfg.memoryMB) throw new Error(`cache (${cfg.cacheMB} MB) must be under half the memory target (${cfg.memoryMB} MB)`);
    return cfg;
}

class MemoryBudgetError extends Error {
    constructor(msg) { super(msg); this.name = 'MemoryBudgetError'; }
}

const MB = 1024 * 1024;
function memorySnapshot() {
    const m = process.memoryUsage();
    return {rssMB: m.rss / MB, heapMB: m.heapUsed / MB, buffersMB: (m.arrayBuffers || 0) / MB, usedMB: (m.heapUsed + (m.arrayBuffers || 0)) / MB};
}

// Tracks work done, prints a throttled progress line to stderr, and enforces the memory target.
class Monitor {
    constructor(cfg, {quiet = false, stream = process.stderr} = {}) {
        this.cfg = cfg; this.quiet = quiet; this.stream = stream;
        this.t0 = Date.now(); this.stage = ''; this.done = 0; this.total = 0; this.last = 0;
        this.peakUsedMB = 0; this.peakRssMB = 0; this.stages = [];
    }
    begin(stage, total, unit = 'records') {
        this.end();
        this.stage = stage; this.total = total; this.unit = unit; this.done = 0; this.stageT0 = Date.now(); this.last = 0;
        this.stagePeak = 0;
    }
    advance(k) { this.done += k; this.check(); this.print(false); }
    check() {
        const m = memorySnapshot();
        if (m.usedMB > this.peakUsedMB) this.peakUsedMB = m.usedMB;
        if (m.rssMB > this.peakRssMB) this.peakRssMB = m.rssMB;
        if (m.usedMB > (this.stagePeak || 0)) this.stagePeak = m.usedMB;
        if (m.usedMB > this.cfg.memoryMB) {
            if (global.gc) { global.gc(); const m2 = memorySnapshot(); if (m2.usedMB <= this.cfg.memoryMB) return m2; }
            throw new MemoryBudgetError(`memory in use ${m.usedMB.toFixed(0)} MB exceeds the target of ${this.cfg.memoryMB} MB during "${this.stage}". ` +
                `Completed chunks are saved; rerun with a smaller --chunk (now ${this.cfg.chunk}) or --cache (now ${this.cfg.cacheMB} MB) to continue.`);
        }
        return m;
    }
    print(force) {
        if (this.quiet) return;
        const now = Date.now();
        if (!force && now - this.last < this.cfg.progressEveryMs) return;
        this.last = now;
        const m = memorySnapshot(), el = (now - this.stageT0) / 1000;
        const pct = this.total ? (100 * this.done / this.total).toFixed(1) + '%' : '';
        const rate = el > 0 ? this.done / el : 0, eta = rate > 0 && this.total ? (this.total - this.done) / rate : null;
        this.stream.write(`  [${this.stage}] ${this.done.toLocaleString()}${this.total ? '/' + this.total.toLocaleString() : ''} ${this.unit} ${pct}` +
            ` · ${el.toFixed(1)} s` + (eta !== null ? ` (ETA ${eta.toFixed(0)} s)` : '') +
            ` · mem ${m.usedMB.toFixed(0)}/${this.cfg.memoryMB} MB (rss ${m.rssMB.toFixed(0)} MB)\n`);
    }
    end() {
        if (this.stage) {
            this.print(true);
            this.stages.push({stage: this.stage, records: this.done, seconds: (Date.now() - this.stageT0) / 1000, peakUsedMB: +(this.stagePeak || 0).toFixed(1)});
        }
        this.stage = '';
    }
    summary() { this.end(); return {seconds: (Date.now() - this.t0) / 1000, peakUsedMB: +this.peakUsedMB.toFixed(1), peakRssMB: +this.peakRssMB.toFixed(1), stages: this.stages}; }
}

// Turns allocation failures into a MemoryBudgetError with advice instead of a crash trace.
function isAllocationFailure(e) {
    return e && (e instanceof RangeError && /allocation failed|Invalid typed array length|Array buffer|Invalid array length/i.test(e.message) || e.code === 'ERR_MEMORY_ALLOCATION_FAILED');
}

// One resource-intensive job per machine at a time (default). The lock records the pid; a lock
// left by a process that no longer exists is taken over.
const LOCK = path.join(os.tmpdir(), 'fgea-heavy-job.lock');
function pidAlive(pid) { try { process.kill(pid, 0); return true; } catch (e) { return e.code === 'EPERM'; } }
function acquireHeavyLock(label, {allowConcurrent = false} = {}) {
    if (allowConcurrent) return () => {};
    if (fs.existsSync(LOCK)) {
        let held = null; try { held = JSON.parse(fs.readFileSync(LOCK, 'utf8')); } catch (e) { /* unreadable: treat as stale */ }
        if (held && held.pid !== process.pid && pidAlive(held.pid))
            throw new Error(`another resource-intensive job is running (pid ${held.pid}: ${held.label}, since ${held.since}). ` +
                'Wait for it to finish, or pass --allowConcurrent if you are sure there is enough memory.');
    }
    fs.writeFileSync(LOCK, JSON.stringify({pid: process.pid, label, since: new Date().toISOString()}));
    let released = false;
    const release = () => { if (released) return; released = true; try { const h = JSON.parse(fs.readFileSync(LOCK, 'utf8')); if (h.pid === process.pid) fs.unlinkSync(LOCK); } catch (e) { /* already gone */ } };
    process.once('exit', release);
    return release;
}

module.exports = {DEFAULTS, loadConfig, Monitor, MemoryBudgetError, memorySnapshot, isAllocationFailure, acquireHeavyLock, LOCK};
