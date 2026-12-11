# Memory-bounded processing: architecture

The analysis tools used to load a run's whole history (the `.hxlg` lineage + genomes file) into memory and then build several more arrays of the same length. Their memory therefore grew with the length of the run. This layer processes the history in chunks, keeps the results on disk, resumes after interruptions, and lets analysis code read prepared data instead of the raw history.

## 1. Audit (before this change)

Peak resident memory was measured with `node -r maxrss.js …` on a 6 000-tick run: 915 k organisms, 30 MB `.hxlg`.

| operation | peak RSS | what holds the memory |
|---|---|---|
| `OrganismLog.parse` (every genealogy tool) | 91 MB | the whole file plus typed-array views of it |
| `fgea.js analyze` | 202 MB | the parse above, then `evolutionFromLog`'s per-organism arrays (value, origin and four origin statistics, ≈ 25 B per organism), with activity, profiles and snapshots each read whole |
| `cluster-lineage.js` | 293 MB | parse plus per-organism genomes |
| `lineage-report.js` | 120 MB | parse |
| `genome-clusters.js` | 131 MB | snapshots read whole |
| `run.js --lineageGenomes` | 192 MB | in-simulation organism log |
| `run.js --genealogy` | 752 MB | the JSON genealogy is built as one string |

All of these grow linearly with the number of organisms. The 214 MB f1 run (6.4 M organisms) needs about 1.5–2 GB for each analysis, and a 510 MB export needs 3.5 GB or more. Several of these running at once (three analyses plus experiment workers) used up the 7.4 GB machine. Raising Node's heap limit (`--max-old-space-size`) only delayed the crash.

## 2. Layout

```
analysis/data/resources.js    settings, progress + memory monitor, MemoryBudgetError, one-heavy-job lock
analysis/data/streams.js      HxlgReader (chunked positional reads), readJsonlStream, RecordStore (fixed-width records + LRU)
analysis/data/job.js          Job: resumable chunked stages with fingerprints, saved accumulators, reuse
analysis/data/genome-store.js packed per-organism genomes (2 bits per condition for n ≤ 3)
analysis/data/dataset.js      openDataset(): read API over a prepared dataset
analysis/prepare.js           builds the prepared dataset (the processing layer)
analysis/test-prepare.js      tests (small run made on the fly)
```

### Data layers

`node analysis/prepare.js <runDir | file.hxlg>` writes `<runDir>/prepared/` (or `<file>.prepared/`):

| layer | files | contents |
|---|---|---|
| original | none (referenced) | `manifest.json` records the source `.hxlg` and `samples.json` with size, mtime and sha256; `openDataset` refuses a source that has changed |
| organisms | `organisms/generation.i32` | generation of every organism id. `parent`, `founder`, `birth` and `death` are read from the original in chunks, never copied. Edges, organisms alive at export, founders and the maximum generation are in the manifest |
| genomes | `genomes/genomes.bin` | every organism's full genome, packed: 63 B per organism for n = 3 (252 conditions × 2 bits) |
| aggregates | `aggregates/inheritance.json`, `carriers.i32`, `carrier-out.i32` | per condition and window: transmissions, unchanged, output changed, lost, gained. Also carriers alive at export (by output), and carriers per condition and output at each sample tick (the tick reconstruction) |
| origins | `aggregates/origins.json` | allele-origin columns per condition (origins, persistence, allele age, spread, convergence), a history for every rule (condition + output), emergence events per window (novel / independent / within lineage), and persistence and depth distributions. Definitions: FGEA.md, "Rule origins and persistence" |
| analysis outputs | (unchanged) | `fgea.js analyze --prepared` reads the layers above and writes the usual bundle |

The aggregates and origins use the same definitions as `FGEA.evolutionFromLog`, and the tests check they are equal number for number. "Alive at tick T" means `birth < T` and (`death < 0` or `death ≥ T`), the same convention used everywhere else.

### Processing: chunks, checkpoints, resume

- **Chunks.** Organisms are processed in id order, `--chunk` at a time (default 200 000). Parents always precede children, so a parent is either in the current chunk or already on disk. Parents already on disk are read through an LRU block cache bounded by `--cache` MB.
- **Checkpoints.** After every chunk, a stage writes its accumulator (typed arrays) and `state/<stage>.json` (records done, stage key). A stage whose running state is an object, rather than typed arrays, gives `snapshot(acc)` and `restore(saved)`. The origins stage uses them to save its `GenealogyStream` state: the organisms alive at the current birth (genome and origin of every allele), the open origins and the per-rule and per-lineage counts. That is 10–20 MB, whatever the run length. Each write goes to a temporary file that is then renamed, so a crash at any moment leaves a consistent state. Output files are append-only and are truncated back to the last saved chunk on resume.
- **Resume.** Rerunning the same command continues each stage after its last saved chunk. Results do not depend on the chunk size, so a run may even resume with a different `--chunk`.
- **Reuse.** A finished stage is skipped while its key is unchanged. The key is a hash of the stage version, the settings that affect results (window, export tick, sample ticks, packing), the sha256 of its inputs and the keys of the stages it depends on. Chunk, memory and cache settings are deliberately not part of the key. A finished stage whose files are missing or have the wrong size is recomputed. A changed setting recomputes only the stages that depend on it.
- **Progress.** A line on stderr about once a second shows stage, records done/total, %, elapsed time, ETA, and memory in use against the target (with RSS). Each stage's time and peak memory go into `manifest.json` under `measured`.

### Resource limits

| setting | flag | env | default |
|---|---|---|---|
| organisms per chunk | `--chunk` | `FGEA_CHUNK` | 200 000 |
| memory target (heap + typed arrays) | `--memory` MB | `FGEA_MEMORY_MB` | 768 |
| random-read cache | `--cache` MB | `FGEA_CACHE_MB` | 64 (must be under half the target) |
| prepared data location | `--work` DIR | `FGEA_WORK` | `<runDir>/prepared` |

Defaults can also be set in `analysis/data/config.json`, for example `{"chunk": 100000, "memoryMB": 512}`. Later sources win in this order: defaults, config.json, environment, flags.

- **Memory target.** After each chunk, the memory in use is compared with the target. If it is over, a `MemoryBudgetError` stops the job. Completed chunks are kept, and the message says which setting to lower. Allocation failures are caught and reported the same way (exit code 3) instead of crashing.
- **One heavy job at a time.** `prepare.js`, `fgea.js analyze`, `experiment.js` and `replay.js` take a lock file (`<tmp>/fgea-heavy-job.lock`, holding the process id). A second heavy job refuses to start until the first ends, unless `--allowConcurrent` is given. A lock left by a process that died is taken over.
- **Experiments run one simulation at a time** (`--parallel` now defaults to 1).
- **`fgea.js analyze` guard.** Before parsing a genealogy whole, it estimates the memory needed (about 7 × the `.hxlg` size, measured). If that exceeds the target, it stops and prints the `prepare.js` and `--prepared` commands to use instead; `--inMemory` overrides this.
- **Cache size.** The caches (genome blocks, column blocks) have fixed maximum sizes, and nothing keeps one entry per organism in memory.
- Node's heap limit is not raised anywhere.

## 3. Writing an analysis module on prepared data

```js
const {openDataset} = require('./data/dataset.js');
const ds = openDataset('runs/f1/prepared');           // checks the source has not changed
const {organisms, ncond, n, exportTick} = ds.dims;

// Stream organism columns (parent, founder, birth, death, generation) in chunks.
for (const c of ds.organisms({chunk: 100000})) {
    for (let i = 0; i < c.count; i++) { /* c.birth[i], c.generation[i], … ; id = c.start + i */ }
}
// Scan genomes sequentially (fast) …
const g = new Int8Array(ncond);
for (let s = 0; s < organisms; s += 100000) {
    const r = ds.genomeRange(s, Math.min(100000, organisms - s));
    for (let i = 0; i < Math.min(100000, organisms - s); i++) { r.decode(i, g); /* g[c] = output or -1 */ }
}
// … or fetch single genomes and column values by id (bounded caches).
ds.genome(12345); ds.value('founder', 12345);
for (const ids of ds.aliveAt(30000)) { /* organisms alive at tick 30000, a chunk at a time */ }
ds.inheritance(); ds.reconstruction(); ds.origins();   // small aggregate files (origins: null if not prepared)
ds.close();
```

Rules for new modules:

- Never call `OrganismLog.parse` on a whole file, and never allocate one entry per organism in memory. Arrays sized by the alive population, the condition count or the number of windows or samples are fine.
- A new per-organism or per-window quantity that is expensive to compute becomes a new stage in `prepare.js`. Give it its own `version`, `params`, `deps`, `init`/`runChunk`/`finish` and a `check`, so it gets resume and reuse for free.
- Accumulators must give the same result whatever the chunk boundaries are: count and sum, rather than averaging per chunk. Add the module to the chunk-size test in `test-prepare.js`.
- Call `monitor.advance` (done by `Job`) or `monitor.check()` inside long loops of your own.

## 4. Tests

`node analysis/test-prepare.js` makes a small run (1 200 ticks, 66 k organisms) and checks the following. It takes about 15 s.

- The prepared aggregates, generations, genomes and alive sets equal `FGEA.evolutionFromLog`, `generations`, `genomeOf` and `aliveAt`.
- Output files are byte-identical for chunk sizes 997, 50 000 and one chunk.
- A run stopped on purpose (`FGEA_FAIL_AFTER_CHUNKS=k`), in the first stage, the aggregates stage or the origins stage, resumes after its last chunk (also with another chunk size) and ends byte-identical.
- Finished stages are reused. Deleting an output or changing `--windowTicks` recomputes only what depends on it.
- `fgea.js analyze --prepared` gives the same bundle as the in-memory path on every field both compute. That covers inheritance, series, reconstruction, allele origins, rule histories and emergence events, founder divergence, functional comparison with lineage distances, activity and phases.
- The memory budget, the lock, the readers (including multi-member gzip) and genome packing for 2-, 4- and 8-bit codes work.

`node analysis/test-origins.js` checks rule origins, emergence classes, rule histories, persistence and depth on an 11-organism genealogy worked out by hand. It also checks that the results do not depend on chunk size, on a checkpoint and restore after any chunk, or on reading genomes instead of deltas. `node analysis/test-fgea.js` (25 checks) and `node analysis/test-hxlg-upload.js` still pass.

## 5. Measurements

Measured on Windows, Node 24, 8 logical CPUs, 7.4 GB RAM. Each job was run alone.

| dataset | path | time | peak RSS | memory in use (heap + buffers) |
|---|---|---|---|---|
| 915 k organisms (30 MB .hxlg) | `fgea.js analyze` in memory | 9.5 s | 198 MB | – |
| | `prepare.js` (chunk 100 k) | 3.4 s | 93 MB | 49 MB |
| | `fgea.js analyze --prepared` | 1.1 s | 139 MB* | – |
| 5.67 M organisms (189 MB export, tick 35 400) | `evolutionFromLog` in memory (old path, genealogy only) | 42.8 s | 825 MB | – |
| | `prepare.js` defaults (chunk 200 k, cache 64 MB) | 17.4 s | 205 MB | 152 MB |
| | `prepare.js --chunk 50000 --cache 16` | 17.0 s | 131 MB | 81 MB |
| | resumed after a forced stop, with chunk 300 k | 18.8 s | 180 MB | 130 MB |
| | rerun with nothing changed (all stages reused) | 0.1 s | 43 MB | – |

\* Most of this is the activity, profile and snapshot files, which `fgea.js` still reads whole. They are small per run (see section 6).

- **Memory of the prepared path.** It depends on the chunk and cache settings, not on how long the run is. The in-memory path grows linearly, at about 7 × the file size.
- **Results.** On the 5.67 M-organism file, all three prepared versions are byte-identical. They match the in-memory pass on every inheritance count, rate, window series, carrier count and the full tick reconstruction (35 sample ticks), and on 2 000 sampled genomes.
- **Disk.** The prepared data takes 363 MB (genomes 63 B and generation 4 B per organism) next to the 189 MB source.

### Browser uploads of `.hxlg` (no disk, no prepared dataset)

The analyzer page cannot write a prepared dataset, and it does not need one.

- **Why the live population is enough.** Organism ids are in birth order, and a parent is always alive when its child is born. This was checked on the exports: a parent always died at least one tick after its child's birth. So `FGEA.GenealogyStream` keeps a genome only while its organism can still have children, plus the organisms alive at export, and frees each one at its death tick.
- **Memory.** It therefore depends on the living population, not on the length of the history.
- **Reading.** `FGEA.readHxlgBlob` reads 100 000 organisms at a time with `Blob.slice`, which works on a `File` in the browser and on `fs.openAsBlob` in Node.
- **Checks.** It validates the format against `organismlog.js`: marker, version, each section's type, length and bounds, rule codes and birth order.

With allele origins and rule histories, which the reader now computes by default (Node: time, peak heap plus buffers, RSS):

| export | organisms | genomes / origins held at most | time, peak heap + buffers, RSS |
|---|---|---|---|
| tick 5 500 (27 MB) | 841 865 | 2 454 / 117 210 | 6.5 s, 46 MB, 100 MB |
| tick 35 400 (189 MB) | 5 666 973 | 2 784 / 128 902 | 46.6 s, 62 MB, 138 MB |
| tick 113 750 (510 MB) | 15 540 413 | 6 014 / 130 352 | 125.6 s, 80 MB, 146 MB |

In the browser page, the 5 500 export reads in about 9.4 s. Before origins were added, the same reads took 1.7 s, 9.8 s and 25.2 s in Node.

For all three files, the bundle equals `fgea.js analyze file.hxlg --prepared` on every field, including the allele-origin columns, rule histories and emergence events.

### Origins stage of `prepare.js`

Only the origins stage ran; the earlier stages were reused. Defaults: chunk 200 000, cache 64 MB.

| export | organisms | time | memory in use (peak) | peak RSS | organisms / origins held at most |
|---|---|---|---|---|---|
| tick 5 500 (27 MB) | 841 865 | 8.8 s | 75 MB | 133 MB | 2 454 / 117 210 |
| tick 35 400 (189 MB) | 5 666 973 | 65.6 s | 80 MB | 137 MB | 2 784 / 128 902 |
| tick 113 750 (510 MB) | 15 540 413 | 158 s | 102 MB | 173 MB | 6 006 / 130 247 |

- **Results.**
  - The 35 400 file matches `evolutionFromLog` on all 4 536 origin fields. The in-memory pass took 53 s at 779 MB RSS.
  - On the 5 500 file, a run stopped after 3 chunks of 123 457 and resumed with chunks of 99 991 gives a byte-identical `origins.json`. Its checkpoint is 18.6 MB.
- **Memory.** It follows the living population and the open origins, not the history. Origins are closed in sweeps when their pool fills, so up to about 130 000 are held.
- **Time.** About 10 µs per organism, roughly 3× the inheritance-only pass. Each carrier of each rule updates one record of its origin (carriers ever, last death, deepest generation), which is what the persistence and depth definitions need. Peak lineage counts are diagnostics: they are sampled per chunk, so they differ between the page and `prepare.js`.

### Phase-capture stage (`phase-genomes.js`)

Stage `phase-capture` (version 2) streams the genealogy once and copies the living population at each capture tick,
with organism, founder, parent, generation and ancestor-at-earlier-capture ids. It is keyed by the capture ticks,
resumes after an interruption and uses the prepared `genomes.bin` when present. Living organisms sit in a slot
pool (`CheckpointCapture`) that is released at death, so memory follows the living population and the number of
capture ticks. On f1 (6.4 M organisms, 18 capture ticks) the whole analysis took 47 s with a peak RSS of 610 MB and
at most 2 940 living organisms held. Details: [PHASE-GENOMES.md](PHASE-GENOMES.md).

## 6. Not yet moved to the prepared path

These still use whole-file loading. Each is a candidate for a new stage when it is needed:

- **Small per-run inputs.** `activity.jsonl.gz`, `profiles.jsonl.gz` and `genome-snapshots.jsonl.gz` are read whole by `fgea.js`. They grow with the number of samples, not organisms, and are a few MB per run. `readJsonlStream` is ready for when they need to be streamed.
- **Other genealogy tools.** `cluster-lineage.js`, `lineage-report.js` and `genome-clusters.js` still parse whole files and do not have the guard.
- **`run.js --genealogy`.** The JSON genealogy is built in memory. Prefer `--lineageGenomes` (binary) for long runs.
