# Analysis tools

Headless batch runs of the simulation and the phase/genome analysis behind the progress report.

## Run simulations

`run.js` loads the simulation's own source files (`hexca.js`, `stats.js`, `rulespace.js`, ...) into Node with a seeded random number generator, so a seed reproduces a run exactly. Every reporting period (1,000 ticks) it records the existing stats plus distinct-genome counts, the consensus genome (majority output per condition), the rule-frequency matrix, condition encounter rates and surviving founder lineages. It also writes the complete living genome distribution to `genome-snapshots.jsonl`: each row is one sample tick and contains each unique genome once with its organism count.

```
node analysis/run.js --seed 1 --ticks 50000 --out analysis/runs/r1 --historyTicks 0
```

Options:

- `--historyTicks N` keeps genealogy records only for the first N ticks (they grow by ~150 per tick).
- `--genealogy` writes the same family-tree JSON as the in-browser export.
- `--lineageGenomes` writes `lineage-genomes.hxlg`, the same file as the simulator's **Export lineage + genomes** button, for `lineage-explorer.html`.
- `--ticks N` sets the hard run limit (default 50,000).
- `--quietThreshold N` sets the births and total deaths threshold (default 10).
- `--stableSamples N` requires both births and total deaths to remain below the threshold for this many consecutive samples (default 5).
- `genome-snapshots.jsonl.gz` stores the exact genome population distribution at every reporting sample. Each genome is stored once per sample with its population count; it does not store one full genome per organism. Each line is its own gzip member, so the file stays append-only and a partial run is still readable (about 3 MB for a 50,000-tick run instead of about 30 MB). `--plainSnapshots` writes uncompressed `genome-snapshots.jsonl` instead; `readSnapshots(dir)` in `storage/local.js` reads either.
- `--gridEvery T` also writes `grids.json`: the grid's cell colours every T ticks (at least one reporting period) plus the final grid. Each frame is one string with one character per cell (`.` empty, else `R`/`G`/`B`), indexed `col * rows + row` with odd columns shifted half a hex down, as the simulator draws it. Every 1,000 ticks costs about 6 KB per frame. Reading the grid doesn't touch the random number generator, so a seed still reproduces the same run.
- `run.json` records the seed, parameters, stop reason and snapshot filename. It also records `instrumented`, `activityFile`, `profileFile`, `profileEvery`, `checkpoints` (`[{tick, file}]`), `historyTicks` (null if uncapped) and `software` (analysis version and Node version).
- `--params '{"mutationRate":0.02}'` overrides parameters.
- `--instrument` attaches the read-only rule instrumentation (`instrumentation.js`) and writes `activity.jsonl.gz`: one line per reporting sample with per-condition counts of encounters, executions, colour changes, energy, reproduction triggers and their outcomes, deaths, completed-lifetime outcomes and mutation mechanisms. The simulation is unchanged: an instrumented run is bit-identical to a plain run with the same seed.
- `--profileEvery K` (with `--instrument`; default 10, 0 = never) writes `profiles.jsonl.gz` every K samples: each living organism's id, founder, birth tick, offspring, censored flag and lifetime encounter counts per condition. Its genome is given as `genomeIndex`, the row of the same tick's genome snapshot, so genomes are not repeated.
- `--checkpointEvery T` and/or `--checkpointAt t1,t2,…` save `checkpoints/tick-T.hxck`: the complete state (including the random number generator) needed to continue the run exactly, used by `experiment.js`. About 4.7 MB each on the default grid.
- `samples.json` now also has `effFounders`, the effective number of founder lineages (inverse Simpson index of founder shares).

The runner saves `samples.json` every 10 samples and writes genome snapshots incrementally, so partial runs retain their data. A headless run keeps calling `stats.update()` every tick because the stats code draws random numbers (genome sampling in `rulespace.js`); skipping it would change the simulation.

## Functional Genome Evolution Analyzer

Snapshots show which rules organisms carry; the Functional Genome Evolution Analyzer (FGEA) measures which rules
they actually execute, what follows, how rules are gained and lost, and whether phases differ in rule use. It
analyses one run, compares independent runs, and runs rule ablation / add-back experiments from checkpoints. The
full documentation, including how the simulation's update works, the measurement definitions and the
interpretation rules, is in [FGEA.md](./FGEA.md).

```
node analysis/run.js --seed 1 --ticks 40000 --out analysis/runs/f/f1 --instrument --lineageGenomes --checkpointEvery 10000
node analysis/fgea.js analyze analysis/runs/f/f1                 # writes fgea-bundle.json + CSVs in the run dir
node analysis/fgea.js analyze path/to/export.hxlg                 # a browser export (genealogy only)
node analysis/fgea.js compare a/fgea-bundle.json b/fgea-bundle.json --out cross.json
node analysis/experiment.js --checkpoint analysis/runs/f/f1/checkpoints/tick-20000.hxck --rules 12,45 \
     --reps 8 --ticks 20000 --arms control,ablation,addback --addBackAfter 2000 --exactControl \
     --out analysis/experiments/exp1
node analysis/test-fgea.js
```

Open `functional-analyzer.html` (repo root) and load a bundle, cross-run or experiment JSON. It has eight tabs: Rule
Activity, Rule Evolution, Functional Similarity, Phase Transitions, Cross-Run Convergence, Experiments,
Functional Activity and Phase Genomes. The
analysis code is `fgea-core.js`; the page embeds a copy, so run `node analysis/build-analyzer.js` after editing it.
`node analysis/measures-doc.js --write` regenerates the measurement tables in `FGEA.md` from the code.

Old run directories without `--instrument` still analyse (population, phase and, with a `.hxlg`, inheritance
analyses); activation, outcomes and functional similarity need an instrumented run. Their exports cannot provide
execution counts, but a stored run can be re-measured by a **verified replay**, which re-runs its seed with
instrumentation and stops if any sample or genome snapshot differs from the stored run:

```
node analysis/replay.js analysis/runs/c6 --out analysis/runs/c6-replay --activityEvery 500
node analysis/fgea.js analyze analysis/runs/c6-replay
node analysis/test-activity.js
```

Which rules are actually executed, by whom and in which generations, functional diversity, lifespan-matched
outcome associations and stage comparisons are described, with the audit, the c6 results and the limitations, in
[FUNCTIONAL-ACTIVITY.md](./FUNCTIONAL-ACTIVITY.md).

### Phase-resolved genome comparison

Do distinct phases have distinct genome structures? Checkpoints and phases are captured from the genealogy in one
streamed, resumable pass and compared (diversity, genome and rule frequencies, clusters and their fates across
phases, rules gained and lost, transitions, founder lineages, independent runs):

```
node analysis/phase-genomes.js analyze analysis/runs/f/f1          # or: node analysis/fgea.js phases analysis/runs/f/f1
node analysis/phase-genomes.js compare analysis/runs/f/f{1,2,3}/phase-genomes.json --out analysis/runs/f/phase-cross.json
node analysis/test-phase-genomes.js
```

Definitions, options, results on f1–f3 and limitations: [PHASE-GENOMES.md](PHASE-GENOMES.md).
A full-length run analysed with phases taken from population dynamics only (seed 11, 85 000 ticks to its endpoint, 9.2 M
organisms), with tables, figures and limitations: [results/p11/REPORT.md](results/p11/REPORT.md).

### Files the analyzer page opens

The page recognises each file from its first bytes, not its name:

| file | how it is read | what you get |
|---|---|---|
| `fgea-bundle.json` (`fgea-bundle-v1`) | parsed as JSON | everything `fgea.js analyze` computed for the run |
| cross-run JSON (`fgea-cross-run-v1`), `experiment.json` (`fgea-experiment-v1`) | parsed as JSON | cross-run and experiment tabs |
| `phase-genomes.json` (`fgea-phase-genomes-v1`), `phase-cross.json` (`fgea-phase-cross-v1`) | parsed as JSON | tab 8 Phase genomes; results that include populations can be re-analysed in the page |
| `.hxlg` lineage + genomes export (starts with `HXLG`) | binary, read 100 000 organisms at a time with `File.slice`; never decoded as text or JSON | genealogy: inheritance per rule and window, carriers alive, generations, founder divergence, the sample-tick reconstruction, allele origins, persistence, convergence and rule histories; for browser exports (which carry the population series) also the population series and phase transitions |

- **Same result as the batch tool.** For an `.hxlg` the page builds the same bundle as `node analysis/fgea.js analyze file.hxlg --prepared`, using the same code: `FGEA.readHxlgBlob` and `FGEA.GenealogyStream` in `fgea-core.js`.
- **Bounded memory.** The page keeps a genome only while its organism is alive, so memory depends on the population, not on the length of the run. A 510 MB export with 15.5 M organisms, allele origins included, reads in about 2 minutes in Node. At most 6 014 genomes and about 130 000 open origins are held at once, with a peak heap plus buffers of 80 MB.
- **Phases from an `.hxlg`.** Tab 8 can capture checkpoints and phases from a loaded `.hxlg` in a second streamed pass (same result as `phase-genomes.js analyze --source genealogy`; tested).
- **Not computed from an `.hxlg` upload:**
  - activation and functional similarity (need an instrumented run folder).
- **Damaged files.** Truncated, damaged, wrong-version or misnamed files are refused with a message saying what is wrong.
- **Gzip.** Compressed files (`.gz`) are not opened; unzip them first.
- **Tests.** `node analysis/test-hxlg-upload.js [export.hxlg …]` compares the page's reader with the batch tool. It uses a small run made on the fly, plus any exports given (run them one at a time).

### Large runs: prepare first (bounded memory)

```
node analysis/prepare.js analysis/runs/f/f1                       # chunked, resumable; writes f1/prepared/
node analysis/fgea.js analyze analysis/runs/f/f1 --prepared       # reads the prepared layers, not the raw history
node analysis/test-prepare.js                                      # ~30 s, small run made on the fly
node analysis/test-origins.js                                      # rule origins on a hand-checked genealogy
```

`prepare.js` processes the genealogy `--chunk` organisms at a time (default 200 000). It saves progress after every
chunk, resumes where it stopped if interrupted, and reuses finished stages. Its memory depends on `--chunk`/`--cache`,
not on the run's length: about 130–200 MB for a 5.7 M-organism file that needs 825 MB in memory. `fgea.js analyze`
refuses to parse a genealogy larger than the memory target (`--memory`, default 768 MB) and prints these commands
instead. Only one heavy job runs at a time unless `--allowConcurrent` is given. Experiments run one simulation at a
time unless `--parallel K` is given. The `origins` stage adds rule origins, persistence, emergence events and rule
histories (definitions: [FGEA.md](FGEA.md), "Rule origins and persistence"); a dataset prepared before it existed
gets only that stage when `prepare.js` is rerun. Design, measurements and how to write modules on prepared data:
[DATA-ARCHITECTURE.md](DATA-ARCHITECTURE.md).

## Analyze

```
node analysis/analyze.js analysis/runs/r1 analysis/runs/r2 ... > analysis/rd.json
node analysis/symmetry.js analysis/rd.json > analysis/symmetry.json
node analysis/build-report.js analysis/rd.json analysis/findings.json analysis/report.html
```

- `analyze.js` splits each run into phases (which colours are above 8% of living cells, and whether the grid is at least 95% full) and summarizes each phase.
- `symmetry.js` compares final-phase consensus genomes across runs under all six colour relabelings.
- `build-report.js` renders `template.html` with the data and the text in `findings.json`.

### Common endpoints

```
node analysis/endpoints.js analysis/runs/e1 analysis/runs/e2 ... > analysis/runs/endpoints.json
```

`endpoints.js` asks whether independent runs end in the same genetic place, using the actual final genome populations from the snapshots rather than one consensus genome. Each population becomes a rule profile (per condition, the share of organisms with no rule or each output colour). Two profiles are compared by total-variation distance per condition, weighted by how much either population uses that condition, so similarity is 1 for identical populations. Every pair is scored raw and under all colour relabelings (the permutation moves the condition's own colour, its neighbour counts and the output together). It also reports each run's endpoint box (colours above 8%, most common first), how symmetric the endpoint is (`survivorSwap`: similarity to itself with its two main colours swapped), exact genomes shared between runs, average-linkage clusters (`--cluster`, default 0.75), when each run came within 0.9 of its final population, and the rules most runs share once every endpoint is relabeled so its dominant colour is R. A readable summary goes to stderr.

### Genome clusters

```
node analysis/clusters.js analysis/runs/c1 analysis/runs/c2 ... > analysis/runs/clusters.json
```

`clusters.js` is the cluster analysis on individual genomes, with no lineage data. From each run's final snapshot (or `--tick T`) it draws `--sample` organisms at random (default 300, weighted by genome counts, seeded with `--seed`), relabels each run so its surviving colours take the first labels (R, G) and extinct colours the rest (`colours.js`), and measures Hamming distance over all 252 conditions. Surviving colours often hold nearly equal shares, so instead of ranking them by share it tries every order of a run's survivors and keeps the one whose rule profile is closest to the other runs' (`--noAlign` ranks by share instead). k-medoids clusters the pooled genomes for k = 2..`--kmax` and keeps the k with the best silhouette. It reports each run's main cluster, each cluster's medoid genome and the runs it draws from, the rules that define a cluster (carried by at least 80% of it and at most 30% of the rest), and the mean distance between runs (raw and relabeled; the diagonal is the spread within a run). It also lists the core rules: those carried by at least half the organisms in all but at most one run.

`colours.js` holds the colour relabeling shared by `endpoints.js` and `clusters.js`.

### Figure

```
node analysis/endpoint-figure.js analysis/runs/endpoints.json analysis/runs/clusters.json analysis/runs/figure.html
```

Writes one self-contained HTML page from the two analyses: each run's final colours beside its genetic clusters, every pair's similarity raw vs relabeled (split by whether the runs kept the same surviving colours), the run-by-run distance heatmap, the core rulebook and each cluster's defining rules.

### Coarse genome clusters with a threshold slider

```
node analysis/genome-clusters.js analysis/runs/c1 analysis/runs/c2 ... > analysis/runs/genome-clusters.json
node analysis/test-genome-clusters.js
```

Open `genome-cluster-explorer.html` (repo root) and load the JSON. It also opens a `.hxlg` from the simulator's
**Export lineage + genomes** button directly: it rebuilds the genomes of the organisms alive at export and clusters
them in the browser (one checkpoint, the export tick; same numbers as the CLI on those genomes).

`genome-clusters.js` clusters **every** surviving organism (no sampling) by **rule presence only**. Each genome
becomes 252 bits (rule present or absent; output colour ignored). Two genomes differ by the number of
conditions where one has a rule and the other doesn't. Organisms are first grouped into unique presence
patterns with counts. The minimum spanning tree over those patterns is built once, so the clusters at any
threshold *t* come from removing the tree's edges longer than *t*: connected components, i.e. single
linkage, where links chain. A 6,000-organism endpoint takes about 5 to 20 s, mostly for the representative summaries at each of the `--thresholds` (fewer thresholds is faster).

Options: `--tick T[,T…]` analyzes other checkpoints (default: the final snapshot); `--every N` analyzes every
N ticks plus the final snapshot; `--ticks all` analyzes every snapshot; `--thresholds 0,1,2,…` sets the
thresholds summarized in the JSON and report; `--slim` writes a report-only file without per-genome data.

The stderr report gives, per checkpoint: survivors, unique genomes, unique presence patterns, the distribution
of distances to each organism's nearest other pattern, the merge curve (clusters, largest share and
clusters ≥ 1% at each *t*), and the top clusters at each threshold under two methods:

- **Connected (chains):** genomes within *t* are linked, and links chain. This shows how clusters merge as *t*
  rises. "Max dist. to rep." larger than *t* means members were joined through chains.
- **Representative (no chaining):** patterns, most common first, join the first representative within *t*.
  Every member is then within *t* of its representative.

The explorer adds a slider for *t*, the population distribution, a cluster table, and a genome view per
cluster. The genome view shows each of the 252 conditions as a cell, with opacity = share of the cluster
carrying the rule, colour = most common output, and an underline on rules in the representative genome. It
also lists the rules most of the cluster carries.

When the explorer opens a `.hxlg`, the cluster table gains three lineage columns from the file's family tree:
**Founders** (how many starting organisms the members descend from), **Common ancestor** (how many ticks before
the export the members' most recent common ancestor was born) and **Gens.** (the most generations from any member
back to it). A recent ancestor means the cluster is one mutant family; "none" means its members come from
different founders. On the tick-35,400 run, every cluster at *t* = 4 is one family with an ancestor 37–167 ticks
back, while the giant cluster that forms around *t* = 33 reaches back about 35,000 ticks, which shows where genome
distance stops tracking ancestry. A `genome-clusters.json` carries no lineage, so these columns don't appear for it.

### Cluster analysis panel (in the explorer)

Below the cluster genome, the explorer has a **Cluster analysis** panel with five tabs. They all follow the
selected cluster, threshold and method. Only the visible tab is computed. The calculations live in one
`<script id="cluster-analysis-core">` block (`GA`), which has no page dependencies, so the Node tests run the
same code the page runs.

Definitions are organism-weighted: an exact genome carried by k organisms counts k times.

- **Presence distance** = conditions where exactly one genome has a rule. This is the existing coarse
  distance. **Clustering still uses only this; nothing about clustering changed.**
- **Output distance** (new) = conditions where both genomes have a rule but the outputs differ.
- **Fine distance** = presence + output (same as `fineDistance` in `genome-clusters.js`).

| Tab | What it measures |
|---|---|
| **Rule conservation** | For each of the 252 conditions: carriers (n, %), outputs among carriers (n, % per colour), output agreement (share giving the most common output), and level: absent / <50% / 50–75% / 75–<100% / 100%. Summary: rules in 100 / ≥75 / ≥50 / ≥25% of members, unanimous vs differing outputs, fully conserved (100% present *and* unanimous), presence agreement and output agreement (kept separate). There is a 3×84 heatmap (colour = majority output, strength = prevalence, corner notch = outputs differ) with a prevalence filter, hover and pin. It also has ranked conserved and most-disputed rule lists and a 252-row CSV download. |
| **Compactness** | Size, distinct exact genomes, distinct rule patterns, genomes per organism, Simpson diversity, and pairwise presence / output / fine distances (mean, min, max). It also gives the distance to the representative and a chaining indicator (max pair vs *t*). Charts: a size vs mean-pairwise-distance scatter across clusters, a pairwise histogram, and a distance matrix. Clusters with more than 2,500 distinct genomes use a fixed sample and are labelled as sampled; a button computes them exactly. |
| **Lineage vs genome** | (`.hxlg` only) Founders, the cluster's most recent common ancestor (age, generations), and the share of pairs with the same founder. It also counts parent–child and sibling pairs and the share of pairs sharing an ancestor within ≤ g generations. It gives Spearman correlations of presence distance with family-tree distance and with common-ancestor age, and how often an organism's nearest genome is also its nearest relative. Views: a presence × tree-distance grid, a distance matrix in family-tree order, and an on-demand compressed family tree (≤ 150 members). Two lists show genetically close but unrelated pairs and related but genetically distant pairs. Clusters over the sample cap (default 300) use a fixed-stride sample. |
| **Compare clusters** | 2–6 clusters: a similarity matrix (prevalence similarity, Jaccard of ≥50% rules, representative distances) and a side-by-side metrics table. For a pair: shared / same-output / different / only-A / only-B rules at 100/75/50/25%, A and B heatmaps, an A − B difference heatmap, and the top distinguishing conditions (prevalence gap or output divergence). |
| **Runs & ticks** | **Add file…** appends runs (`.json` or `.hxlg`). **Rebuild earlier ticks** reconstructs the population at any earlier tick from a `.hxlg`'s birth and death records. A table compares every loaded checkpoint, with overlaid merge curves and a prevalence distribution. A vs B rule comparison only runs when both use the same colours and condition list; colours are *not* relabelled. Cluster persistence between two ticks is matched both by rule structure and, within one `.hxlg`, by descent. |

**Tick convention.** An export labelled *T* holds the population at the start of tick *T*: born before *T*,
not dead before *T*. The tick-38,750 export rebuilds the tick-35,400 export exactly: 2,502 of 2,502
organisms, same ids, same genomes. The page checks this on every `.hxlg` and disables rebuilding if the
check fails. The 1,050 / 3,000 / 5,100 exports in Downloads are different simulations from the
35,400 / 38,750 run, so they cannot be lined up by organism id.

**Not supported by the data yet:**
- Lineage needs a `.hxlg`. `genome-clusters.json` and the run directories' snapshots have no organism ids or
  parent links. To support lineage, `genome-snapshots` would need an id per organism plus a
  parent/founder/birth table.
- Rebuilt ticks have no phase label (the `.hxlg` series is not split per tick).
- Comparing different runs needs colour relabelling (`colours.js`) before rule-level matches mean anything
  beyond literal ones.

```
node analysis/test-cluster-analysis.js        # 26 hand-checked unit checks of the GA core
node analysis/verify-cluster-analysis.js --json analysis/runs/genome-clusters.json \
     --hxlg <late.hxlg> [--early <earlier export of the same run>]   # real-data cross-checks
```

### Genome clusters vs lineage, in batch

```
node analysis/cluster-lineage.js <file.hxlg> > cluster-lineage.json
```

`cluster-lineage.js` runs the same comparison on a `.hxlg` export and writes JSON, with a three-line summary
on stderr. It reports nearest-neighbour distances and the age of each organism's common ancestor with its
nearest genome, compared with random pairs. It also reports the median ancestor age at each genome distance
(how far distance tracks ancestry), the output-colour differences the coarse distance hides, the merge
curve, and the clusters at `--t` (default 4) with founders and common ancestor. It covers the largest
cluster's ancestry as *t* rises, and the top representative clusters at *t* = 4 to 24. Distances, cluster order and
representative clusters match the explorer, so cluster numbers line up with its table. Random samples use
`--seed` (default 1), so reruns give the same numbers. It takes about 15 s on the tick-35,400 run.

This differs from `clusters.js`, which samples 300 organisms per run, counts output colours, relabels colours
across runs, and chooses k by silhouette.

## Lineage + genomes

The simulator keeps every organism in `OrganismLog` (`organismlog.js`): parent, founder, birth and death tick, and its genome stored as the rules that differ from its parent. A genome is rebuilt by replaying those changes from the founder down.

Why changes instead of a genome → organism IDs map: `measure-genomes.js` shows that 98% of organisms in a 10k-tick run (1.8M organisms) carry a genome no other organism shares, while a child differs from its parent in only ~4 of 252 rules. Grouping identical genomes would save about 2%; storing changes is about 30× smaller than storing whole genomes.

```
node analysis/measure-genomes.js . 10000 7
node analysis/test-lineage-export.js
node analysis/lineage-report.js analysis/runs/r6/lineage-genomes.hxlg ... > analysis/lineage-report.json
```

- `test-lineage-export.js` runs the simulation in four settings (sync, async, history rules, 4 colours), exports, and checks that every living genome rebuilt from the file matches the simulation exactly and that every row matches the family-tree JSON.
- `lineage-report.js` finds major clades, extinction events and sweeps (sharp drops in the time to the most recent common ancestor), and lines them up with phases. For each sweep it checks how many of the final phase's rules the sweeping lineage's founder already carried, compared with organisms alive at the same time. It also tests whether the rule changes behind successful clades are enriched in conditions cells actually meet, and fits genome distance against lineage distance in each phase.
- `lineage-explorer.html` (repo root) shows the same analysis interactively: a Muller plot of clades coloured by genome, the TMRCA curve, a zoomable tree of the living population, a lineage-vs-genome distance plot and an extinction table.
