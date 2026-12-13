# Run p11 (seed 11): a long headless run analysed for phase-resolved genome structure

**Question.** Do distinct evolutionary phases correspond to distinct genome structures and rule configurations?

**Short answer from this run.** Not demonstrated. Genome composition changes a lot over the run, and the
phases defined from population dynamics alone differ genetically. But pairs of samples separated by a phase
boundary are not more divergent than pairs at the same time lag separated by randomly placed boundaries
(p = 0.14 for the population-only phases). Most of the genetic change follows one steady, directional
trajectory (falling diversity, shrinking genomes) rather than steps at the phase boundaries. One exception
stands out: the last boundary (tick 77 000, when the grid fills and births collapse) has by far the largest
genetic step. This is one run; it cannot say how often that pattern occurs.

Everything below comes from the existing tools: `run.js`, `prepare.js`, `fgea.js analyze --prepared` and
`phase-genomes.js`. No new analysis code was written. `scripts/extract-p11.js` and `scripts/figures-p11.js`
only copy numbers out of those tools' outputs and draw them.

## 1. Execution environment

| item | value |
|---|---|
| where it ran | the user's Windows laptop (8 logical CPUs, 7.4 GB RAM, ~1.3 GB free at the start). This Claude Code session runs on that machine; it had no separate remote machine. |
| simulation code | the repository's own `params.js … hexca.js`, loaded unchanged into a Node VM by `analysis/sim.js` (seeded mulberry32 RNG). The same files the browser app runs. |
| commit | `eba4dd6` (simulation source sha256 `e22954e3…51a1aa`, recorded in `run.json`) |
| Node | v24.13.0 |
| concurrency | one heavy job at a time; a watchdog (`scripts/monitor.ps1`) logged memory every 30 s and would have stopped the run if free memory stayed below 350 MB for three checks |

Command:

```
node analysis/run.js --seed 11 --ticks 200000 --out analysis/runs/p/p11 --instrument --lineageGenomes --checkpointEvery 10000 --gridEvery 5000
node analysis/prepare.js analysis/runs/p/p11
node analysis/fgea.js analyze analysis/runs/p/p11 --prepared
node analysis/phase-genomes.js analyze analysis/runs/p/p11
node analysis/phase-genomes.js analyze analysis/runs/p/p11 --boundaryTicks 6000,12000,16000,25000,32000,40000,45000,65000,71000,77000 --out analysis/runs/p/p11/phase-genomes.popOnly.json
node analysis/phase-genomes.js analyze analysis/runs/p/p11 --boundaryTicks 6000,12000,32000,40000,45000,71000,77000 --out analysis/runs/p/p11/phase-genomes.popStrong.json
node analysis/results/p11/scripts/extract-p11.js analysis/runs/p/p11 && node analysis/results/p11/scripts/figures-p11.js analysis/runs/p/p11
```

| step | wall time | peak memory |
|---|---|---|
| simulation (85 000 ticks, 9 170 560 organisms) | 838 s | 813 MB private (30 s samples; the final export is not resolved by the sampling) |
| `prepare.js` | 166 s | 206 MB RSS |
| `fgea.js analyze --prepared` | 6 s | not measured |
| `phase-genomes.js analyze` (3 boundary sets) | 242 / 294 / 207 s | 1.7–2.0 GB RSS |

**Memory finding.** The simulation holds the whole organism log in RAM (about 30–35 bytes per organism plus
array doubling), so a run's memory grows with its length. 85 000 ticks fitted. A 200 000-tick run with full
genealogy would need roughly 2–2.5 GB, more than this machine had free with its usual apps open. This run
settled long before the cap. `phase-genomes.js` is bounded while streaming (its capture stage stayed under
the 768 MB target), but its analysis stage peaked at 1.7–2.0 GB RSS here, above that target. The target is
only enforced in the streamed stages. With ~0.8 GB free that was safe, but close.

## 2. Configuration

Default parameters (identical to f1–f3 and c1–c10): 100 × 60 hex grid, n = 3 colours, 252 conditions, k = 0.1,
pDeath = 0.001, mutationRate = 0.01, localAtrophyRate = 0.02, globalAtrophyRate = 0.1, positiveRate = 0.02,
initialDensity = 0.2, genomeP = 0.05, synchronous update, reporting period 1 000 ticks. The full parameter set is in
`logs/run.json`.

- **Seed 11**: not used by any earlier run (c1–c10 used 1–10, f1–f3 used 1–3).
- **Length**: cap 200 000 ticks with the stopping rule of the common-endpoint runs (stop when births and all
  deaths are below 10 for 5 consecutive samples). It stopped at **tick 85 000** (`stopReason`
  `births-and-deaths-below-threshold`), so the run covers the whole development to its endpoint rather than a
  fixed window. The 40 000-tick f1–f3 runs stopped before settling.
- **Recorded**: 85 samples; genome snapshots (every distinct genome with its count) at every sample; rule
  activity per 1 000-tick window (`--instrument`); organism encounter profiles every 10 samples; the full
  genealogy with genomes (`.hxlg`, every organism's parent, founder, birth and death tick and genome); grid
  frames every 5 000 ticks; resumable checkpoints every 10 000 ticks.

## 3. Original data (kept, not committed: `analysis/runs/` is git-ignored)

In `analysis/runs/p/p11/` (1.2 GB with the prepared dataset). sha256 of every file: `logs/sha256.txt`.

| file | what |
|---|---|
| `lineage-genomes.hxlg` (291 MB) | HXLG v1 genealogy + genomes, 9 170 560 organisms, plus the stats series |
| `samples.json` | 85 samples: occupancy, colour shares, births, rule and random deaths, genome and founder statistics, consensus, rule-space P |
| `genome-snapshots.jsonl.gz` | exact genome population at every sample |
| `activity.jsonl.gz`, `profiles.jsonl.gz` | rule executions per window; lifetime encounter profiles |
| `checkpoints/tick-10000 … 80000.hxck` | complete resumable state (RNG included) |
| `grids.json`, `lineages.json`, `run.json`, `run.log`, `memory.csv` | grid frames, founder table, provenance, log, memory |
| `prepared/` | the memory-bounded prepared dataset (`prepare.js`) |
| `fgea-bundle.json` (+ CSVs), `phase-genomes*.json` (+ CSVs) | the analysis outputs (load in `functional-analyzer.html`) |

This folder (`analysis/results/p11/`, committed) holds the tables, figures, logs and provenance.

## 4. Measured results

### 4.1 Population dynamics

![population](figures/fig1-population.svg)

- Occupancy rises from 0.32 (tick 5 000) to 0.46 (20 000), 0.61 (45 000), 0.73 (55 000–65 000) and reaches 1.00 at
  tick 80 000.
- Blue falls from 16 % of living cells at tick 5 000 to < 1 % by 15 000, stays below 0.2 % (a few cells) from
  tick 50 000 and is absent in the final sample (85 000). Green rises to 92 % (tick 55 000) and then falls back to
  53 % at the end; red ends at 47 %. The endpoint is a full grid, two colours about 50/50, the third gone: the
  same kind of endpoint as the nine settled c-runs.
- Births per tick: ~175–180 until tick 25 000, falling to ~63 by 50 000, ~79 at 65 000, then 10 at 80 000 and 8 at
  85 000 (`tables/population-series.csv`).
- Founder lineages: 36 present in the first phase, 8 at tick 5 000, 2 at 10 000 and **1 from tick 12 000 on**.

### 4.2 Phase boundaries, identified independently of genomes

`phase-genomes.js` scores three evidence families separately (`tables/boundary-evidence.csv`). The genetic
family must not define the phases being tested, so the main analysis uses only boundaries where the
**population-dynamics family** reaches support ≥ 0.5: **6 000, 12 000, 16 000, 25 000, 32 000, 40 000, 45 000,
65 000, 71 000, 77 000** (11 phases). Two sensitivity versions:

| version | boundaries | phases |
|---|---|---|
| **popOnly** (main) | population support ≥ 0.5 | 11 |
| popStrong | population support = 1 (6 000, 12 000, 32 000, 40 000, 45 000, 71 000, 77 000) | 8 |
| default | the tool's "corroborated" tier (≥ 2 families; includes the genetic family) | 8 |

`fgea.js` change points on its own metric set (which also includes genetic metrics) put the robust changes at
11 000, 40 000 and 73 000 (100 % support).

### 4.3 Are genomes more similar within phases than across boundaries? (main test)

![null](figures/fig8-null.svg)

Net divergence for every pair of samples, grouped by lag and by whether a boundary separates them
(`tables/within-vs-across-by-lag-*.csv`), compared with the same number of boundaries placed at random sample positions.

| version | excess (conditions) | null mean ± sd | p |
|---|---|---|---|
| popOnly | 1.43 | −0.12 ± 1.46 | 0.137 (196 placements) |
| popStrong | 2.55 | −0.03 ± 2.09 | 0.114 |
| default (includes genetic family) | 2.84 | −0.03 ± 2.09 | 0.080 |

Across-boundary pairs are more divergent than within-phase pairs at every lag from 1 to 19 samples
(`fig7-lag.svg`), but random boundary placements produce excesses this large 8–14 % of the time. The same
held in f1–f3 (p = 0.06, 0.22, 0.09).

### 4.4 Genome structure by phase (popOnly)

![diversity](figures/fig3-diversity.svg)

| phase | ticks | mean rules | π fine | alleles | largest cluster t = 8 / 16 / 32 | founders | functional diversity |
|---|---|---|---|---|---|---|---|
| P1 | 1 000–5 000 | 50.7 | 64.4 | 226 | 0.2 / 0.3 / 2.7 % | 36 | 82.1 |
| P2 | 6 000–11 000 | 58.6 | 68.0 | 253 | 0.2 / 0.3 / 3.5 % | 3 | 58.4 |
| P3 | 12 000–15 000 | 56.6 | 62.3 | 226 | 0.4 / 0.7 / 5.0 % | 1 | 55.9 |
| P4 | 16 000–24 000 | 56.8 | 61.7 | 226 | 0.1 / 0.2 / 3.5 % | 1 | 54.1 |
| P5 | 25 000–31 000 | 57.0 | 61.0 | 217 | 0.1 / 0.2 / 5.6 % | 1 | 53.6 |
| P6 | 32 000–39 000 | 54.0 | 57.0 | 201 | 0.2 / 0.5 / 5.0 % | 1 | 39.4 |
| P7 | 40 000–44 000 | 52.1 | 54.9 | 183 | 0.9 / 1.4 / 22.7 % | 1 | 28.3 |
| P8 | 45 000–64 000 | 45.1 | 47.1 | 132 | 0.2 / 0.4 / 58.3 % | 1 | 13.7 |
| P9 | 65 000–70 000 | 47.6 | 42.3 | 123 | 0.3 / 1.0 / 43.7 % | 1 | 10.1 |
| P10 | 71 000–76 000 | 49.6 | 40.0 | 123 | 0.7 / 3.9 / 87.6 % | 1 | 14.2 |
| P11 | 77 000–85 000 | 30.5 | 32.4 | 65 | 2.0 / 37.8 / 92.6 % | 1 | 14.0 |

(π = mean pairwise number of conditions whose state differs; functional diversity from executed rules in the
activity windows. Full table: `tables/phases-popOnly.csv`.)

- Distinct genomes make up 92–99 % of each phase's organism-samples (99 % in P1–P7, 92–95 % in P9–P11).
  At t = 8 no phase has a cluster above 2 %.
- Coarse structure appears late. At t = 32, one cluster holds 23 % of P7, 58 % of P8 and 93 % of P11. At t = 16
  it reaches 38 % only in P11.
- Diversity π falls almost monotonically from 68 (P2) to 32 (P11), and allele richness from 253 to 65.

![differentiation](figures/fig6-differentiation.svg)

Differentiation between consecutive phases (`tables/consecutive-phases-popOnly.csv`): 0.111 (P1→P2), then
0.011–0.048 for P2→P7, rising to 0.046, 0.071, 0.108 and **0.238 for P10→P11** (net divergence 11.3
conditions). Core alleles (carried by ≥ 50 %) lost / gained per step: 2/16 at P1→P2, 3–6 / 2–7 through the
middle, 5/13 and 5/12 at P8→P10, and **27 lost / 4 gained at P10→P11**.

### 4.5 Rule frequencies, conservation and emergence

![rules](figures/fig10-rule-trends.svg)

- 30 alleles change steadily across the 11 phases (Spearman |ρ| ≥ 0.8, change ≥ 20 pp; `tables/rule-trends-popOnly.csv`).
  25 decline and 5 rise.
- Rising: `R|2R 4G → G` (1 % → 100 %), `R|1R 5G → G` (1 % → 99 %), `G|6G → G` (1 % → 99 %), `R|6G → G` (2 % → 99 %),
  `G|3R 3G → G` (1 % → 99 % in P10, then 65 % in P11).
- 24 of the 25 declining alleles concern blue cells or blue neighbours, or neighbourhoods with 4–6 empty cells.
  Those conditions become rare as blue disappears and the grid fills.
- At P10→P11 the lost core alleles are mostly rules for neighbourhoods with empty cells (`· `), which stop
  occurring once the grid is full. One gained allele is `G|2R 4G → R` (10 % → 90 %), which replaces
  `G|2R 4G → G` (90 % → 10 %) at the same condition.

### 4.6 Rule activity (measured executions, `--instrument`)

- All 252 conditions carried a rule at some time. 225 were executed at least once. 74 were "carried but
  rarely executed" by the FGEA definition (`tables/fgea-bundle.activity.csv`).
- 303 M rule executions in total. The 10 most-executed rules account for 59 % and the top 25 for 84 %. The
  most executed conditions are green cells in green-dominated neighbourhoods (`G|6G` 45 M, `G|5G 1·` 25 M,
  `G|1R 5G` 25 M; counts are per condition, all outputs).
- Functional similarity between consecutive phases (which rules are executed) is 0.38–0.85. Genetic similarity
  (which rules are carried) is 0.89–0.98. Rule use changes between phases more than rule content does.
- Functional diversity falls from 82 (P1) to 10–14 (P8–P11).

### 4.7 Lineages and independent emergence

- One founder lineage remains from tick 12 000. After that, every organism shares one founder, so independent
  emergence across founder lineages can only be measured in P1–P2.
- In that window, of 28 tracked founder-lineage pairs, 16 converged (net divergence fell > 20 %), 1 diverged and
  11 showed no clear change. Those lineages share no recorded ancestor.
- P11's only cluster above 1 % (2.0 % at t = 8) is classified "new structure (no genetic match in A)"
  relative to P10. Its members descend from 9 organisms alive at tick 74 000; the whole P11 sample descends
  from 134.

### 4.8 Timing

At the 10 population-only boundaries, genetic and population metrics depart in the same sample at 5, the
population first at 4 and the genetic composition first at 1 (65 000), at 1 000-tick resolution
(`tables/boundary-timing-popOnly.csv`).

## 5. Interpretation (not measurements)

1. **Phases and genomes are associated, but the association is not separated from steady drift.** The positive
   excess at every lag fits "phases differ genetically". The null test says a random set of boundaries would
   often do as well, because genome composition changes nearly continuously in one direction. On this run,
   that does not support "each phase has a distinct genome structure".
2. **The clearest candidate is the end of the run.** Grid saturation (tick ~77 000–80 000) coincides with the
   largest differentiation (0.238), the loss of 27 core alleles, shrinking genomes (≈ 50 → 25 rules) and the
   first large genome cluster. A plausible reading is that once the grid is full, rules for
   empty-neighbourhood conditions are no longer used or selected and are lost through atrophy. The data fit
   this reading but do not prove it; the ablation experiments (`experiment.js`) from `checkpoints/tick-70000.hxck`
   could test it.
3. **Early phases are mostly lineage sorting.** The first boundaries (6 000, 12 000) coincide with founder
   lineages going from 36 to 1, as in f1–f3.
4. **Rule use separates phases better than rule content.** This fits colour composition changing the
   neighbourhoods that occur. It does not show that the executed rules cause the phase change.

## 6. Limitations and missing measurements

- **One run.** f1–f3 are 40 000-tick runs with the same parameters; c1–c10 have no genealogy or activity data.
  The result is a single trajectory; cross-run claims need more long, instrumented runs (`phase-genomes.js compare`).
  I did not run `compare` against f1–f3 because they stop at 40 000 ticks, before the full-grid phase.
- **Boundaries are descriptive** (detector support, not a dynamical phase transition: no order parameter or
  finite-size analysis). Boundaries 16 000 and 25 000 have only 0.75 / 0.5 population support.
- **The null is approximate.** It ignores autocorrelation of the series; p-values are indicative.
- **Phase units pool up to 3 sample ticks.** Organisms alive at two pooled ticks count twice.
- **Births and deaths** are per-tick means for each 1 000-tick sample. Death cause is split into rule and random
  deaths only.
- **Simulation peak memory** is sampled every 30 s; a short spike during the final export could be missed.
- **Not measured.** Fitness or causal effects of rules (needs the ablation experiments); spatial structure
  beyond the grid frames every 5 000 ticks.

## 7. Files here

- `figures/`: `figures.html` (all figures, hover for values) and each figure as SVG.
- `tables/`: `population-series.csv`, `genome-composition-series.csv`, `functional-series.csv`, `boundary-evidence.csv`,
  `phase-test-summary.csv`, and per boundary set: `phases-*.csv`, `consecutive-phases-*.csv`,
  `within-vs-across-by-lag-*.csv`, `rule-trends-*.csv`, `boundary-timing-*.csv`. Also the tools' own
  `phase-genomes*.units.csv`, `*.boundaries.csv`, `fgea-bundle.activity.csv`, `fgea-bundle.transitions.csv` and
  `summary.json` (everything the figures use).
- `logs/`: `run.json` (provenance, parameters), `run.log`, `memory.csv`, `memory-popOnly.csv`, `prepare.log`, `fgea.log`,
  `phase-genomes*.log`, `sha256.txt`.
- `scripts/`: the extraction and figure scripts and the memory watchdog.
