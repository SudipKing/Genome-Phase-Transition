# Phase-resolved genome comparison

**Question.** Do distinct evolutionary phases correspond to distinct genome structures and rule configurations?

This module does not add a new pipeline. It reuses what the repository already has:

| reused | for |
|---|---|
| prepared datasets, `Job` stages, `HxlgReader`, `GenealogyStream` (`data/`, `fgea-core.js`) | streaming the genealogy in chunks, resumable, bounded memory |
| `robustTransitions`, `thresholdSensitivity`, `leadLag` (FGEA §6.4) | phase boundaries and timing |
| representative clustering of `genome-clusters.js` | genome clusters at each checkpoint (identical labels; tested) |
| colour relabeling and `presenceSimilarity` (FGEA §6.5) | comparing independent runs |
| `activity.jsonl` (instrumented runs, or `replay.js`) | which rules were executed, kept apart from which were carried |
| `functional-analyzer.html` | the new tab **8 · Phase genomes** |

Code: section 8 of `analysis/fgea-core.js` (`FGEA.PG`, `FGEA.CheckpointCapture`), the command-line tool
`analysis/phase-genomes.js` (also `fgea.js phases` / `fgea.js phases-compare`), tests in
`analysis/test-phase-genomes.js`.

```
node analysis/phase-genomes.js analyze analysis/runs/f/f1            # → f1/phase-genomes.json + .units/.matrix/.boundaries CSVs
node analysis/phase-genomes.js analyze f1 --boundaries candidate --t 16
node analysis/phase-genomes.js analyze f1 --boundaryTicks 5000,15000 --ticks 2000,20000 --ranges 30000-40000
node analysis/phase-genomes.js compare f1/phase-genomes.json f2/phase-genomes.json f3/phase-genomes.json --out phase-cross.json
node analysis/test-phase-genomes.js                                  # 67 checks, ~2 min (makes a small run once)
```

Then open `functional-analyzer.html` and load `phase-genomes.json` or `phase-cross.json`, or load a run's `.hxlg`
and press **Capture phases from this .hxlg** on tab 8. A result that includes its populations (the default; not with
`--slim`) can be re-analysed in the page with other boundaries, checkpoints, ranges, cluster threshold `t` and core
threshold θ, without reading the genealogy again.

## 1. Definitions

### Populations and units

- **Alive at tick T**: born before T and not dead at T (`birth < T` and `death < 0 or death ≥ T`), the convention of
  the genome cluster explorer and of `run.js` snapshots. A parent is always alive at its child's birth.
- **Checkpoint**: the population alive at one sample tick. Captured from the genealogy (`.hxlg`) with organism,
  founder, parent, generation and ancestor ids, or from a genome snapshot (genomes and counts only, no ids).
  When both exist the tool checks they give the identical genome population at every captured tick.
- **Phase**: a segment of sample ticks between two boundaries. A phase is represented by `--perPhase` (default 3)
  sample ticks spread evenly inside it, two samples (`margin`) away from each boundary. A phase pools those
  checkpoints as **organism-samples**: an organism alive at two pooled ticks counts twice. That is a sampling
  definition, not a duplication of histories: each organism's genome, ids and history are stored once.
- **Transition checkpoints** `Bk±s`: single sample ticks at `s` samples before / after boundary `k`
  (offsets −4, −2, −1, 0, +1, +2, +4). `start` and `final` are the first and last sample.
- **Researcher units**: `--ticks` (checkpoints `T<tick>`, snapped to the nearest sample tick and labelled so),
  `--ranges A-B` (units `R<k>` pooling `--perRange` samples), `--boundaryTicks` (boundaries chosen by the
  researcher, tier `researcher-selected`).

Only sample ticks can be units: the composition series, the population series and the activity windows exist only
there. In the page, re-analysis can use only ticks whose population was captured; a unit with none is left out and
the result lists it (it is never moved to a nearby tick).

### Distances (exact, no sampling)

A genome assigns each condition one state: 0 (no rule) or 1 + output. For a population of N genomes the
**profile** counts, per condition, how many genomes are in each state. Mean pairwise Hamming distances follow
exactly from profiles, without comparing pairs of genomes:

- **fine distance**: conditions whose state differs (no rule vs rule, or another output);
- **presence distance**: conditions where only one of the two has a rule.
- **Diversity π**: mean fine (or presence) distance between two distinct members of one unit.
- **Between distance**: mean distance between a member of A and a member of B.
- **Net divergence** = between − (within A + within B) / 2. Zero: members of A and B differ no more than members
  of one population do. Negative values are possible when one unit is much more diverse.
- **Differentiation** = net divergence / between (F<sub>ST</sub>-like): the share of the between-unit distance not
  explained by within-unit diversity. 0 = no structure separating the units.
- **Genetic similarity** = 1 − mean over conditions of |difference in the share carrying a rule| (presence only).
- **Profile similarity** = `presenceSimilarity` of FGEA §6.5: per-condition total-variation similarity of the
  state distributions, weighted by the share carrying a rule in either unit.
- **Functional similarity** = 1 − total-variation distance between the units' distributions of executions over
  (condition, output) in the activity windows ending at the unit's ticks. Needs execution counts. It is a
  different quantity from genetic similarity and is never estimated from it.

### Genome frequencies and clusters

- Unique genomes, **effective number of genomes** (Hill number of order 1), top genome share.
- **Clusters**: representative (no-chaining) clusters on rule presence at threshold `t` (default 8), as in
  `genome-clusters.js`: every member is within `t` of its cluster's representative. Clusters holding ≥ 1 % of a
  unit are listed; **dominance** reports the largest cluster share at t = 4, 8, 16, 32.
- **Cluster correspondence across units** never uses cluster numbers. A genome of B "joins" a cluster of A when
  it is within `t` of that cluster's representative (first representative, as in the clustering itself), and
  the other way round. From these flows each A cluster is **persisted** (expanded / contracted / stable),
  **split**, **merged**, **dispersed** or **disappeared**; each B cluster is **new**, **merged**, **continues** or
  **mixed**.
- **Descent** (genealogy only): each organism of B is traced to its ancestor alive at A's tick, so a B cluster's
  ancestry is a share of A's clusters. Resemblance and descent are reported separately; a B cluster that resembles
  an A cluster without descending from it is a **convergence candidate**.

### Rules

An **allele** is condition → output. **Core** at θ: carried by ≥ θ of a unit (θ = 0.25, 0.5, 0.75, 0.95 reported;
θ = 0.5 used for gained/lost). For a pair of units: shared, **gained** (core in B, not A), **lost**, largest
increases and decreases, alleles new in B / extinct in B, conditions gaining or losing a rule. With execution data,
also rules that started or stopped executing and core rules carried but never executed. **Presence is not
activity**, and activity is not benefit.

**Rule trends**: alleles whose share rises or falls steadily across phases (Spearman |ρ| ≥ 0.8 and change ≥ 20 pp).

### Phase boundaries

Three independent **evidence families** are run over the same sample ticks:

1. **population dynamics**: `robustTransitions` on the population metric set (occupancy, colour shares, …);
2. **operational labels**: `thresholdSensitivity` (FGEA §6.4) over the threshold grid;
3. **genetic composition**: `robustTransitions` on π fine, π presence, mean rules, allele richness, turnover
   (net divergence from the previous sample), effective genomes and top genome share.

Points from different families within ±tolerance samples are merged. A family supports a boundary if its support
(share of configurations placing a change there) is ≥ `minSupport` (0.5). Tiers:

| tier | meaning |
|---|---|
| **observed change** | some detector configurations see a change; no family reaches 0.5 |
| **candidate boundary** | one family reaches 0.5 |
| **corroborated boundary** | two or three families reach 0.5 |

All three are **descriptive**. None is a demonstrated dynamical phase transition (no order parameter, scaling or
finite-size analysis). Phases are defined from the chosen tier (default: corroborated); a run with no boundary
of that tier is one phase. The number of phases is never fixed in advance, and runs may differ.

The genetic family and the composition shown at a boundary are not independent of the population: π rises as a
small founding population grows. Corroboration by the genetic family means the genome composition changed there
too, not that it caused or was caused by the population change.

### Within vs between phases (lag-matched)

Populations drift, so samples far apart in time differ more regardless of phases. For every pair of sample ticks
the net divergence is grouped by lag (in samples) and by whether a chosen boundary separates them. The **excess** is
the lag-weighted mean of (across − within). The null places the same number of boundaries at random sample
positions (200 placements, seeded); `p` is the share of placements with an excess at least as large. Autocorrelation
makes this null approximate.

### Timing

At each chosen boundary, `leadLag` finds the first sample departing from its pre-boundary baseline for genetic
metrics and for population metrics: **genetic composition departs first**, **population departs first** or
**same sample**. This is temporal order at the sampling resolution (here 1 000 ticks), not causation. A boundary
shortly after the start or after another boundary has a short baseline; the result says when that limits the
reading.

### Lineages and independent convergence

- **Founder lineages**: the founder at the root of each family tree. For each pair of founders with ≥ 20
  organism-samples in at least two units, the net divergence between their lineages is followed over the units:
  **converging** if the last value is < 0.8 × the first, **diverging** if > 1.25 ×. Different founders share no
  recorded ancestor, so resemblance between them arose independently (shared mutation biases, constraints and
  the shared initial prior included), not by common descent.
- **Coalescence**: how many organisms alive at each earlier captured tick a unit descends from.
- Similar genomes do not imply identical histories: descent is reported next to resemblance everywhere.

### Across simulations

`compare` refuses runs with different grid / colour count / rule space. It groups runs by parameters (`seed`
excluded) and only compares within a group. For each pair it finds the colour relabeling that makes the final
populations most similar (`presenceSimilarity`), reports raw and relabeled similarity and the final net
divergence, a unit-by-unit net-divergence matrix after relabeling, the alleles core (≥ θ) in each final population
after canonical relabeling, and per-run summaries (number of phases, boundaries and tiers, operational sequence,
timing, the within-vs-between test). Similar end states do not imply the same route.

## 2. Memory and performance

- One streamed pass over the genealogy (`Job` stage `phase-capture`, version 2; resumable, keyed by the capture
  ticks; uses the prepared `genomes.bin` when present). `CheckpointCapture` keeps, for living organisms only, a
  slot in a pool with their ancestor ids at the capture ticks already passed; at each capture tick it copies the
  living population. Memory depends on the living population and the number of capture ticks, not on run length.
- No pairwise genome comparisons: distances come from profiles (O(conditions × states) per pair of units).
  Clustering works on unique presence patterns of one unit at a time.
- Results are reused when inputs and settings are unchanged (`inputsKey`; `--force` recomputes). The heavy-job
  lock applies; `--allowConcurrent` is needed to bypass it.
- f1 (40 000 ticks, 6.4 M organisms, 18 capture ticks): 47 s, process peak RSS 610 MB, at most 2 940 living
  organisms held. The page reads a 30 MB `.hxlg` (0.9 M organisms) and captures its phases in about 17 s with a
  page heap of about 90 MB.

## 3. Validation

`node analysis/test-phase-genomes.js` (67 checks):

- capture vs brute force on synthetic genealogies: alive sets, genomes, founders, generations, ancestors at every
  capture tick; save/restore in the middle of the stream; bounded live set;
- distances, profiles, gained/lost rules, descent flows, founder trajectories and coalescence vs brute force;
- packing round trip (6 colours), boundary tiers, segments, lag contrast, unit selection, cross-run relabeling and
  refusals;
- on a real small run: chunk 997 vs 50 000 identical; interrupted after 3 chunks and resumed identical; genealogy
  and snapshot populations identical at every capture tick; clusters identical to `genome-clusters.js` at
  t = 4, 8, 16; final diversity equal to a direct computation;
- the page path (`FGEA.readHxlgBlob` + `pgAnalyzeHxlg`, 7 919-organism chunks) gives the same units, captured
  populations and unit statistics as the command line; re-analysis with the same settings reproduces them; an
  uncaptured tick is left out and reported.

## 4. Results on f1–f3

Three independent 40 000-tick runs (seeds 1–3, same parameters), 40 samples each, populations from the genealogy.

| | f1 | f2 | f3 |
|---|---|---|---|
| corroborated boundaries | 5 000, 15 000 | 6 000, 23 000, 29 000 | 6 000, 11 000, 17 000, 22 000, 33 000 |
| phases | 3 | 4 | 6 |
| π fine by phase (conditions) | 66.8 → 79.8 → 84.2 | 68.7 → 65.4 → 57.8 → 51.2 | 69.9 → 80.6 → 76.4 → 64.0 → 60.5 → 56.7 |
| differentiation, consecutive phases | 0.059, 0.024 | 0.124, 0.031, 0.029 | 0.046, 0.032, 0.069, 0.014, 0.030 |
| within vs across (excess, null mean ± sd, p) | 1.17, −0.17 ± 0.89, 0.06 | 1.72, −0.66 ± 2.50, 0.22 | 1.26, −0.24 ± 1.16, 0.09 |
| founder lineages present, P1 → last phase | 65 → 3 | 44 → 1 | 32 → 1 |
| largest cluster in the final population, t = 8 / 32 | 0.3 % / 1.1 % | 0.4 % / 19.7 % | 0.4 % / 5.4 % |
| founder-lineage pairs converging / diverging / no clear change | 17 / 1 / 10 | 6 / 1 / 8 | 14 / 3 / 11 |

Reading:

- **Phases differ genetically, but weakly.** Across-boundary pairs are more divergent than within-phase pairs at
  the same lag in all three runs (excess 1.2–1.7 conditions), but the random-placement null does not exclude
  chance at the 5 % level in any run (p = 0.06, 0.22, 0.09). Between consecutive phases, 1–12 % of the between-phase
  distance is not explained by within-phase diversity. In f1 and f2 the largest step is at the first boundary; in f3 it
  is at the third (17 000).
- **No phase has a characteristic genome or dominant cluster.** In every unit the number of distinct genomes is 98–99 % of the
  organism-samples (the effective number 97–99 %); at
  t = 8 no cluster holds 1 % of any phase. Populations are a diffuse cloud of related genomes. Only at coarse
  thresholds do structures appear late in f2 (one cluster with 19.7 % at t = 32) and f3 (5.4 %).
- **What changes at boundaries is lineage composition and diversity.** The first corroborated boundary
  (5 000–6 000) coincides with the loss of most founder lineages; after it two to four founder lineages remain, and one by the last phase of f2 and f3.
  Diversity then rises in f1, falls steadily in f2 and rises then falls in f3.
- **Timing**: of 10 corroborated boundaries, 6 show genetic and population changes in the same sample, 2 genetic
  first, 2 population first. No consistent order.
- **Independent convergence**: most tracked founder-lineage pairs became more similar over time (in f1 17 of 28).
  These lineages share no recorded ancestor, so the resemblance arose independently; it is not shown to be adaptive.
- **Across runs**: every run has corroborated boundaries, but their number and timing differ (3, 4 and 6 phases).
  Final populations of f2 and f3 are close after relabeling colours (similarity 0.81, net divergence 3.4); f1 is
  further from both (0.63 and 0.66). Four alleles are core in all three final populations after relabeling.

## 5. Limitations

- Boundaries are descriptive; association, not causation. Timing is limited by the sample interval and by short
  baselines after the start or a previous boundary.
- Pooled phase units are organism-samples; units with overlapping ticks share organisms (the matrix flags it).
- The genetic boundary family is not independent of population dynamics.
- Clusters depend on `t`; the page and `--t` show other thresholds. Cluster correspondence is by representatives,
  so a diffuse population gives large "unmatched" shares rather than tidy fates.
- Functional similarity needs instrumented runs (or `replay.js`); a `.hxlg` alone gives presence only.
- The random-placement null ignores autocorrelation of the series and is approximate.
- Three runs with one parameter set: enough to see that phase structure differs between runs, not to estimate how
  often each pattern occurs.
