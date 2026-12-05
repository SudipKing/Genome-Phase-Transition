# Functional rule activity and evolutionary significance

Question: which genetic rules are actually active during evolution, and are particular rules associated with
survival, reproduction and the emergence of distinct evolutionary phases?

This document has four parts:

- the audit of what the engine does and what the stored data can and cannot show (section 1);
- the measurements added to answer the question (sections 2–5);
- the results for historical run c6, re-measured by a verified replay (section 6);
- validation, performance and limitations (sections 7–9).

Terms and code references follow [FGEA.md](./FGEA.md).

---

## 1. Audit (done before implementing)

### 1.1 How a cell evaluates its genome (`hexca.js`, `HexCA.update`, compute pass)

Every tick, every living cell is visited once. A **synchronous** update visits cells in index order and writes to
`nextColor`. An **asynchronous** update visits them in a shuffled order and writes in place. For each cell:

1. **Neighbourhood matching.** The cell counts the colours of its 6 hex neighbours (`EVEN_NEIGHBORS` /
   `ODD_NEIGHBORS`, toroidal). It then builds a base-7 key from its own colour, its previous colour if `historyRules`
   is on, and the count of each colour. `condLookup[key]` maps the key to the condition index `condIdx`.
   - Empty neighbours are not counted. They are implied: 6 minus the sum of the counts.
   - `globalEncountered[condIdx] = 1` and `encounterCount[condIdx]++` record that the condition occurred.
2. **Rule selection.** The rule is the single genome entry `genomes[i·ncond + condIdx]`. Exactly one condition
   matches per cell per tick, and each genome has at most one entry per condition. **There are never competing
   rules**: no priority, no tie-breaking, no randomness in selection.
3. **Effect on state.** What happens next depends on the entry:
   - **No entry (`-1`):** the cell dies. This is a *rule death* (`_recordOrganismDeath(i, 0)`).
   - **An entry:** the rule **executes**. `firedSelf[i·ncond+condIdx] = 1`, and the next colour becomes the rule's
     output.
     - If the output differs from the current colour, the cell gains energy equal to the output's depth in its
       move-to-front colour list. A self-loop gains nothing.
     - When `floor(counter / (k·genomeSize))` increases, a reproduction attempt is queued.
     - Then the cell may die at random with probability `pDeath`, independent of the rule.
4. **Reproduction and inheritance** (after all cells are processed):
   - Queued attempts run in random order. A parent that died this tick is skipped.
   - Otherwise the parent searches its reach for empty cells (BFS) and picks one at random; it fails if there is none.
   - The child copies the parent's genome, move-to-front list and `firedParent` flags, and `firedSelf` starts at 0.
   - Each condition then mutates:
     - **point reassignment** with rate `mutationRate`;
     - else **atrophy** of a rule the parent never executed: local rate if the condition occurred somewhere this
       tick, global rate otherwise;
     - else **positive insertion** for a missing rule whose condition occurred.
   - Birth is logged in the genealogy (`OrganismLog`).

### 1.2 Is execution recorded?

| Where | What it records | Per rule? | Per organism? |
| --- | --- | --- | --- |
| `firedSelf` (engine state) | whether the organism executed each condition at least once in its life | yes | yes, but overwritten when the cell is reused |
| `encounterCount` → `samples.json` `enc` | population-wide encounters per condition, per cell-tick, one value per sample | encounters, not executions | no |
| `samples.json` `ruleDeaths`, `births`, … | totals per sample | no | no |
| genome snapshots (`genome-snapshots.jsonl.gz`) | the multiset of living genomes at each sample | presence only | no positions, no ids |
| `.hxlg` (lineage + genomes) | every organism's parent, founder, birth, death tick and genome | presence only | yes, but no executions, no death cause, no positions |
| `grids.json` (`--gridEvery`) | cell colours at some ticks | no | no genomes |
| checkpoints (`.hxck`) | complete state at a tick, including `firedSelf` and genomes | lifetime flags only | a single instant |
| `activity.jsonl` (`run.js --instrument`) | executions, encounters, outcomes and inheritance per condition per window | **yes** | aggregated |

The engine keeps no execution counts. Only the optional instrumentation (`instrumentation.js`) counts executions,
and **no historical run in `analysis/runs` was instrumented**.

### 1.3 Can historical exports reconstruct execution?

**No.** Execution counts cannot be reconstructed from any historical export:

- **Genome snapshots and `.hxlg`** say which rules organisms carried, not which conditions they met. Carrying is not
  executing (section 6 shows rules carried by most organisms that are almost never executed).
- **`enc`** counts encounters by everybody. An encounter is an execution only if the organism carried the rule. The
  split per condition between executions and fatal encounters was not recorded; only the total of rule deaths was.
  The difference `enc − deaths` is not available per condition, and a bound from totals is not a count.
- **`grids.json` + snapshots:** snapshots have no positions and grids have no genomes, so conditions cannot be
  attached to genomes even at a single tick.
- **Checkpoints** hold the full state at one tick. Executions between checkpoints are not there.

These were not used to estimate execution. Nothing in this implementation derives activity from presence.

### 1.4 What does work: deterministic replay, verified

A run is fully determined by three things:
- its seed (`analysis/sim.js` replaces `Math.random` with seeded mulberry32);
- its parameters (stored in `run.json`);
- the simulation source.

The instrumentation never draws random numbers and never writes simulation state. So re-running a stored seed with
instrumentation re-measures the original simulation, **provided the replay can be shown to be the same
simulation**.

`analysis/replay.js` does this. At every sample it compares the replay with the stored run:
- these fields of `samples.json`: population, colour fractions, births, rule and random deaths, genome size, mean
  age, π, entropy, fixed and self-loop shares, distinct genomes, the full per-condition presence table `P`, and the
  encounter frequencies `enc`;
- the **complete multiset of living genomes**, against the stored genome snapshot, by hash.

Any difference stops the replay, marks it `diverged`, and its data must not be used. The simulation source has
changed since the historical runs were made (the instrumentation hooks were added), so this check is necessary,
not optional. For run c6 all **36 samples and 36 genome snapshots were identical**, which means the measured
executions are those of the original run.

---

## 2. What was added

### 2.1 Instrumentation v2 (`instrumentation.js`; read-only)

New per-condition window fields:

| Field | Definition |
| --- | --- |
| `newActivators` | executions that were the executing organism's **first** execution of that condition in its life. Summed from tick 0, this equals the number of distinct organisms that ever executed the rule. |
| `execGenSum` | Σ generation of the executing organism (founders 0, child = parent + 1, tracked per cell from births) |
| `transFired`, `unchangedFired` | transmissions, and unchanged transmissions, where the **parent had executed** the rule in its own life |

New scalars: `usedRulesDead` and `genomeSizeDead` (over completed lives: rules executed at least once, and rules
carried), `emptyGenomeDead`, and `execGenUnknown` (executions by organisms of unknown generation, only when attached
mid-run).

New per-window `record.ext`:
- `gen`: sparse executions per (generation bin, condition), with bins of `--genBin` generations (default 10);
- `usedHist`: completed lives by decile of the share of their genome they executed;
- `strat`: sparse counts per (lifespan stratum, condition) of completed lives that carried the rule, split into
  executed / not executed, each with the number of lives, lives that reproduced, and offspring. Strata come from
  `--lifeEdges` (default 10, 30, 100, 300, 1000, 3000 ticks).

The only engine change is one extra argument (the parent's cell) passed to the existing `instr.inherit` hook. That
call happens only when instrumentation is attached. The HXLG format, the genealogy and the browser simulation are
unchanged.

### 2.2 Recording windows independent of samples

`run.js --activityEvery T` (and `replay.js --activityEvery T`) closes an activity window every T ticks. The
default is the reporting period. A finer reporting period would change the simulation: every 10th sample
shuffles cells for the genome sample, which draws random numbers. A finer activity window changes nothing.

### 2.3 Analyses (`fgea-core.js`, section 2b)

| Function | Returns |
| --- | --- |
| `functionalActivity(records, {fromTick, toTick, info, minPrevalence, rareUsage})` | per rule: executions, relative frequency, distinct-organism bounds, opportunities, coverage, usage, prevalence, dormant flag, mean executor generation, crude and lifespan-matched outcome associations, inheritance fidelity split. Per range: active / present / present-inactive rule counts, effective active rules, genome share used, executions by generation. |
| `functionalSeries(records)` | the per-window time series of the same diversity and activity quantities |
| `rangeSimilarity(aggA, aggB)` | functional similarity (1 − TV distance of executions over condition × output), genetic similarity (1 − mean \|Δ prevalence\|), and Jaccard indices of active and present sets |
| `stageComparison(records, stages, info)` | per-stage summaries; similarity matrices; for each consecutive pair, rules that became more or less active, **stopped executing while still carried**, and newly executed; final vs earlier stages |
| `lineageActiveSets(profileRows, genomeOf, ncond)` | active and present rule sets per founder lineage from the per-organism profiles, compared pairwise |
| `mhRiskDiff`, `mhMeanDiff` | Mantel–Haenszel pooled differences across strata |

### 2.4 Analyzer tab 7, "Functional activity" (`functional-analyzer.html`)

The tab uses the page's tick range and phase window for the range. Stages can be equal parts, the operational
threshold phases, or the windows around a detected transition. It shows:

- **tiles:** executions, active rules, carried-but-never-executed rules, effective active rules, genome share
  executed per life, and rarely executed rules;
- **time series:** active vs carried rules, functional diversity, executions per living organism-tick, and genome
  share used;
- **execution frequency vs presence** for the top rules;
- **usage vs prevalence**, with rarely executed rules highlighted (thresholds adjustable);
- **activity across generations:** executions by generation, top rules' shares by generation, and effective active
  rules by generation;
- **a sortable, exportable rule table;**
- **crude vs lifespan-matched reproduction differences;**
- **a histogram of the genome share used;**
- **stage comparison:** functional vs genetic similarity to the final stage, the pairwise matrix, and per-step lists;
- **founder-lineage active sets.**

Runs without instrumentation show why the data is missing and how to replay them.

---

## 3. Measurements, mapped to the request

**A. Execution frequency.**
- Total executions: `executions`.
- Relative frequency: `relFrequency`.
- Executions per living organism-tick: `executionsPerLive`.
- Executions per generation: generation bins.
- Executions per tick interval: per window, and any range of windows.
- **Distinct organisms executing:**
  - exact within one window (`distinctActivators`);
  - over a range of several windows, exact bounds:
    - lower = max(largest single-window count, organisms whose first-ever execution fell in the range);
    - upper = Σ per-window counts.
  - The exact count over arbitrary ranges would need per-organism event logs, which are deliberately not kept.
- Executions, executors and carriers are separate columns, never mixed.

**B. Activation.**
- **Opportunities = encounters with the condition.** A carrier executes on every opportunity, so activation per
  opportunity is 1 by construction. This is a property of the engine, stated, not reported as a finding.
- The informative rates:
  - **usage** = executions / carrier-ticks: how often carriers meet the condition;
  - **coverage** = executions / encounters: the share of encounters met by a carrier, i.e. not fatal.
- **"Frequently available but rarely executed"** = carried by ≥ `minPrevalence` of the population (default 5%) with
  usage ≤ `rareUsage` (default 0.001), or never executed. Both thresholds are shown and adjustable.

**C. Functional diversity.**
- active rules (≥ 1 execution);
- carried but never executed;
- effective number of active rules (Hill 1 of executions over conditions);
- effective behaviours (Hill 1 over condition × output);
- genome share used per completed life;
- all per window and per stage. Convergence or divergence shows as the similarity of each stage to the final one.

---

## 4. Associations with outcomes (Part 3)

Every outcome is computed over **completed lives**, comparing organisms that **executed** a rule with organisms
that **carried it without executing it**. Two biases are handled explicitly:

- **Lifespan (length) bias.** An organism that lives longer meets more conditions, so it is more likely to execute
  any given rule, and it has more time to reproduce. The crude difference is therefore inflated. Comparisons are
  made **within lifespan strata** and pooled with Mantel–Haenszel weights (`stratRepro`, with a normal-approximation
  interval; `stratOffspring`). Each range is also a fixed time window, so time is held roughly constant.
- **Mechanical inheritance.** Atrophy only removes rules the parent never executed (`firedSelf = 0` and
  `firedParent = 0`). Lower fidelity for unexecuted rules is therefore built into the engine. The split
  (`fidelityExecuted` / `fidelityNotExecuted`) measures that rule; it is not evidence of selection.

Residual confounding remains. Executing a rule requires meeting its condition, which depends on location, density
and neighbours. **All associations are observational. They are not effects.** The only causal tool in the project
is the ablation experiment (`experiment.js`), which was not used here, as instructed.

---

## 5. Architecture and memory (Part 5)

| Step | Memory | Persistence |
| --- | --- | --- |
| **`replay.js`** (heavy; one at a time through the existing heavy-job lock) | per-cell counters (`N × ncond` Int32 lifetime encounters, flags); genealogy log off; stored snapshots hashed while streaming; activity windows appended to disk as they close | checkpoint every `--checkpointEvery` ticks: simulation + counter state + output byte offsets. A rerun resumes byte-identically. A finished replay with unchanged inputs, settings and simulation source is reused. |
| `fgea.js analyze` | activity records (aggregates, a few MB) | bundle + CSVs, including the new `*.activity.csv` |
| Page | aggregates per range, cached | — |

- **No event logs are kept.** Everything is a per-window counter: about 2.6 MB compressed for c6 at 500-tick windows.
- **Retained memory does not grow with run length.** With `node --expose-gc` and `FGEA_MEASURE_RETAINED=1`, the
  replay records the heap after a full collection at every sample: 6.8, 7.1 and 7.6 MB at 3,000, 12,000 and 30,000
  ticks on a 40×30 grid. (Peak heap *without* collection mostly measures garbage and varies with GC timing.)
- **Measured on c6** (100×60 grid, 36,000 ticks, 500-tick windows): 295 s, peak RSS 229 MB; output 2.6 MB
  `activity.jsonl.gz`, 0.5 MB profiles, 0.6 MB profile genome lists. The bundle took 2 s to build and is 10 MB.

The memory limit was not raised. Prepared HXLG datasets (`prepare.js`) are unchanged. Activity data is small and
already aggregated, so it is read directly; the expensive, resumable part is the replay.

---

## 6. Results: run c6 (seed 6, 36,000 ticks), verified replay

Data: `analysis/runs/c6-replay` (git-ignored), produced by:
```
node analysis/replay.js analysis/runs/c6 --out analysis/runs/c6-replay --activityEvery 500 --profileEvery 6
```

**Whole run.**
- **113.8 million executions** (0.96 per living organism-tick).
- 217 of the 252 carried rules were executed at least once; 35 were carried and never executed.
- **12 rules account for half of all executions.**
- 83 rules were carried by ≥ 5% of the population yet executed at most 0.001 times per carrier-tick.
- Over their completed lives (4.87 million), organisms executed **11.4%** of the rules they carried.

**Presence and activity.**
- Across the whole run the two are correlated (Spearman 0.94 between prevalence and executions).
- They decouple late in the run: before tick 27,000 the correlation is 0.92; from 30,000 on it is 0.45.

**The functional collapse at the transition near tick 28,000** (one of the detected change points):

| ticks | active rules | effective active rules | carried, never executed | genome share used per life |
| --- | --- | --- | --- | --- |
| 23,000–27,000 | 182 | 37.4 | 70 | ≈ 12% |
| 29,000–33,000 | 95 | 9.7 | 157 | 22% → 32% |
| 33,000–36,000 | 31 | 10.0 | 221 | ≈ 40% |

- Every rule stays carried by someone; presence-set Jaccard before vs after is 1.
- Genetic similarity before vs after is 0.88, but functional similarity is 0.11.
- 88 rules stopped executing while still carried.
- The rules that took over were already the most-used ones. #76 (R with 4 R and 2 B neighbours) went from 1.9% to
  19.6% of executions; #67 and #81 behaved similarly.
- Earlier quarters of the run are 0.84–0.87 similar to the final quarter genetically but only **0.03–0.10
  functionally**.

**Why it collapses is largely geometric.** The grid fills completely at the transition (6,000 of 6,000 cells).
After that, every cell has six living neighbours:
- **100% of executions** are of conditions with no empty neighbour, against 11.5% before;
- only those 84 conditions can occur at all;
- reproduction stops (there is no empty cell);
- organisms live longer, so each uses more of its genome;
- the mean generation of executors stops rising (918 at tick 27,000; about 880 after).

The functional change at this transition is therefore mostly a change in which conditions the environment presents.
It is not evidence that selection switched rules off.

**Generations.** Executions span generations 0 to about 1,260 (126 bins of 10). The tab shows each top rule's
share of executions by generation.

**Outcomes** (152 rules with ≥ 100 completed lives on each side):
- **Median crude difference:** executors reproduced in 29 percentage points more of their lives than carriers who
  never executed the rule.
- **Median within lifespan strata:** **+8 pp.**
  - Most of the crude association is explained by executors living longer.
  - 109 rules remain positive with intervals above 0; 30 are negative with intervals below 0.
- These are associations: executing a rule depends on where an organism lives.

**Inheritance.**
- Median fidelity of a rule is 99.2% when the parent executed it, against 95.7% when it did not (117 rules).
- This is the engine's atrophy rule at work (section 4), not selection.

**Independent lineages.** At the last profile tick (35,000) a single founder lineage (founder 816) holds all
6,000 organisms. There are no independent lineages to compare in this run.

---

## 7. Validation (Part 7): `node analysis/test-activity.js`

| Check | Result |
| --- | --- |
| **Counters = independent recount.** On a 40×30 grid over 8 windows × 100 ticks, the test recomputes each living cell's condition itself (neighbour offsets read from `hexca.js`, condition index from its own formula). It follows births and deaths through the genealogy and recounts every new field. | equal: exposure, executions, first executions, generation sums and bins, distinct executors per window, inheritance split, genome share, usedHist, lifespan strata |
| Generation per living cell = generation from the genealogy; Σ first executions = organisms that ever executed (dead: `firedDeaths`; living: fired flags) | equal |
| **Aggregates = direct calculation** over 4 ranges | equal; distinct-executor bounds contain the exact count (exact for one window) |
| **Organisms ≠ executions ≠ carriers** | distinct executors never exceed executions; 19 rules executed more than twice per executor; 197 rules carried but never executed |
| **Chunk independence:** 50-, 500- and 1000-tick windows | identical executions, first executions, generation bins, strata, genome share and associations over 3 ranges |
| Statistics on hand-made inputs | MH constant effect, removal of a confounder (crude +0.64 → 0), empty arms, similarity limits |
| **Instrumentation changes nothing** (`test-fgea.js`, with the new counters active) | colours, genomes, ids, energy, MTF and RNG identical to a plain run in 4 settings (default, asynchronous, history rules, n = 4) |
| **Replay** | verified against all samples and genome snapshots. Activity identical to a directly instrumented run of the same seed. A crash after a checkpoint followed by a resume gives byte-identical output; a finished replay is reused. An altered stored sample, or another seed, is detected as divergence. |
| **Memory bounded** | retained heap 6.8 MB at 3,000 ticks, 7.2 MB at 15,000 ticks |

---

## 8. How to use

```
# new runs
node analysis/run.js --seed 1 --ticks 40000 --out analysis/runs/f/f1 --instrument --activityEvery 500
# historical (uninstrumented) runs: verified replay, then analyse
node analysis/replay.js analysis/runs/c2 --out analysis/runs/c2-replay --activityEvery 500
node analysis/fgea.js analyze analysis/runs/c2-replay
# open functional-analyzer.html, load analysis/runs/c2-replay/fgea-bundle.json (or the --out name), tab 7
```

Options:
- `--genBin G`: generation bin width;
- `--lifeEdges a,b,…`: lifespan strata;
- `--profileEvery K`: per-organism profiles every K samples (needed for the lineage comparison);
- `--checkpointEvery T`: replay checkpoints.

Replay one run at a time. The heavy-job lock enforces this.

---

## 9. Limitations

- **Historical runs need a successful replay.** If the simulation source changes in a way that alters the random
  sequence or the dynamics, replays of older runs will diverge and are refused. The stored run then has no
  execution data, and none is estimated.
- **Distinct organisms over multi-window ranges** are bounded, not exact (section 3A).
- **Associations are observational** (section 4). Lifespan matching removes the largest known bias, not all bias.
  Spatial context, density and neighbours are not controlled. Lives are treated as independent, although relatives
  share genomes and neighbourhoods, so intervals are too narrow.
- **Activation per opportunity is 1 for carriers by construction.** Rules differ in how often their condition
  arises, not in whether they fire when it does.
- **Phase-related changes in activity can be environmental.** In c6, filling the grid restricts the possible
  conditions. Comparisons between stages describe what organisms did. They do not say why.
- **Generation bins** span many windows. Bins at the edges of a range are partial. Generation is unknown for
  organisms alive when instrumentation is attached mid-run (experiments), and those executions are counted
  separately.
- **Lineage comparison needs at least two founder lineages with ≥ 20 living organisms** at a profile tick. Late in
  most runs only one survives.
- **Only one historical run has been replayed so far (c6).** Patterns repeated across simulations need replays of
  the other runs (`c1`–`c10`, about 5–30 minutes each, one at a time), then the cross-run tab.
- **Behaviour under conditions never met is unobservable.** A carried rule that never executes has no measurable
  function in that population.
