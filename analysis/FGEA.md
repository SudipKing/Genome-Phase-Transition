# Functional Genome Evolution Analyzer (FGEA)

The research question is whether distinct phases of the hexagonal automaton correspond to characteristic genome
structures or rules, and why particular rules persist. Genome snapshots show which rules organisms *carry*. They
do not show which rules organisms *use*, what happens after a rule is used, or how rules are gained and lost. FGEA
adds those measurements without changing the simulation, and then analyses them per run, across runs, and in
intervention experiments.

The system has these parts:

| Part | File | Role |
|---|---|---|
| Instrumentation | `instrumentation.js` | Read-only hooks called from `HexCA.update()`; counts encounters, executions, energy, reproduction attempts, deaths and mutation mechanisms per condition |
| Headless loader | `analysis/sim.js` | Loads the real simulation files into Node with a seeded RNG (shared by `run.js`, `experiment.js` and the tests) |
| Checkpoints | `analysis/checkpoint.js` | Saves and restores the complete state needed to continue a run exactly |
| Runner | `analysis/run.js` | `--instrument`, `--profileEvery`, `--checkpointEvery`, `--checkpointAt` added to the existing runner |
| Analysis core | `analysis/fgea-core.js` | Pure functions for every analysis, plus the measurement registry `FGEA.MEASURES` |
| Batch pipeline | `analysis/fgea.js` | `analyze` (one run or one `.hxlg`) and `compare` (several runs) |
| Experiments | `analysis/experiment.js` | Rule ablation and add-back from a checkpoint, with paired replicate seeds |
| Page | `functional-analyzer.html` | Single-file viewer for bundles, cross-run results and experiments |
| Page build | `analysis/build-analyzer.js` | Re-embeds `fgea-core.js` into the page after edits |
| Measures doc | `analysis/measures-doc.js` | Generates the measurement tables in this document from `FGEA.MEASURES` |
| Tests | `analysis/test-fgea.js` | Instrumented-vs-plain bit-identity, core checks, page/core drift |

Contents:

1. [Simulation mechanics as implemented](#1-simulation-mechanics-as-implemented)
2. [Findings from inspecting the code](#2-findings-from-inspecting-the-code)
3. [Instrumentation](#3-instrumentation)
4. [Data architecture](#4-data-architecture)
5. [Measurements](#5-measurements)
6. [Analyses and how to read them](#6-analyses-and-how-to-read-them)
7. [Scientific-integrity rules](#7-scientific-integrity-rules)
8. [How to](#8-how-to)
9. [Research questions this implementation still cannot answer](#9-research-questions-this-implementation-still-cannot-answer)

---

## 1. Simulation mechanics as implemented

Everything below is read from the code (`hexca.js`, `params.js`, `util.js`, `stats.js`, `rulespace.js`,
`organismlog.js`). Parameter names are keys of `PARAMETERS` in `params.js`; defaults are given in brackets.

### 1.1 Grid, cells and conditions

- The grid is `gridCols × gridRows` [100 × 60 = 6,000 cells], flat-top hexagons, even-q offset (odd columns shifted
  down half a cell), wrapped as a torus. Cell index `i = col * rows + row`.
- A cell is empty (`color[i] === -1`) or holds one organism with a colour `0..n-1` [n = 3].
- A **condition** is the cell's own colour plus the number of living neighbours of each colour (empty neighbours are
  the remainder of 6). With `historyRules` it also includes a "previous colour". `HexCA._buildConditions()`
  enumerates all of them: for n = 3, 3 × 84 = 252 conditions (756 with history rules). `condLookup` maps the
  base-7 Horner key of a condition to its index.
- A **genome** is one entry per condition: `-1` (no rule) or an output colour. `genomeSize` = number of entries that
  are not `-1`.
- Founder genomes (`_generateRandomGenome`) include each rule independently with probability
  `genomeP + (1 − genomeP) · n_dead / 6` [genomeP 0.05], where `n_dead` is the number of empty neighbours, so the
  rule for an isolated cell (6 empty neighbours) is always present at tick 0. The output is uniform over colours.
- `_initPopulation()` fills each cell with probability `initialDensity` [0.2]. Each founder gets a random colour, a
  move-to-front list `[own colour, then the other colours in increasing order]`, a new founder id, a new organism id
  and parent id `-1`, and is recorded in the organism log at tick 0.

### 1.2 Order of operations in one tick (`HexCA.update`)

The tick number `this.tick` is the value during the update; it is incremented at the very end.

1. **Start of tick.** In sync mode (`asyncUpdate` false [default]) `nextColor` is set to a copy of `color` and all
   writes go to `nextColor` (`writeColor`). In async mode writes go directly to `color`. In both modes
   `prevColor.set(color)` and `globalEncountered.fill(0)`.
2. **Cell order.** Cells are visited in index order. In async mode the order is shuffled (`shuffle(_cellOrder)`,
   which draws random numbers) every tick.
3. **Compute pass**, for each living cell `i` (empty cells are skipped):
   1. Count living neighbours by colour, reading `color`. In sync mode this is the state at the start of the tick.
      In async mode it includes changes already made this tick by cells processed earlier (colour changes and
      deaths).
   2. Build the condition key from own colour `s = color[i]` (and `prevColor[i]` with history rules) and the
      counts; `condIdx = condLookup[key]`.
   3. Mark the condition as encountered: `globalEncountered[condIdx] = 1`, `encounterCount[condIdx]++`.
      *Instrumentation: `encounter`.*
   4. `rule = genomes[i * ncond + condIdx]`.
      - **No rule (`-1`): rule death.** `_recordOrganismDeath(i, 0)` writes the death tick to the log, and
        `writeColor[i] = -1`. *Instrumentation: `died(i, 0)`.*
      - **Rule present: execution.** `firedSelf[i, condIdx] = 1` and `writeColor[i] = rule`. If `rule === s`
        nothing else happens (a self-loop). If `rule !== s` it is a **transition**: the depth `idx` of `rule` in the
        cell's move-to-front list is added to the energy counter `counter[i]`, and `rule` is moved to the front of
        the list. *Instrumentation: `transition` (energy = idx).*
      - **Reproduction check, only on a transition.** With `threshold = k · genomeSize[i]` [k = 0.1], if
        `floor(counter / threshold)` increased with this transition's energy and is ≥ 1, the cell is queued for
        reproduction with search depth `min(floor(counter / threshold), 5)`. *Instrumentation: `queued`.*
   5. **Random death.** If the cell is still alive after its rule, it dies with probability `pDeath` [0.001]
      (`Math.random() < pDeath`; the draw happens only for cells that survived their rule).
      `_recordOrganismDeath(i, 1)`, `writeColor[i] = -1`. *Instrumentation: `randomDeath`, then `died(i, 1)`.*
4. **Coherence pass** (only if `coherenceBonus > 0` [0]). Each living cell whose colour changed gains
   `coherenceBonus` energy per neighbour that made the same `prevColor → writeColor` change. This energy is added to
   `counter` but never queues a reproduction by itself (queueing is only checked on a transition in step 3.4).
5. **Reproduction pass.**
   1. The queue is shuffled (Fisher–Yates with `randomInt`).
   2. For each entry in that random order:
      - If the parent died this tick (`writeColor[i] === -1`), the attempt fails ("parent died").
        *Instrumentation: `reproOutcome(i, 0)`.*
      - `_findEmptyCells` does a breadth-first search over all cells (occupied or not) out to `depth` rings and
        collects every empty cell, empty meaning `writeColor === -1` (so cells vacated this tick and cells filled by
        earlier births this tick count correctly). If none, the attempt fails ("no space"). *`reproOutcome(i, 1)`.*
      - Otherwise one empty cell is chosen uniformly at random from all rings (not nearest first).
      - The child cell gets a copy of the parent's genome, move-to-front list and `firedParent` row; its `firedSelf`
        row is cleared; the genome is then mutated (1.5). *Instrumentation: `inherit` per condition.*
      - The child's colour is `color[i]`. In sync mode `color` has not been updated yet, so **the child takes the
        parent's colour from before this tick's rule**. In async mode `color` already holds the parent's new colour.
      - Ids: the child inherits the founder id, gets parent id = the parent's organism id and a new organism id;
        it is added to the organism log with birth tick = this tick. `birthTick` = this tick, `counter` of child and
        parent are set to 0. *Instrumentation: `reproOutcome(i, 2)`, `born`.*
      - The counter is reset only on success. After a failed attempt the energy keeps accumulating, so the next
        crossing has a larger multiple and a deeper search (up to 5).
6. **Apply pass.** In sync mode `color.set(nextColor)`.
7. **Stats pass.** Live count, colour counts, genome-size and age histograms and the clustering coefficient are
   computed from the new state into `currentStats`. *Instrumentation: `endTick(liveCount)`.* Then `this.tick++`.

The headless step (`sim.step()` in `analysis/sim.js`) is `hexca.update()` followed by `stats.update()`, as in the
browser. `Stats.update()` accumulates the period counters and, every `reportingPeriod` ticks [1,000], calls
`RuleSpaceStats.sample()` (rule frequency matrix `P`, velocity, entropy, encounter frequencies).

Consequences that matter for interpretation:

- **Encounter vs execution.** Every living cell encounters exactly one condition per tick. A carrier of the rule for
  that condition always executes it; there is no probability of use and no other way for a rule to run. A
  non-carrier always dies. "Activation per opportunity" is therefore 1 by construction; what varies between rules is
  how often carriers meet the condition and what share of all encounters with it were by carriers.
- **Newborns** are placed after the compute pass and are first processed on the next tick. An organism cannot die
  in the tick it was born.
- **Energy** is earned only by transitions and equals a move-to-front depth, so with n = 3 a transition normally
  earns 1 or 2. Self-loops earn 0.

### 1.3 Mutation at birth (reproduction pass, per condition `c`)

Exactly one branch applies per condition, tested in this order:

| Branch | Condition | Effect | `mech` (instrumentation) |
|---|---|---|---|
| Point reassignment | `Math.random() < mutationRate` [0.01] | with probability ½ set to `-1`, else to `randomInt(n)` (may equal the old value) | 1 |
| Use-dependent atrophy | child has the rule, and the parent's `firedSelf` and `firedParent` for `c` are both 0 | deleted with probability `localAtrophyRate` [0.02] if `globalEncountered[c]`, else `globalAtrophyRate` [0.1] | 2 (local) / 3 (global) |
| Positive insertion | child lacks the rule and `globalEncountered[c]` | gains a random output with probability `positiveRate` [0.02] | 4 |
| Copy | otherwise | unchanged | 0 |

- `firedSelf` is set whenever the organism executes a rule and is never cleared during its life, so "the parent
  executed `c`" means at least once at any point in its life before this birth.
- `globalEncountered[c]` is 1 if *any* living cell encountered `c` in the compute pass of the *same* tick (matched or
  not). Reproduction runs after the compute pass, so it is this tick's encounter set, not the previous tick's.
- With default parameters the per-transmission probabilities are therefore mechanical: a rule the parent executed is
  lost with probability `mutationRate/2` = 0.005 and changes output with probability `mutationRate/2 · (n−1)/n` ≈
  0.0033; a rule the parent never executed is lost with probability ≈ 0.005 + 0.99 × 0.02 ≈ 0.025 (condition met
  somewhere this tick) or ≈ 0.005 + 0.99 × 0.1 ≈ 0.104 (not met).

### 1.4 Identity and the organism log

- `ancestorId` (founder id) is inherited unchanged and has no effect on dynamics. `organismId` is unique per run,
  assigned sequentially (`nextOrganismId++`). `parentId` is the parent's organism id, `-1` for founders.
- `OrganismLog` (`organismlog.js`) keeps one row per organism: parent, founder, birth tick, death tick (first death
  only; `-1` while alive) and the genome stored as the entries that differ from the parent's genome at birth
  (founders: differences from an all-`-1` genome). `genomeOf(id)` rebuilds a genome by replaying the deltas from the
  founder down. Ids must be sequential; parents always precede children.
- `log.enabled = false` stops recording new organisms (ids still advance). `run.js --historyTicks N` does this at
  tick N; `checkpoint.restore` does it always.
- **`.hxlg` format** (`hex-ca-lineage-genomes-v1`, written by `OrganismLog.toArrayBuffer`, read by
  `OrganismLog.parse`): `"HXLG"`, u32 version, u32 header length, header JSON, padding to 4 bytes, then the typed
  sections `parent`, `founder`, `birth`, `death` (Int32), `deltaStart` (Uint32, length organisms + 1), `deltaCond`
  (Uint16), `deltaVal` (Int8), each 4-byte aligned, little-endian. `HexCA.exportLineageGenomes(stats)` adds
  `exportedAtTick`, `n`, `conditions`, `useHistory`, `params`, `liveAtExport` and, if `stats` is given, the sampled
  series (`population`, `colors`, `meanGenomeSize`, `births`, `ruleDeaths`, `velocity`, `encounterFreq`).

### 1.5 Tick convention

Births and deaths are recorded with the tick number *during* the update. A snapshot taken after the update that
ends with `this.tick` becoming T (every `run.js` sample, checkpoint and export labelled T) holds **the population at
the start of tick T: organisms born before T and not dead before T** (`birth < T` and (`death = -1` or
`death ≥ T`)). `FGEA.aliveAt(log, T)` and the genome cluster explorer use the same rule, so organisms rebuilt from a
`.hxlg` at sample tick T are exactly those in the genome snapshot at T.

### 1.6 Random numbers and reproducibility

`analysis/sim.js` replaces `Math.random` with a seeded mulberry32 generator whose state can be read and set. A seed
reproduces a run exactly only if every random draw happens in the same order. Draws come from:

- initialisation: density, colour and genome draws in `_initPopulation`;
- each tick: the async cell-order shuffle (async mode only), one `pDeath` draw per cell that survived its rule, the
  reproduction-queue shuffle, the target-cell choice and the per-condition mutation draws;
- **`RuleSpaceStats._maybeSnapshot`** (`rulespace.js`), called from `sample()`: on the 1st, 11th, 21st … sample
  (every `genomeSampleEvery` [10] samples) it shuffles the list of living cells to pick `genomeSampleSize` [120]
  genomes. So **a headless run must keep calling `stats.update()` every tick** to reproduce a seed; stepping only
  `hexca.update()` gives a different simulation after the first sample. `sim.step()` does both, and checkpoints
  save `_snapCountdown` for the same reason.

In the browser `Math.random` is not seeded, and drawing also consumes random numbers (`RuleSpaceStats.computePca`,
and the raster cluster ordering), so browser runs are not reproducible from a seed. They can still be analysed from
their `.hxlg` export.

---

## 2. Findings from inspecting the code

These are properties of the current implementation found while building the instrumentation. They are **not
changed**, because existing runs and results depend on the behaviour. They are stated so that results are read
correctly. Each was checked against the code; the ones marked *checked by running* were also confirmed on a
1,500-tick run (seed 3, n = 3, history rules on, sync and async).

1. **`firedParent` is always zero.** It is allocated, saved in checkpoints and copied from parent to child
   (`firedParent.copyWithin(target, parent)`), but no line ever sets it. The copy is from the *parent's own*
   `firedParent`, not from the parent's `firedSelf`. So the atrophy test `firedSelf[parent, c] === 0 &&
   firedParent[parent, c] === 0` reduces to `firedSelf[parent, c] === 0`: **atrophy protection depends only on
   whether the parent itself executed the rule**, not on use by the grandparent. *Checked by running* (sum of
   `firedParent` stays 0).
2. **With `historyRules`, the "previous colour" in the condition always equals the current colour.**
   `prevColor.set(color)` runs at the start of every tick, and the condition is built from `s = color[i]` and
   `prevColor[i]` in the compute pass. In sync mode `color` does not change during the compute pass. In async mode
   writes go to `color`, but only cell `i` writes `color[i]` during that pass, and it does so after reading it. In
   both modes `prevColor[i] === color[i]` when the key is built. With n = 3 only the 252 conditions with
   prev = self (of 756) can ever be encountered; the other 504 are never met, are never executed, can enter a
   genome only at founding or by point mutation (never by positive insertion, since they are never in
   `globalEncountered`), and are deleted at `globalAtrophyRate` per transmission. They still count towards
   `genomeSize` and so raise the reproduction threshold while present. *Checked by
   running*: zero encounters with prev ≠ self in both modes. The intent in `params.js` ("prevColor is part of the
   condition key") would need `prevColor` to hold the colour from before the *previous* tick's update.
3. **`condIdx` is always valid.** Every reachable key (own colour, neighbour counts summing to ≤ 6, and prev colour
   when used) is in `condLookup`, so the `condIdx >= 0` guards never fail and a rule death always means a genome gap.
4. **The "target taken" reproduction failure cannot happen.** `_findEmptyCells` returns cells that are empty in
   `writeColor`, and nothing changes between the search and the check, so `reproOutcome(i, 3)` never fires.
   *Checked by running* (`reproTargetTaken` = 0).
5. **In sync mode every newborn's move-to-front list does not start with its own colour.** Reproduction is queued
   only on a transition, so the parent's list already has the new colour at the front, while the child takes the
   parent's old colour (1.2, step 5). The child's own colour is at depth 1. If its first transition is to the colour
   at the front, it is a colour change that earns 0 energy. In async mode the child's colour equals its list front.
   *Checked by running*: every sync-mode birth, no async-mode birth.
6. **Positive insertion and local atrophy use this tick's encounters.** `globalEncountered` is cleared at the start
   of the tick and filled in the compute pass that precedes reproduction. The comments in `params.js`
   (`positiveRate`: "absent rules that caused deaths last tick") describes this loosely: it is any encounter
   (fatal or not) earlier in the same tick. `FGEA.MEASURES` (`gainedPositive`, `lostAtrophy`) now says "same tick". The comment on `globalEncountered` in `hexca.js` already notes that it covers all encounters.
7. **Coherence-bonus energy is not in the instrumented energy.** `instr.transition` records the move-to-front depth
   only. With `coherenceBonus > 0`, `energyShare` no longer accounts for all reproduction energy (the registry text
   "exact accounting" holds for the default `coherenceBonus = 0`).
8. **Stats draws random numbers** (1.6). Not a bug, but the headless runner, the experiments and the checkpoints all
   have to respect it.
9. **Colour relabeling is an exact symmetry of the deterministic update, and a symmetry in distribution of the
   rest.** `test-fgea.js` relabels a whole simulation state (colours, genomes, move-to-front lists, fired flags),
   steps it with mutation and random death turned off, and gets the relabeled original back. With mutation on, a
   draw `randomInt(n)` gives the same colour index in both labelings, so the symmetry holds in distribution, not draw
   by draw. Founders' move-to-front lists are `[own colour, other colours in increasing order]`, so swapping two
   non-own colours changes the energy of a founder's first transitions; the initial state is symmetric only in
   distribution of colours, not in this ordering. Cross-run relabeling (`FGEA.colourSpace`) treats runs as
   equivalent up to relabeling, which is exact for the update rule and approximate for the first generation.

---

## 3. Instrumentation

`instrumentation.js` defines `RuleInstrumentation`. It is attached with `sim.attachInstrumentation()` (headless)
or by setting `hexca.instr`; when `hexca.instr` is `null` (the default, and always in the browser) none of the hooks
is called. `index.html` does not load `instrumentation.js`.

### 3.1 Guarantees

- The hooks never call `Math.random`, never write simulation state (colours, genomes, counters, move-to-front
  lists, fired flags, ids, birth ticks) and do not change the update order. They read `hexca.genomes`,
  `hexca.firedSelf`, `hexca.birthTick`, `hexca.tick`, `hexca.color` and `hexca.currentStats`.
- An instrumented run is therefore the same simulation as an uninstrumented one with the same seed.
  `analysis/test-fgea.js` checks this bit for bit by stepping an instrumented and a plain simulation side by side.
- Counters are `Float64Array` (per-window), so long windows cannot overflow. Per-cell lifetime encounter counts are
  `Int32Array`.

Instrumentation v2 adds executions by organism generation, first executions per organism, the share of its
genome an organism executed, lifespan-stratified outcome counts and the inheritance split by parent execution
(`record.ext` and four fields); see [FUNCTIONAL-ACTIVITY.md](./FUNCTIONAL-ACTIVITY.md) for definitions, the
audit of what historical exports can and cannot show, and the verified replay (`analysis/replay.js`).

### 3.2 What is counted, and where

Per-condition fields (one value per condition per window; names as in `RuleInstrumentation.CONDITION_FIELDS`):

| Field | Counted in | Meaning |
|---|---|---|
| `exposure` | `encounter` (compute pass, before the rule is applied) | encounters with the condition by living cells, carriers or not |
| `distinctExposed` | `encounter` | organisms that met the condition at least once this window (per-cell flag, reset each window and at birth) |
| `activation` | `encounter`, when the genome has a rule | executions |
| `distinctActivators` | same | organisms that executed it at least once this window |
| `fatal` | `encounter`, no rule | rule deaths on this condition |
| `transition` | `transition` | executions that changed the colour |
| `energy` | `transition` | move-to-front energy earned by those executions |
| `trigger` | `queued` | executions that queued a reproduction |
| `trigSuccess`, `trigNoSpace`, `trigParentDied` | `reproOutcome` | what happened to the reproduction queued by this condition's execution |
| `randomDeathAfter` | `randomDeath` | executions followed by a random death in the same tick |
| `followed` | `encounter` on the next tick | executions whose organism was processed again on the next tick |
| `ruleDeathNext` | same | …and then died a rule death |
| `carrierTicks` | `endTick` | living carriers summed over the window's ticks |
| `transmissions` | `inherit` | births where the parent carried the rule |
| `unchanged`, `outputChanged` | `inherit` | child kept the same output / has a different output |
| `lostPoint`, `lostAtrophyLocal`, `lostAtrophyGlobal` | `inherit` | child lost the rule, by mechanism `mech` 1 / 2 / 3 |
| `gainedPoint`, `gainedPositive` | `inherit` | parent lacked it, child has it, by point mutation / positive insertion |
| `pointEvents` | `inherit` | point-mutation draws on this condition (including no-op reassignments) |
| `carriedDeaths`, `carriedOffspring`, `carriedReproduced`, `carriedLifespan` | `died` | completed lifetimes of organisms that carried the rule at death: count, offspring, count with ≥ 1 offspring, ticks lived |
| `firedDeaths`, `firedOffspring`, `firedReproduced`, `firedLifespan` | `died` | the same for organisms that executed the rule at least once in their life (`firedSelf`) |

Also per window: `output` (executions by condition × output colour), and at the end of the window `carriers` and
`carrierOut` (living carriers per condition and per condition × output; kept exact by `_addCarrier` at every birth
and death, and recomputed by `recount()` after an experiment edits genomes).

Scalars per window (`SCALAR_FIELDS`): `ticks`, `liveTicks`, `births`, `ruleDeaths`, `randomDeaths`, `deaths`
(completed, uncensored lifetimes), `censoredDeaths`, `offspringOfDead`, `reproducedDead`, `lifespanDead`,
`transitions`, `energy`, `reproQueued`, `reproSuccess`, `reproNoSpace`, `reproParentDied`, `reproTargetTaken`.

Notes on attribution:

- The **trigger** is the execution whose energy crossed the threshold; the energy that got the organism there came
  from many earlier executions (`energy`). The queue entry remembers its trigger condition in `trigCond[cell]`
  until `reproOutcome`.
- **`ruleDeathNext`** attributes a rule death to the condition the organism executed on the previous tick
  (`lastCond`). The next condition depends on the output colour and on neighbours, so this is an association.
- **Outcome fields are per completed lifetime and are written when the organism dies** (`died`, called before the
  cell is cleared). An organism's lifetime fields go to the window in which it died.

### 3.3 Censoring

- **Right-censoring:** organisms alive at the end of a window (or of the run) contribute nothing to the outcome
  fields until they die. Long-lived lineages alive at the end are under-represented.
- **Left-censoring:** if instrumentation is attached after tick 0 (every experiment, which attaches after restoring
  a checkpoint), the organisms alive at attach have unknown earlier history (`censored[cell] = 1`). Their deaths are
  counted in `censoredDeaths` only, not in any outcome field, and their lifetime encounter profiles are flagged.
  Their descendants are not censored. `run.js` attaches at tick 0, so nothing is censored there.

### 3.4 Windows and storage

`flush()` returns the window's counters as plain arrays (`{tickStart, tickEnd, liveEnd, fields, scalars, output,
carriers, carrierOut}`), zeroes them and clears the per-window organism flags. `run.js` calls it at every reporting
sample, after `hexca.update()` and `stats.update()`, so a record with `tick = T` covers the updates for ticks
`tickStart … T−1` and its `carriers` describe the population at the start of tick T, matching the genome snapshot
at T.

`profiles()` returns, for every living organism, its lifetime encounter counts per condition (sparse
`[c, count, …]`), offspring so far and the censored flag. For a living organism every encounter was an execution
(a missing rule would have killed it).

---

## 4. Data architecture

### 4.1 Files in a run directory (`run.js`)

| File | When | Content |
|---|---|---|
| `run.json` | end of run | `format: "hex-ca-run-v1"`, seed, ticks, stop reason, quiet thresholds, params, conditions, snapshot file name, sample count. New: `instrumented`, `activityFile`, `profileFile`, `profileEvery`, `checkpoints` (`[{tick, file}]`), `historyTicks` (null if uncapped), `software` (`analysisVersion`, Node version) |
| `samples.json` | every 10 samples and at the end | per-sample metrics (see `analysis/README.md`). New field: `effFounders` (inverse Simpson index of founder shares) |
| `genome-snapshots.jsonl.gz` | every sample | each unique living genome once with its count, most common first |
| `activity.jsonl.gz` | `--instrument`, every sample | one instrumentation window per line (3.4) plus `tick` |
| `profiles.jsonl.gz` | `--instrument`, every `--profileEvery` samples | `{tick, columns, rows}`; columns `organismId, founderId, birthTick, genomeIndex, offspring, censored, encounters`. **`genomeIndex` is the row of that tick's genome snapshot**, so genomes are not repeated |
| `lineage-genomes.hxlg` | `--lineageGenomes` | organism log + series (1.4) |
| `checkpoints/tick-T.hxck` | `--checkpointEvery` / `--checkpointAt` | resumable state (4.2) |
| `lineages.json`, `genealogy.json`, `grids.json` | as before | unchanged |

All `.jsonl.gz` files are written one gzip member per line (`storage/local.js` `appendJsonl`), so they are
append-only and a partial run is readable; `--plainSnapshots` writes them uncompressed. `readJsonl` reads either.

Sizes and timing, from `analysis/runs/f/f1` (seed 1, 40,000 ticks, default grid and parameters, `--instrument
--lineageGenomes --checkpointEvery 10000`, Node 24): 250 s for the run, 6.4 million organisms; `activity.jsonl.gz`
0.67 MB (about 17 KB per sample), `profiles.jsonl.gz` 0.17 MB (4 profile ticks), `genome-snapshots.jsonl.gz`
2.4 MB, `samples.json` 0.28 MB, `lineage-genomes.hxlg` 214 MB, each checkpoint 4.7 MB, `fgea-bundle.json` 6 MB.
The `.hxlg` dominates; it grows by roughly 150 organisms per tick. `fgea.js analyze` on that directory took about
3 minutes (on a machine running other jobs) and found change points at ticks 11,000 (support 100%) and 33,000 (93%).

### 4.2 Checkpoints (`analysis/checkpoint.js`)

Format `hex-ca-checkpoint-v1`: `"HXCK"`, u32 version, u32 header length, header JSON, padding, typed sections (same
layout as `.hxlg`). Sections: the HexCA arrays `color, ancestorId, organismId, parentId, birthTick, genomes, counter,
genomeSize, mtf, firedSelf, firedParent, encounterCount` and `rs.Pprev`. Header: tick, n, ncond, grid size,
`useHistory`, conditions, next ids, encounter totals, **RNG state**, params, the Stats period accumulators,
`_snapCountdown`, `hasPrev`, plus `sourceRun` and `seed` from `run.js`.

`restore(sim, ckpt, {rngState})` loads this into a freshly built sim. Without `rngState` the run continues exactly
as the source run did (the `exact` arm of an experiment checks this); with a number it continues with that RNG state.
`nextColor`, `prevColor` and `globalEncountered` are rebuilt at the start of each tick and are not saved. The organism
log is not saved: after a restore the log is disabled (ids keep counting), so experiments have no genealogy. The
instrumentation state is not saved; experiments attach a new instance (everything alive is left-censored).

### 4.3 Analysis outputs

**Bundle** (`node analysis/fgea.js analyze`, `format: "fgea-bundle-v1"`), default `<runDir>/fgea-bundle.json` or
`<file>.fgea-bundle.json`:

| Key | Content |
|---|---|
| `meta` | run id, seed, params, ticks, stop reason, `instrumented`, `sources` (input file names with SHA-256), `analysisConfig` (every option used), `software` (`analysisVersion`, Node), reporting period, grid cells, `notes` (what is missing and why) |
| `n, ncond, useHistory, conditions, ruleLabels, prior` | rule space; `prior` = initial-genome probability per condition |
| `availability` | which analyses the inputs support (`populationSeries`, `activation`, `outcomes`, `mutationMechanisms`, `profiles`, `genealogy`, `snapshots`, `presenceSeries`, `exposureSeries`) |
| `series` | aligned per-sample metric series (6.4) |
| `activity` | the activity records in columnar form (fields flattened sample × condition) |
| `ruleTable` | Component A table (whole run), with genealogy columns merged when available; `legacyPresence` for uninstrumented runs |
| `evolution` | Component B |
| `functional` | Component C |
| `phases` | Component D |

CSV tables are written next to it unless `--noCsv`: `.rules.csv`, `.evolution.csv`, `.series.csv`,
`.transitions.csv`, `.pairs.csv`.

**Cross-run** (`node analysis/fgea.js compare`, `format: "fgea-cross-run-v1"`, default `fgea-cross-run.json` in the
current directory): `inputs` (bundle names and SHA-256), `runs` (per-run summary: final label, phase shape, threshold
sequence, robust transitions, top rules by prevalence, activation and energy, diversity at the end), `comparison`
(pairwise similarities, canonical relabeling per run, rule recurrence, variation), `byPhase` (the same comparison
within groups of runs with the same final phase shape), or `note` if fewer than two instrumented bundles.

**Experiment** (`node analysis/experiment.js`, `format: "fgea-experiment-v1"`, in `--out`): `config` (checkpoint path
and SHA-256, checkpoint tick, source run and seed, params, rules and their labels, target, arms, seeds, ticks,
`addBackAfter`, target phase and its source, randomness statement), `replicates` (per arm and seed: series and
metrics), `summary` (per-arm distributions and per-metric paired effects), `conclusions` (plain-text lines), plus
`replicates.csv`. The experiment re-hashes the checkpoint at the end and fails if it changed.

### 4.4 Reproducibility record

A result can be traced to its inputs through: the seed and full parameter set (`run.json`, `samples.json`,
checkpoint header), the software record in `run.json` and bundles (`FGEA.VERSION`, Node version, git commit of the
checkout, whether the working tree had uncommitted changes, and a SHA-256 of the simulation source files), the
analysis version in cross-run and experiment files, the SHA-256 of every input file a bundle, cross-run file or experiment read, and the complete
analysis configuration (`meta.analysisConfig`, experiment `config`). All analysis randomness (sampling, bootstrap,
null shuffles) uses a seeded generator (`FGEA.mulberry32`, `--seed`). Remaining gaps: a browser `.hxlg` export
carries no seed, and experiment files record the analysis version but not the git commit (the checkpoint's SHA-256
and the source run's `run.json` identify the starting state).

### 4.5 Backward compatibility

`fgea.js analyze` uses whatever a run has and records it in `availability` and `meta.notes`:

- **Old run directories** (no `activity.jsonl.gz`): population, colour, genetic-diversity and lineage series and
  the phase analysis work; the rule table has only end-of-run presence (`carrierShareEnd`, from `samples.json` `P`)
  and encounter rates (`enc`), with the per-sample `P` and `enc` kept in `legacyPresence`. `effFounders` is missing
  in older `samples.json` and that metric is dropped. No activation, outcomes, mutation mechanisms or functional
  similarity. Component B works if the run has a `.hxlg` (or one is given with `--hxlg`).
- **Browser `.hxlg` exports** (`node analysis/fgea.js analyze file.hxlg`): genealogy-based evolution (Component B),
  and if the file was exported with its stats series, population and colour series and phases. Sample ticks are
  rebuilt as `(i + 1) · reportingPeriod`, random deaths and genetic-diversity series are absent, and the seed is
  unknown. No activation, outcomes or functional similarity.
- Existing tools (`lineage-explorer.html`, `genome-cluster-explorer.html`, `analyze.js`, `endpoints.js`,
  `clusters.js`, …) read the same files as before; nothing they read changed format.

---

## 5. Measurements

Every number the analyzer reports is described in the registry `FGEA.MEASURES` in `analysis/fgea-core.js`. The
tables below are generated from it. "Kind" says what sort of evidence a number is.

<!-- measures:start -->
Generated from `FGEA.MEASURES` (fgea-1.0.0) by `node analysis/measures-doc.js`. Do not edit by hand; run `node analysis/measures-doc.js --write` after changing the registry.

#### Observed — counted directly by the simulation or read from exported state

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Carriers** (`carriers`) | Living organisms whose genome has a rule for the condition (any output). | Exact count kept by the instrumentation (incremented at each birth, decremented at each death); value at the end of the window. | activity.jsonl (--instrument) or genome snapshots | None. | Says nothing about whether the rule is ever used. |
| **Unique genomes carrying** (`uniqueGenomes`) | Distinct exact genomes in the population that contain the rule. | From the genome snapshot at the sample tick: unique genomes with a non-empty entry at the condition. | genome-snapshots.jsonl.gz | None. | — |
| **Exposure (encounters)** (`exposure`) | Times a living organism was in the rule's neighbourhood condition, whether or not it carried the rule. | Counted for every living cell every tick, in the compute pass, before the rule is looked up. | activity.jsonl | Each living cell encounters exactly one condition per tick. | Exposure is not activation: non-carriers die on exposure. |
| **Distinct organisms exposed** (`distinctExposed`) | Organisms that met the condition at least once in the window. | Per-organism flag, reset each window and at birth. | activity.jsonl | None. | — |
| **Activations (executions)** (`activation`) | Times the rule was actually executed: the organism met the condition, had the rule, and its next colour became the rule's output. | Counted in the compute pass at the moment the genome entry is applied. | activity.jsonl | In this automaton a carrier that meets the condition always executes the rule; there is no other way for a rule to fire. | Activation is not benefit: it records use, not effect. |
| **Distinct organisms executing** (`distinctActivators`) | Organisms that executed the rule at least once in the window. | Per-organism flag, reset each window and at birth. | activity.jsonl | None. | — |
| **Output distribution** (`outputs`) | Executions by output colour: the state change that followed activation. | Counted per output at execution. | activity.jsonl | — | Different carriers can map the same condition to different outputs; this mixes them. |
| **Energy contribution** (`energyShare`) | Share of all reproduction energy in the window earned by executions of this rule. | energy / Σ energy, where energy per transition = depth of the new colour in the cell's move-to-front list (hexca.js). | activity.jsonl | Exact accounting of the energy that drives reproduction when coherenceBonus = 0 (the default); coherence-bonus energy is not attributed to rules. | Energy accounting is not a counterfactual: without the rule the organism would have died or done something else. |
| **Reproduction triggers** (`trigger`) | Executions that pushed the organism's energy across a reproduction threshold (queued a reproduction). | Counted when the queue entry is created; trigSuccess/NoSpace/ParentDied record what happened to that attempt. | activity.jsonl | The trigger is the last of many energy-earning executions. | The trigger rule did not "cause" the reproduction alone; see energy contribution. |
| **Random deaths after execution** (`randomDeathAfter`) | Executions followed by a random death in the same tick. | Counted at the pDeath draw. | activity.jsonl | pDeath is independent of rules. | Not an effect of the rule (control quantity: should track activation × pDeath). |
| **Fatal encounters (rule deaths)** (`fatal`) | Encounters by organisms that lacked the rule — each one killed the organism (death on no-match). | Counted in the compute pass. | activity.jsonl | — | — |
| **Gains by point mutation** (`gainedPoint`) | Births where the child gained the rule by random reassignment (mutationRate). | Instrumented mutation branch. | activity.jsonl | — | — |
| **Gains by positive insertion** (`gainedPositive`) | Births where the child gained the rule by positive insertion (condition met by some living cell earlier in the same tick, positiveRate). | Instrumented mutation branch. | activity.jsonl | — | — |
| **Losses by atrophy** (`lostAtrophy`) | Births where the child lost a rule the parent had never executed (use-dependent atrophy). | Instrumented mutation branch (local = condition met by some living cell earlier in the same tick; global = not met). | activity.jsonl | Atrophy protects only rules the parent itself executed: hexca.js copies firedParent from the parent's own firedParent, which is never set, so grand-parental use does not protect a rule. | Retention of executed rules is partly mechanical (atrophy protection), not only selection. |
| **Losses by point mutation** (`lostPoint`) | Births where the child lost the rule by random reassignment to "no rule". | Instrumented mutation branch. | activity.jsonl | — | — |
| **Executions** (`executions`) | Times the rule was applied: a living organism met the condition and its genome had an entry for it, so its next colour became the rule's output. | Counted in the compute pass of hexca.js at the moment the genome entry is applied (instrumentation.js encounter()). | activity.jsonl (run.js --instrument or analysis/replay.js) | None. | Not derivable from genome presence, genome snapshots or the .hxlg: those record which rules organisms carried, not which they used. |
| **Distinct organisms executing** (`distinctBounds`) | How many different organisms executed the rule. Exact inside one recording window; over several windows the exact number lies between the bounds shown. | Lower bound = max(largest single-window count, organisms whose first-ever execution of the rule fell in the range); upper bound = sum of the per-window counts (an organism executing in k windows is counted k times). | activity.jsonl (v2 for the first-execution count) | Per-organism flags reset at birth and at each window boundary. | The exact count over arbitrary ranges would need per-organism event logs, which are deliberately not kept. |
| **Opportunities (encounters)** (`opportunities`) | Encounters with the condition by any living organism. An encounter is the only way a rule can be selected: each organism meets exactly one condition per tick (a deterministic table lookup, no competing matches). | Counted for every living cell every tick, before the genome is consulted. | activity.jsonl | None. | Activation per opportunity is 1 for carriers by construction; it is not an informative rate here. |
| **Share of the genome executed** (`genomeShareUsed`) | For organisms that died in the range: rules executed at least once during the life ÷ rules carried. Population value = Σ executed ÷ Σ carried; the histogram counts organisms by their own share (deciles). | At death, from the per-organism fired flags (hexca.js firedSelf) and the genome (instrumentation.js died()). | activity.jsonl (v2) | Completed lifetimes only; organisms alive at the end are not included. | Short-lived organisms meet few conditions, so their share is low regardless of the rules. |
| **Mean generation of executors** (`meanExecGeneration`) | Average generation (founders = 0, child = parent + 1) of the organisms performing the executions. | Σ generation over executions ÷ executions; generation tracked per cell by the instrumentation from births. | activity.jsonl (v2) | Unknown (n/a) when instrumentation was attached mid-run. | — |
| **Executions by generation** (`executionsByGeneration`) | Executions grouped by the generation of the executing organism, in bins of genBin generations. | Per-window sparse counts (bin, condition) summed over the range. | activity.jsonl (v2) | A generation bin spans many ticks and windows; bins near the edges of the range are partial. | — |
| **Fidelity: parent executed vs not** (`fidelitySplit`) | Share of transmissions in which the child kept the parent's output, split by whether the parent executed the rule in its own life. | At reproduction, from the parent's fired flag for that condition (instrumentation.js inherit()). | activity.jsonl (v2) | None. | A difference is partly mechanical: atrophy can only remove rules the parent never executed (hexca.js), so lower fidelity for unexecuted rules is built into the engine, not evidence of selection. |

#### Derived — arithmetic on observed counts (ratios, sums over windows)

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Prevalence** (`prevalence`) | Average share of the living population carrying the rule over the window. | carrierTicks / liveTicks: carriers summed every tick ÷ living organisms summed every tick. | activity.jsonl | Time-averaged; a rule that sweeps late in the window is under-represented relative to its end value. | Presence is not activation and not benefit. |
| **Initial-genome prior** (`initialPrior`) | Probability a founder genome carried the rule at tick 0. | genomeP + (1 − genomeP)·n_dead/6 (hexca.js _generateRandomGenome). | run parameters | Founders draw each rule independently. | Rules with prior 1 (6 empty neighbours) are present at the start by construction; their prevalence is not evidence of selection. |
| **Exposure rate** (`exposureRate`) | Encounters per living organism-tick. | exposure / liveTicks. | activity.jsonl | None. | — |
| **Exposure-adjusted activation** (`coverage`) | Share of encounters with the condition that were met by carriers (and therefore executed). | activation / exposure. The complement is the share of encounters that killed a non-carrier (fatal / exposure). | activity.jsonl | Because carriers always execute, this equals the carrier share among exposed organisms, weighted by encounters. | Not a per-carrier probability of use (always 1 here). |
| **Activations per carrier-tick** (`usageRate`) | How often a carrier uses the rule per tick of carrying it — activation relative to carriers' lifetimes. | activation / carrierTicks. | activity.jsonl | Carrier-ticks are counted at the end of each tick. | — |
| **Colour-changing share** (`transitionShare`) | Share of executions whose output differs from the current colour (transitions earn energy; self-loops do not). | transition / activation. | activity.jsonl | — | — |
| **Trigger success rate** (`trigSuccessRate`) | Share of triggered reproduction attempts that placed an offspring. | trigSuccess / trigger. | activity.jsonl | — | Failure is mostly about space (no empty cell in reach), not the rule. |
| **Rule death on the next tick** (`ruleDeathNext`) | After executing the rule, the share of organisms that died on the following tick because they lacked a rule for the condition they then met. | ruleDeathNext / followed (followed = executions whose organism was alive and processed the next tick). | activity.jsonl | The next condition depends on the output colour and on neighbours that also changed. | Association only: neighbours and the rest of the genome decide the next condition too. |
| **Fidelity** (`unchangedRate`) | Share of transmissions where the child kept the same output. | unchanged / transmissions. | activity.jsonl or .hxlg | — | — |
| **Genetic distance** (`geneticDistance`) | Presence (rule in one genome only), output (both have it, different output) and fine (= presence + output) Hamming distances over all conditions. | Same definitions as the genome cluster explorer (GA.pairDist). | genomes | — | Counts never-encountered conditions too. |
| **Behavioural distance** (`behaviourDistance`) | Over conditions BOTH organisms actually met at least minExposure times: the share where their rules give different outputs. | Unobserved conditions are excluded, not counted as equal or different. Pairs sharing fewer than minShared observed conditions are reported as unobserved. | profiles.jsonl (--instrument) | An organism that met a condition executed its rule there, so output = behaviour. | Behaviour under conditions neither met is unknown. Same output under shared conditions does not imply the same mechanism elsewhere. |
| **Niche overlap** (`nicheOverlap`) | Jaccard overlap of the sets of conditions two organisms met. | \|A∩B\| / \|A∪B\| over encountered conditions. | profiles.jsonl | — | Shaped by location as much as by genome. |
| **Usage similarity** (`usageSimilarity`) | Cosine similarity of two organisms' encounter-frequency vectors. | cos(e_A, e_B). | profiles.jsonl | — | Driven by age and local environment. |
| **Functional signature** (`functionalSignature`) | The set of (condition → output) pairs an organism actually used ≥ minExposure times. | From lifetime encounter profiles. | profiles.jsonl | — | Organisms with short lives have small signatures; compare within similar ages. |
| **Functional diversity** (`functionalDiversity`) | Effective number of distinct (condition → output) behaviours executed in a window. | Hill number of order 1 (exp Shannon entropy) of executions by (condition, output). | activity.jsonl | — | Environment-dependent: a population in a full grid meets fewer conditions. |
| **Operational phase label** (`thresholdPhase`) | Colours above a share threshold (default 8%) and whether occupancy ≥ full threshold (default 95%), with short blips merged. | analysis/analyze.js definition, thresholds configurable; sensitivity across a grid of thresholds. | samples.json | Thresholds are conventions. | A threshold label is an operational classification, not proof of a phase transition. |
| **Rule-profile similarity** (`profileSimilarity`) | 1 − mean total-variation distance between two populations' per-condition output distributions (no rule + each colour), weighted by how much either population carries or uses the condition. | As analysis/endpoints.js; under every colour relabeling the best one is reported alongside the raw value. | snapshots or activity | — | High similarity can come from shared initial priors (6-empty rules) and shared constraints; compare with the null. |
| **Colour relabeling** (`relabeling`) | A permutation of colour labels applied to the condition's own colour, its neighbour counts and the rule output together. | FGEA.colourSpace (same mapping as analysis/colours.js); verified against the simulation in test-fgea.js. | conditions table | The update rule is exactly symmetric under relabeling (verified with mutation and random death off). Founder MTF lists put the own colour first, then the others in increasing label order, and mutation draws output labels directly, so with mutation on the symmetry holds in distribution, not draw by draw. | — |
| **Recurrence across runs** (`recurrence`) | Number of independent runs in which a (relabeled) rule is carried by ≥ the prevalence threshold. | After canonical relabeling (dominant colour → R). | bundles | — | Runs with different surviving colours may relabel ambiguously; ties are listed. |
| **Relative execution frequency** (`relFrequency`) | Share of all executions in the range that were executions of this rule. | executions / Σ executions. | activity.jsonl | None. | — |
| **Carried but rarely executed** (`dormant`) | Rules carried by at least the chosen share of the population on average, whose carriers executed them at most the chosen rate per carrier-tick (or never) in the range. | prevalence ≥ threshold and executions / carrier-ticks ≤ threshold. | activity.jsonl | Thresholds are settings, shown on the page. | Rarely executed is not useless: a rule met rarely may still matter when it is met. |
| **Effective number of active rules** (`effectiveActiveRules`) | Functional diversity of the population: Hill number of order 1 (exp of Shannon entropy) of the distribution of executions over conditions. | hill1(executions per condition). | activity.jsonl | None. | Counts how evenly use is spread, not which outputs are produced (see functional diversity for condition × output). |
| **Functional similarity** (`functionalSimilarity`) | Similarity of what two populations (ranges, stages) did: 1 − total-variation distance between their distributions of executions over (condition, output). | 1 − ½ Σ \|pA − pB\|. | activity.jsonl | Same rule space and colour labels. | Colour relabelling across runs is handled in the cross-run tab, not here. |
| **Genetic similarity** (`geneticSimilarity`) | Similarity of what two populations carried: 1 − mean over conditions of the absolute difference in carrier frequency (prevalence). | 1 − (1/ncond) Σ \|prevalenceA − prevalenceB\|. | activity.jsonl | Prevalence = carrier-ticks / live-ticks in the range. | Ignores which output is carried. |
| **Active rule sets of founder lineages** (`lineageActiveSets`) | For each founder lineage alive at a profile tick: rules executed by at least half of its living organisms (active set) and rules carried by at least half (present set); pairs compared by Jaccard index. | From per-organism lifetime encounter profiles (living organisms; every encounter of a living organism was an execution) and their genomes. | profiles.jsonl + genome lists | Lineages with at least 20 living organisms. | Late in a run often only one founder lineage survives; then there is nothing to compare. |

#### Association — compares groups of organisms; not evidence that a rule causes anything

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Reproduced \| executed** (`firedReproRate`) | Among organisms that died in the window and had executed the rule at least once in their life, the share with ≥1 offspring. | firedReproduced / firedDeaths (completed lifetimes only). | activity.jsonl | Completed lifetimes only: organisms still alive at the end are not counted (right-censoring); organisms alive when instrumentation started are excluded (left-censoring). | Not causal. Organisms that live longer execute more distinct rules AND have more time to reproduce, so executed-vs-not comparisons are confounded by lifespan. |
| **Reproduced \| carried, never executed** (`carriedNotFiredReproRate`) | Same, for organisms that carried the rule but never executed it. | (carriedReproduced − firedReproduced) / (carriedDeaths − firedDeaths). | activity.jsonl | As above. | As above. |
| **Reproduction association** (`reproAssociation`) | Difference in the share reproducing: executed minus carried-but-never-executed, with a 95% CI. | propDiff (normal approximation). | activity.jsonl | Lifetimes treated as independent. | A positive value means users of the rule reproduced more often, not that the rule made them. Lifespan confounds it; compare offspringPerTick. |
| **Offspring per lifetime-tick \| executed** (`offspringPerTick`) | Offspring per tick lived among organisms that executed the rule (rate, less sensitive to lifespan than the share reproducing). | firedOffspring / firedLifespan. | activity.jsonl | Completed lifetimes. | Not causal. |
| **Lifespan \| executed** (`survivalAssociation`) | Mean lifespan of organisms that executed the rule vs carried but never executed. | firedLifespan / firedDeaths vs (carriedLifespan − firedLifespan)/(carriedDeaths − firedDeaths). | activity.jsonl | Completed lifetimes. | Reverse causation: long-lived organisms meet more conditions, so they execute more rules. |
| **Reproduction difference, lifespan-matched** (`stratRepro`) | Difference in the share of completed lives that produced at least one offspring between organisms that executed the rule and organisms that carried it without executing it, compared within lifespan strata and pooled (Mantel–Haenszel). | Strata by lifespan (instrumentation lifeEdges, default 10, 30, 100, 300, 1000, 3000 ticks); MH weights n1·n0/(n1+n0); normal-approximation interval. | activity.jsonl (v2) | Lives treated as independent; the range is a set of recording windows (time is also held roughly fixed). | Not causal. Executing a rule requires meeting its condition, which depends on where and with whom the organism lived. Matching on lifespan removes the largest bias, not every bias. |
| **Offspring difference, lifespan-matched** (`stratOffspring`) | Same comparison for the mean number of offspring per completed life. | Mantel–Haenszel-weighted difference of stratum means. | activity.jsonl (v2) | As above. | Not causal; no interval (offspring counts are not binomial). |

#### Inferred — reconstructed from the family tree (depends on complete genealogy)

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Transmissions** (`transmissions`) | Parent→child births where the parent carried the rule. | From the instrumented mutation step, or from parent and child genomes in the .hxlg family tree. | activity.jsonl or .hxlg | — | — |
| **Independent origins** (`origins`) | Separate events that created a rule allele (condition + output): founders that carried it and mutations that introduced it. | Family-tree pass: an allele's origin is the most recent ancestor whose own genome change set it. | .hxlg (complete genealogy) | Genealogy is complete for the analysed ticks (--historyTicks not capped). | Two mutation origins of the same allele are convergent acquisition, not shared descent. Convergence flags require each copy to have ≥ minConvergentCarriers living carriers (default 1% of the living population): under mutation pressure almost every allele is re-acquired somewhere in a single organism. Alleles that two lineages both inherited from their random founder genomes are not counted as convergent. |
| **Allele persistence** (`persistence`) | How long an allele lineage lasted: from its origin's birth to the last death among organisms that inherited it unchanged. | Family-tree pass; alleles still carried at export are right-censored. | .hxlg | Complete genealogy. | Persistence is not selection: hitch-hiking and atrophy protection also preserve rules. |
| **Allele age in carriers** (`alleleAge`) | For living carriers, generations since the allele they carry arose. | generation(carrier) − generation(origin). | .hxlg | — | — |
| **Emergence events** (`emergence`) | Mutation origins of a rule (condition + output), classed at the child's birth: novel (no living organism carried that rule), independent (carried only by other founder lineages) or within lineage (already carried in the child's own founder lineage). | Streaming family-tree pass over organisms in birth order, keeping carrier counts of every rule per lineage among organisms alive at that birth. | .hxlg (complete genealogy) | Lineage = founder. Organisms alive at a birth = earlier in birth order and not dead before that tick (an organism dying at the birth tick still counts, as in the alive-at-tick definition: death ≥ t). | Identity is by state (same condition and output), not by descent: an independent emergence is a separate mutation that made the same rule, not a copy. Presence only: says nothing about execution, survival or reproduction. |
| **Origin depth** (`originDepth`) | How many generations one origin was passed down unchanged: deepest carrier's generation − the origin organism's generation. | Family-tree pass; every carrier's parent carries the same origin one generation earlier, so the origin reached every generation in between. | .hxlg | — | Depth counts generations of descent, not ticks. |
| **Rule history** (`ruleHistory`) | Per rule (condition + output): first and last tick and generation at which any organism carried it, the number of distinct generations observed, whether it is carried at export, carriers ever, times its living carrier count fell to zero (lost) and times it came back after that (reappearances). | Family-tree pass over all organisms (alive between birth and death). | .hxlg | Generations are counted from each organism's founder (founders = generation 0). | A reappearance is a new origin of the same rule after every carrier had died: a re-emergence, never a survival through the gap. |
| **Rule age vs carrier age** (`ruleAge`) | Rule age = export tick − first tick any organism carried the rule (rules carried at export). Carrier age = mean over living carriers of export tick − carrier's birth. | Rule histories from the family-tree pass. | .hxlg | — | An old rule can be carried only by young organisms: rule age is not genome age. |
| **Lineage distance** (`lineageDistance`) | Generations from each organism up to their most recent common ancestor (summed), and that ancestor's age. | Walk both parent chains in the .hxlg. | .hxlg of the same run | Complete genealogy. | Different founders = no common ancestor in the record (∞). |

#### Statistical — a model-based detection (change points, trends, nulls)

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Change point** (`changePoint`) | A sample tick where the mean of the standardised measurement vector shifts. | Exact optimal partitioning (least-squares segment cost) with penalty β·d·log(T) and minimum segment length; each metric standardised by its robust noise scale (MAD of first differences). | samples.json (+ activity.jsonl for functional metrics) | Piecewise-constant means with roughly independent noise. Real series are autocorrelated, so a low β over-segments. | A change point is not by itself a dynamical phase transition; check robustness across β, segment length and metric sets. |
| **Transition robustness** (`robustness`) | Share of detector configurations (β × min segment × metric set) that place a change point within ±tolerance samples. | Configurations are listed in the result; tolerance is configurable. | samples.json | The configuration grid spans "reasonable" choices; a different grid changes the number. | — |
| **Lead/lag** (`leadLag`) | When each measurement first departs from its pre-transition baseline (\|z\| > zCrit for k consecutive samples), relative to the transition tick. | Baseline mean and robust SD from the pre-window. | samples.json, activity.jsonl | Baseline is stationary. | Temporal precedence is not causation. |
| **Null similarity** (`nullSimilarity`) | Similarity expected if the runs shared only coarse structure: each run's condition labels shuffled within classes of equal (own colour, empty-neighbour count). | Seeded permutations applied after the best relabeling found for the observed pair (the relabeling is not re-optimised per null draw, so z is somewhat optimistic); observed similarity is reported as a z-score against them. | profiles | The shuffle preserves prior-driven structure. | A high z rules out only this null. |

#### Experimental — difference between intervention and control simulations

| Measure | What it is | How it is computed | Requires | Assumptions | Cannot establish |
|---|---|---|---|---|---|
| **Ablation effect** (`ablationEffect`) | Difference between ablation and control replicates (same seeds) in an outcome. | Per-replicate values, mean difference, seeded bootstrap 95% CI over replicates, and how many replicate pairs moved in the same direction. | experiment.json | Replicates are paired by seed only: an intervention changes random-number consumption, so paired runs diverge immediately and are not matched trajectories. | One run or one seed is not evidence. Removing a rule also lowers genome size, which lowers the reproduction threshold (k·genomeSize): effects mix rule loss and threshold change. |

<!-- measures:end -->

---

## 6. Analyses and how to read them

### 6.1 Component A — rule activity

`FGEA.aggregateActivity` sums the activity records whose window lies entirely inside a tick range (carriers are
taken from the last record), and `FGEA.ruleActivityTable` turns the sums into one row per condition: presence
(`carriers`, `carrierShareEnd`, `prevalence`, `majorityOutput`, `outputAgreement`, `uniqueGenomes`, `initialPrior`),
exposure, activation (`coverage`, `usageRate`, `activationShare`, `fatalShare`, `transitionShare`, `outputs`),
energy and reproduction triggers, next-tick rule death, random deaths after execution, outcome associations, and
inheritance mechanisms. `FGEA.activitySeries` gives any of these per sample.

Reading it:

- Separate the four levels: **carried** (in the genome), **exposed** (the condition occurred), **executed** (a
  carrier met it), and **associated with an outcome**. A rule can be carried by everyone and never executed (the
  condition does not occur in that phase), or executed constantly by few carriers.
- `coverage` = activation / exposure is the share of encounters that were by carriers. Its complement is the share
  that killed a non-carrier. It is not a per-carrier probability of use (always 1).
- `energyShare` and `trigger` describe the reproduction accounting exactly (with `coherenceBonus` = 0). They are not
  counterfactual: without the rule the organism would have died on that encounter, which is a different effect
  from "losing that energy".
- Compare `prevalence` with `initialPrior`. Rules for conditions with many empty neighbours start in nearly every
  founder genome, so their prevalence early in a run is the prior, not selection.
- **Outcome associations and the lifespan confound.** `firedReproRate` vs `carriedNotFiredReproRate`
  (`reproAssociation`) compares completed lifetimes of organisms that executed the rule with those that carried it
  but never did. Organisms that live longer meet more distinct conditions, so they execute more rules, and they
  also have more time to accumulate the `k · genomeSize` energy needed to reproduce. Almost every rule therefore
  shows a positive association, and the size of the association grows with how rarely the condition occurs.
  `offspringPerTick` (offspring per tick lived) and `survivalAssociation` make the confound visible but do not
  remove it: the first reproduction needs a minimum age, so short lives have zero offspring regardless of rules.
  Treat these columns as screening for rules to test in an experiment, never as evidence that a rule helps.
- `FGEA.priorityScores` is an optional composite (mean percentile rank of prevalence, activation share, coverage,
  energy share, reproduction association, fidelity and recurrence, where available). Its components are always shown
  beside it. It ranks rules worth investigating; it is not a measure of importance.

### 6.2 Component B — rule evolution (genealogy)

`FGEA.evolutionFromLog` makes one forward pass over the organism log per condition (parents precede children), so
every organism's allele at that condition and the **origin** of that allele (the most recent ancestor whose own
delta set it) are reconstructed. Per condition it reports transmissions, fidelity (`unchangedRate`), losses, gains,
output changes, number of origins (founder vs mutation), origins still carried, maximum spread of one origin,
**persistence** (origin birth to last death among organisms that inherited it unchanged; computed over extinct
origins only, so alleles still carried are right-censored and excluded), allele age among living carriers, and
**convergence** (an output with ≥ 2 independent living origins, and whether those come from different founders).
It also reconstructs carriers per condition at every sample tick from birth and death records
(`evolution.reconstruction`) and per-window series. `FGEA.evolutionPatterns` adds conservation, genome-size and
net-gain trends (Mann–Kendall with Sen's slope), repeated acquisition (≥ 3 mutation origins with spread ≥ 20),
repeated loss and convergent alleles; `FGEA.founderDivergence` compares mean fine distance within vs between founder
lineages among up to 400 organisms alive at export.

Reading it:

- **Rule persistence is partly mechanical.** Use-dependent atrophy (1.3) deletes only rules the parent never
  executed. Executed rules are lost at `mutationRate/2` per transmission, unexecuted ones at about 5× (condition met
  somewhere) to 20× (not met) that rate. Rules for conditions that occur often are also re-gained by positive
  insertion, whether they help or not. So "frequently executed rules persist" is expected from the mutation operator
  with no selection at all. Compare observed fidelity and loss rates with these mechanical expectations, and use
  the instrumented `lostAtrophyLocal`/`lostAtrophyGlobal`/`lostPoint` split, before attributing persistence to
  selection. Atrophy protection covers only the parent's own use (finding 1).
- Genealogy counts (`fidelityGenealogy`) and the instrumented mechanism counts measure the same transmissions from
  two sources; for a run with both they should agree for the ticks the genealogy covers. Only the instrumentation
  separates point mutation from positive insertion and local from global atrophy.
- Two origins of the same allele are convergent acquisition, not shared descent. Persistence and spread are not
  selection: hitch-hiking with a successful lineage preserves every rule it carries.
- Statistics cover only ticks the genealogy covers (`--historyTicks` caps it; the bundle notes this).

#### Rule origins and persistence

`FGEA.GenealogyStream` computes the allele-origin columns above, plus the rule histories, emergence events and
distributions below, in one pass over organisms in birth order. It holds only the organisms alive at the current
birth and the origins they carry, never the history. The same code runs in three places, and the tests check that
they give the same numbers as `evolutionFromLog`:
- the page, when it reads a `.hxlg`;
- the `origins` stage of `prepare.js`, which writes `aggregates/origins.json`;
- `fgea.js analyze` in memory.
The results are in `bundle.evolution.origins`. The page shows them in the Rule evolution tab under
"Rule origins and persistence".

The definitions reuse those of `evolutionFromLog`:

- **Rule.** A rule is a condition together with an output. Two organisms carry the same rule when their genomes hold
  the same output for that condition. This is identity by state.
- **Origin.** An origin is the organism whose own genome change set the rule; a founder is the origin of every rule
  it starts with. A child whose allele equals its parent's inherits the parent's origin, so organisms sharing an
  origin are related by descent. In the `.hxlg` a delta is written exactly when the child's allele differs from its
  parent's, so "new origin" and "delta" are the same event.
- **Lineage.** A lineage is everyone descended from the same founder (`ancestorId`). Founder genomes are random and
  independent, so different lineages are unrelated by descent.
- **Alive at a birth.** An organism is alive at a birth if it comes earlier in birth order and is not dead before
  that tick. An organism dying at the birth tick still counts, as in the alive-at-tick rule: `death ≥ t`. A parent
  is always alive at its child's birth; this was checked on the exports.
- **Emergence events** (`events`, per window × condition; per rule in `novelEmergences`, `independentEmergences`
  and `withinLineageEmergences`). Each mutation origin is classed when the child is born:
  - **novel:** no living organism carried the rule;
  - **independent:** only other lineages carried it, so the same rule was made again in an unrelated lineage. This
    is convergence, not inheritance;
  - **within lineage:** the child's own lineage already carried it, for example through a back-mutation or a cousin
    that has it.

  Founder origins are not mutations and are not counted. Events are counts, not rates: more births give more
  mutations.
- **Rule history** (`rules[]`, one per condition and output that any organism ever carried):
  - `firstTick` and `firstGeneration`: the earliest carrier;
  - `lastTick`: the last death of a carrier, or the export tick if the rule is still carried;
  - `lastGeneration` and `durationTicks = lastTick − firstTick`;
  - `generationsObserved`: the number of distinct generation numbers with at least one carrier. Generations count
    from each organism's own founder, so lineages are mixed;
  - `presentAtEnd` and `carriersAtEnd`;
  - `carriersEver`: all carriers, dead or alive;
  - `founderOrigins` and `mutationOrigins`;
  - `timesLost`: how many times the count of living carriers fell to zero;
  - `reappearances`: new origins after such a loss. A reappearance is a re-emergence, never survival through the
    gap;
  - `aliveOrigins`, `aliveFounderLineages`, `lineages` and `mutationLineages` at export, with the same thresholds
    as the convergence columns.
- **Rule age vs carrier age.** For rules carried at export, `ruleAgeTicks` is the export tick minus `firstTick`,
  and `meanCarrierAgeTicks` is the mean age (export tick − birth) of its living carriers. An old rule carried only
  by young organisms has been passed down, or made again, many times. Rule age is not genome age.
- **Persistence and depth distributions**, in log₂ bins (bin `j` holds values `2^j − 1 … 2^(j+1) − 2`), per
  condition and summed:
  - `persistenceLog2`: lifetimes of extinct origins, from the origin's birth to its last carrier's death. Origins
    still carried at export are right-censored and left out, as for `persistenceMedian`;
  - `depthLog2`: for every origin, how many generations it was passed down unchanged. Each carrier's parent carries
    the same origin one generation earlier, so an origin reaches every generation between its origin organism and
    its deepest carrier.
- **Frequency across stages.** `reconstruction.carrierOut` gives the living carriers of each rule at each sample
  tick. The page divides it by the living population and compares two ticks, for example the start and end of an
  operational phase.

These quantities stay separate on purpose:

| question | quantity | from |
|---|---|---|
| Is the rule in genomes? | carriers, carrier share | genealogy (presence) |
| Was it copied from the parent? | transmissions, fidelity, origins, depth | genealogy (inheritance) |
| How long did it last? | persistence, rule history, losses, reappearances | genealogy (persistence) |
| Did it arise more than once? | emergence events, convergence columns | genealogy (independent emergence) |
| Was it used? | exposure, activation, outcomes | instrumentation only (Component A, `--instrument`) |

Limitations:
- None of these quantities say that a rule was executed, helped survival or caused reproduction. Execution comes
  only from an instrumented run's activity records, which these statistics never read.
- Persistence is partly mechanical (see above), and hitch-hiking keeps every rule of a successful lineage.
- Identity is by state, per single rule. Recurring **combinations** of rules, or similar genome **structures** in
  unrelated lineages, are not detected here. Genome-level similarity within vs between lineages is
  `founderDivergence`, and similarity across runs is Component E.
- In runs whose founders carry random full genomes, almost every rule is present at tick 0. Its `firstTick` and
  rule age then reflect the founders, and new rules show up as mutation origins and reappearances rather than first
  appearances.
- Events are binned by the child's birth tick into the analysis windows. The last window ends at the export tick and
  is usually shorter. Rates need the births per window, which the phase tab shows.
- A capped genealogy (`--historyTicks`) makes all of this incomplete, as for the rest of Component B.

### 6.3 Component C — functional similarity

From one profile tick (default: the last; `--profileTick`) and the genome snapshot of the same tick,
`FGEA.functionalComparison` samples up to `--sample` [150] uncensored organisms at least `--minAge` [0] ticks old
(seeded) and compares every pair:

- **Genetic distance** over all conditions: presence, output and fine (= presence + output), as in the genome
  cluster explorer.
- **Behavioural distance** over conditions *both* organisms met at least `--minExposure` [2] times: the share where
  their rules give different outputs. Pairs with fewer than `--minShared` [3] such conditions are "unobserved" and
  excluded, never counted as similar.
- **Niche overlap** (Jaccard of met conditions) and **usage similarity** (cosine of encounter counts).
- **Lineage relation** (generations to the most recent common ancestor and its age) when the genealogy contains the
  organisms.

It reports Spearman correlations (genetic vs behavioural, genetic vs lineage, behavioural vs lineage) and four case
lists: genetically similar but behaviourally different, genetically different but behaviourally similar, unrelated
with similar function, related but diverged. `FGEA.functionalRedundancy` groups organisms by **functional
signature** (the set of condition → output pairs they used) to ask whether many genomes collapse to few behaviours,
at every profile tick (`functional.timeline`).

Reading it: behavioural similarity is measured only where both organisms were observed. Most of the 252 entries of
a genome are never exercised by a given organism, so two organisms with identical behaviour on shared conditions
can differ anywhere else. Signature size grows with age and depends on location (a cell inside a full region meets
few conditions), so compare organisms of similar age (`--minAge`) and treat niche overlap as partly spatial.

### 6.4 Component D — phases and transitions

`FGEA.buildSeries` aligns per-sample metrics in four groups (`FGEA.METRIC_GROUPS`): population (occupancy, colour
shares, births, deaths, turnover, clustering), genetic (mean genome size, effective and distinct genomes, rule
entropy, π, velocity, distance from consensus), functional (functional diversity, realised behaviours, transitions
and energy per living organism, mean coverage; instrumented runs only) and lineage (founders alive, effective
founders, top founder share).

- **Change points** (`FGEA.detectChangePoints`): each metric is standardised by its median and a robust noise scale
  (MAD of first differences / (0.6745·√2)); exact optimal partitioning with a least-squares cost finds mean shifts in
  the standardised vector, with penalty β · d · log T and a minimum segment length.
- **Robustness** (`FGEA.robustTransitions`): the detector is run over a grid (default β ∈ {1.5, 3, 6, 12}, minimum
  segment ∈ {3, 5}, metric set ∈ {all, population, genetic, functional, lineage}), change points within ±2 samples
  are clustered, and each cluster's **support** is the share of configurations that found it. Each cluster also
  lists which single metrics shift there and their means before and after.
- **Threshold phases** (`FGEA.thresholdPhases`): the operational label from `analyze.js` (colours above 8% of living
  cells, "full" at ≥ 95% occupancy, extinct below 1%, phases shorter than 5 samples merged), plus a sensitivity grid
  (`FGEA.thresholdSensitivity`) over the thresholds.
- Around each transition: before / during / after windows (`FGEA.transitionWindows`; default edges scale with run
  length), rule-by-rule comparison of the activity before and after (`FGEA.compareWindows`: prevalence and activation
  changes, rules that stopped or started executing, functional diversity, scalar rates), and **lead/lag**
  (`FGEA.leadLag`): when each metric first leaves its pre-transition baseline (|z| > 3 for 2 consecutive samples).

Reading it: a change point is a statistical mean shift in the chosen metrics, and a threshold phase is a label.
Neither is by itself a dynamical phase transition. Real series are autocorrelated, so low β over-segments; trust
transitions with high support across configurations and metric sets. Temporal precedence in lead/lag is not
causation. Activity windows narrower than one reporting period select no records.

### 6.5 Cross-run convergence

`fgea.js compare` builds a profile per run from its last 5 reporting periods of activity (`runEntry`,
`FGEA.runProfile`): **presence** (per condition, the share of the living population with no rule or each output at
the end) and **activity** (share of all executions per condition × output). `FGEA.compareRuns` then reports per pair:

- raw presence and activity similarity (1 − total-variation distance; presence weighted per condition by the share
  carrying the rule in either run, as in `endpoints.js`);
- similarity under every colour relabeling and the best one (chosen by presence); a relabeling moves the
  condition's own colour, its neighbour counts, the history colour and the output together (`FGEA.colourSpace`);
- a **null**: the second run's condition labels shuffled within classes of equal own colour and empty-neighbour
  count (`--nullReps` [50], seeded), reported as a z-score;
- per run, a canonical relabeling (surviving colours above 8%, most common first → R, then G, …) and **rule
  recurrence**: for each relabeled rule, the number of runs in which it is carried by ≥ 50% of the population
  (`runsCarrying`, with the consensus output and output agreement among those runs) and the number in which it makes
  ≥ 0.5% of all executions (`runsActive`);
- `byPhase`: the same comparison within groups of runs with the same final phase shape (e.g. "2 colours full").

Reading it: the best relabeling is a maximum over n! permutations, so relabeled similarity is biased upward
relative to raw; the null applies the chosen permutation but does not repeat the maximisation, so its z-score is
somewhat optimistic. High similarity can come from shared priors (rules for isolated cells) and shared constraints
rather than shared selection; the null removes only the structure it shuffles. Similar end states do not imply the
same route or mechanism. Runs must have the same `n` and condition table (`compareRuns` checks only `ncond` and
`n`; other parameters are not checked, so compare runs with the same parameters). Canonical relabeling is ambiguous
when surviving colours have similar shares.

### 6.6 Experiments — ablation and add-back

`analysis/experiment.js` restores a checkpoint and runs replicate simulations in arms:

- **control**: the checkpoint population, unchanged, continued with the replicate's seed;
- **ablation**: the selected rules set to "no rule" in every targeted organism at the checkpoint, `genomeSize`
  recomputed;
- **addback**: ablated, run `--addBackAfter` ticks, then every living descendant of a targeted organism gets the
  rule back with the output its checkpoint ancestor had (overwriting whatever the descendant has there);
- **exact** (`--exactControl`): continued with the checkpoint's own RNG state; it should reproduce the source run,
  which validates the checkpoint.

Each replicate seed is used once per arm, so arms are paired by seed. Every organism alive at the checkpoint becomes
its own experiment founder (`ancestorId = cell index`; founder ids have no effect on dynamics) so add-back can find
each descendant's checkpoint ancestor. Targets: all living organisms (default), one founder lineage
(`--targetFounder F`, using the source run's founder ids), or organisms whose **presence pattern** is within
`--targetRadius` of `--targetGenome` (output colours are ignored in this distance).

Per replicate it records series (occupancy, colours, label, births, deaths, genome size, distinct and effective
genomes, rule entropy, functional diversity, carriers of the target rules) and metrics: survival and extinction
time, final population and label, whether and when a target phase is reached (`--phase`, default the source run's
final label, held `--phaseHold` [3] samples), mean births and population, diversity, final genome size, target-rule
prevalence and reappearance time, final colour shares, and the consensus genome's distance from the paired control.
`FGEA.summarizeExperiment` gives per-arm distributions with bootstrap CIs and, per metric, the paired differences
from control: mean, seeded bootstrap 95% CI, and how many pairs went up, down or stayed the same. The printed
conclusions mark an effect only when it has ≥ 3 pairs, and say whether the CI excludes 0 and whether the direction
is unanimous.

Reading it:

- Paired runs share a seed, not a trajectory. Removing a rule changes which cells are alive and so how many random
  numbers each tick draws (every cell that survives its rule draws `pDeath`), so paired runs diverge from the first
  tick.
  Effects are differences between replicate distributions.
- **Ablation also lowers genome size, and so the reproduction threshold `k · genomeSize`.** Every ablation effect
  mixes the loss of the rule with easier reproduction. `genomeSizeDrop` is reported per replicate.
- Ablation is not a permanent knockout: descendants can regain the rule by positive insertion or point mutation
  (`targetReappearTicks`, `targetMaxPrevalence`).
- An organism that lacks a rule dies when it meets the condition. "Removing rule X changes the outcome" means the
  population without X (and with the deaths that follow from lacking X) behaves differently. It does not isolate
  what X does when executed.
- Results are conditional on one checkpoint, i.e. one population history. Repeat with checkpoints from other runs
  and other ticks before generalising.

### 6.7 Phase-resolved genome comparison

Do phases have characteristic genome structures? `analysis/phase-genomes.js` (also `fgea.js phases` and
`fgea.js phases-compare`) captures the living population at chosen sample ticks in one streamed pass over the
genealogy, defines phases from boundaries corroborated by population dynamics, operational labels and genetic
composition, and compares checkpoints and phases: exact within/between distances from rule-state profiles, net
divergence and differentiation, genome frequencies, representative clusters and their correspondence by genome
similarity and descent, rules gained and lost (presence and, where measured, execution), transitions, founder
lineages and independent runs. Definitions, assumptions, results on f1–f3 and limitations:
[PHASE-GENOMES.md](PHASE-GENOMES.md). The page shows it in tab 8.

---

## 7. Scientific-integrity rules

The page and the CLI are built to keep these distinctions; they are also how results should be written up.

1. **Presence ≠ activation.** A rule in every genome may never execute.
2. **Exposure ≠ activation.** A condition met often is executed only by carriers; non-carriers die.
3. **Activation ≠ benefit.** Execution records use, not effect. Energy and trigger counts are accounting, not
   counterfactuals.
4. **Association ≠ causation.** Outcome columns compare groups; lifespan confounds them (6.1). Causal claims need
   experiments (6.6), and even those are conditional on the checkpoint.
5. **A consensus genome may not be a real organism.** The majority output per condition can combine entries no
   single organism has. Use exact genomes from snapshots or the `.hxlg` when a real genome matters.
6. **Genetic similarity ≠ functional similarity.** Most genome entries are never exercised; compare behaviour only on
   jointly observed conditions.
7. **Similar outcomes ≠ same mechanism.** Two runs or lineages reaching the same phase may use different rules.
8. **A threshold phase is an operational label**, and a change point is a statistical mean shift. Neither proves a
   dynamical phase transition.
9. **One run is not universal.** Patterns in one seed are case studies.
10. **Test across runs and across experiments.** Use `compare` over independent seeds, and repeat experiments from
    several checkpoints and runs, before stating a general result.
11. **Rule persistence is partly mechanical** (atrophy protects executed rules; positive insertion re-adds common
    conditions). Compare with the mechanical expectation before inferring selection.

---

## 8. How to

### 8.1 Run new instrumented simulations

```
node analysis/run.js --seed 1 --ticks 40000 --out analysis/runs/f/f1 --instrument --lineageGenomes --checkpointEvery 10000
```

- `--instrument` writes `activity.jsonl.gz` (one window per reporting sample) and `profiles.jsonl.gz`.
  Instrumentation does not change the simulation.
- `--profileEvery K` writes lifetime encounter profiles every K samples (default 10, i.e. every 10,000 ticks at the
  default reporting period; 0 = never). Functional similarity (Component C) needs at least one profile tick.
- `--checkpointEvery T` saves `checkpoints/tick-T.hxck` every T ticks; `--checkpointAt t1,t2,…` at specific ticks
  (both can be combined). Experiments need a checkpoint.
- `--lineageGenomes` writes the `.hxlg` that Component B and lineage distances need.
- `--historyTicks N` caveat: it stops recording genealogy at tick N to keep the `.hxlg` small. Component B then
  covers only organisms born before N, organisms alive at export born after N are missing from it, profile
  organisms born after N have no lineage (the bundle omits lineage distances and says so), and the within/between
  founder comparison is drawn only from recorded organisms. Prefer shorter runs with full genealogy when inheritance
  is the question.
- Run several seeds (`--seed 1`, `2`, `3`, …) with the same parameters for cross-run comparison.

### 8.2 Analyse a run or an existing export

```
node analysis/fgea.js analyze analysis/runs/f/f1
node analysis/fgea.js analyze path/to/hex-ca-lineage-genomes-tick-35400.hxlg
```

The first writes `analysis/runs/f/f1/fgea-bundle.json` and CSVs; the second writes
`path/to/hex-ca-lineage-genomes-tick-35400.fgea-bundle.json` from a browser export. The console lists what was
available and the robust change points. Options: `--out FILE`, `--hxlg FILE` (genealogy for a run directory that
lacks `lineage-genomes.hxlg`), `--windowTicks N` (evolution series bucket, default the reporting period),
`--sample N` [150], `--minExposure N` [2], `--minShared N` [3], `--minAge N` [0], `--seed N` [1], `--profileTick T`,
`--cpGrid JSON`, `--thresholdGrid JSON`, `--edges -5000,-2500,2500,5000`, `--halfWidth N`, `--name NAME`,
`--noCsv`. Old run directories without instrumentation also work (4.5).

### 8.3 Compare independent simulations

```
node analysis/fgea.js analyze analysis/runs/f/f1
node analysis/fgea.js analyze analysis/runs/f/f2
node analysis/fgea.js analyze analysis/runs/f/f3
node analysis/fgea.js compare analysis/runs/f/f1/fgea-bundle.json analysis/runs/f/f2/fgea-bundle.json analysis/runs/f/f3/fgea-bundle.json --out analysis/runs/f/cross.json
```

Needs at least two instrumented bundles with the same rule space. Options: `--nullReps N` [50], `--seed N` [1].

### 8.4 Ablation and add-back experiments

```
node analysis/experiment.js --checkpoint analysis/runs/f/f1/checkpoints/tick-20000.hxck \
     --rules 12,45 --reps 8 --ticks 20000 --arms control,ablation,addback --addBackAfter 2000 \
     --exactControl --out analysis/experiments/exp1
```

- `--rules` are condition indices (the `c` column of the rule table; labels are printed at the start).
- `--reps N` [5] seeds `--seedBase` [1000] … , or `--seeds 11,12,13`. Use enough replicates for the paired summary
  (≥ 3 pairs is the minimum it will judge; more is better).
- `--arms` [control,ablation,addback]; `--addBackAfter N` [ticks/10]; `--exactControl` adds the exact arm.
- Targeting: `--targetFounder F` (one founder lineage of the source run), or `--targetGenome '<252-character
  genome string>' --targetRadius R` (organisms within R presence differences); default all living organisms.
- `--phase "RB full"` sets the target phase (default: the source run's final label, if `samples.json` is next to the
  checkpoint's `checkpoints/` folder), `--phaseHold N` [3].
- `--parallel N` runs N replicates at once in worker threads (default 1: each holds a whole simulation; raise it only when memory allows). Only one heavy job runs per machine unless `--allowConcurrent` is given.
- `--out` must not be the checkpoint folder. The checkpoint is only read, and its hash is checked at the end.

### 8.5 Open the page

Open `functional-analyzer.html` (repo root) in a browser and load a `fgea-bundle.json`; cross-run and experiment JSON
files are loaded the same way. It is a single file that needs no server. It has eight tabs: **Rule Activity**
(Component A), **Rule Evolution** (Component B), **Functional Similarity** (Component C), **Phase Transitions**
(Component D), **Cross-Run Convergence**, **Experiments**, **Functional Activity** and **Phase Genomes** (6.7; opens
`phase-genomes.json` / `phase-cross.json`, or captures phases from a loaded `.hxlg`). Tabs whose inputs a bundle lacks (see
`availability`) have nothing to show for it. The page embeds a copy of `analysis/fgea-core.js`, so it computes with
the same code as the CLI; after editing the core run

```
node analysis/build-analyzer.js
```

to re-embed it (`test-fgea.js` fails if the copy has drifted).

### 8.6 Tests and documentation

```
node analysis/test-fgea.js
node analysis/test-activity.js
node analysis/test-origins.js
node analysis/test-prepare.js
node analysis/test-hxlg-upload.js
node analysis/test-lineage-export.js
node analysis/test-genome-clusters.js
node analysis/test-cluster-analysis.js
node analysis/test-phase-genomes.js
node analysis/measures-doc.js --write
```

`test-fgea.js` checks that an instrumented run is bit-identical to a plain run with the same seed; the condition
index; exposure and activation on a hand-built grid; instrumentation invariants against an independent recount on a
real run; prevalence; parent–child mutation detection; inheritance on a hand-built log; historical tick
reconstruction; phase detection; colour relabeling against the simulation and cross-run comparison; checkpoints and
ablation experiments (add-back after 0 ticks equals control, the exact arm reproduces the source run, the checkpoint
is unchanged); reproducibility of analysis outputs; and that the page's embedded core matches `fgea-core.js` (skipped
if the page is absent). `test-origins.js` checks rule origins, emergence events, rule histories, persistence and
depth on a genealogy small enough to work out by hand, equality with `evolutionFromLog`, and independence from
chunking and checkpoint restores. `test-prepare.js` and `test-hxlg-upload.js` check the prepared and browser paths
(see DATA-ARCHITECTURE.md). `test-phase-genomes.js` checks the phase-resolved genome comparison against brute force
and across sources, chunk sizes, resumes and the page path (PHASE-GENOMES.md, section 3). `test-activity.js` checks the instrumentation v2 counters against an independent
recount, the functional-activity analyses against direct calculation and across window sizes, and the verified
replay (divergence detection, crash and resume, reuse, bounded memory); see FUNCTIONAL-ACTIVITY.md section 7. The other three are the existing lineage-export and cluster tests. `measures-doc.js --write` regenerates section 5 of this file
from `FGEA.MEASURES` (without `--write` it prints the tables).

---

## 9. Research questions this implementation still cannot answer

- **The causal effect of an individual rule without an experiment.** Everything outside `experiment.js` is
  observational. Even experiments estimate the effect of removing a rule from one checkpoint population, mixed with
  the change in reproduction threshold, and the removed rule can be regained.
- **Attribution within multi-rule interactions.** Energy is accounted per execution and the trigger is the last
  execution, but reproduction depends on a sequence of executions by the organism and its neighbours. There is no
  per-event decomposition of who "caused" a birth, death or colour pattern, and ablating rules one at a time misses
  interactions (ablating combinations is possible but grows combinatorially).
- **Behaviour under conditions that were never encountered.** A genome entry that never executes has no observable
  behaviour; its effect if the environment changed is unknown.
- **Whether change points are genuine dynamical phase transitions.** There is no order-parameter analysis,
  finite-size scaling, susceptibility or critical-slowing analysis, and no runs over grid sizes or parameter sweeps
  near a transition. Change points and threshold labels are descriptive.
- **History-rule runs.** With `historyRules` the previous colour always equals the current colour (finding 2), so
  history-rule runs do not test history dependence at all. Relabeling and comparison handle the larger condition
  table, but two-thirds of it is unreachable, which inflates genome size and adds noise to presence-based
  similarity.
- **Selection versus mechanics in persistence.** The analysis gives the mechanical expectations (1.3) but does not
  fit a neutral model of rule frequencies; deciding how much persistence exceeds mechanics remains a modelling task.
- **Perfectly matched experiments.** Interventions change random-number consumption, so there are no matched
  counterfactual trajectories, only paired seeds. Generalising needs several checkpoints and runs.
- **Experiments with genealogy.** Checkpoints do not contain the organism log and restored runs do not record one,
  so inheritance (Component B) and lineage distances are not available inside experiments.
- **Very long runs with full genealogy.** The log grows by about 150 organisms per tick (6.4 million organisms and a
  214 MB `.hxlg` at 40,000 ticks). Component B makes one pass over all organisms per condition and holds several
  arrays of that length; the browser must load the whole file. `--historyTicks` keeps it manageable at the cost
  described in 8.1.
- **Lifetimes that are still running.** Outcome associations use completed lifetimes only; long-lived organisms
  alive at the end, and everything alive when an experiment starts, are excluded.
- **Fine-grained timing.** Activity is stored per reporting window (1,000 ticks by default) and profiles every
  `--profileEvery` samples; events inside a window cannot be ordered, and functional similarity exists only at
  profile ticks.
- **Cross-run comparison across different parameter sets or colour counts.** `compareRuns` requires the same `n` and
  condition table and does not check other parameters; runs with different parameters need a separate design.
- **Browser runs as replicates.** Browser runs are not seeded, and their `.hxlg` carries no activity, so they support
  genealogy analysis only.
