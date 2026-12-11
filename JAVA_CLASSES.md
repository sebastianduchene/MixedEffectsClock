# The Java in MixedEffectsClock, and what each class does

Three classes in the package `mixedeffectsclock`. Written 2026-09-12 and 2026-09-13;
the time-dependent rate effect added 2026-12-11.

## Why the package exists

BEAST X already has the Bletsa et al. 2019 mixed-effects molecular clock. BEAST 2 does
not, and no combination of existing BEAST 2 components can express it: an exhaustive
survey of all 26 installed packages found eight branch-rate models, none of them keyed to
clades, and every one of them declares its per-branch rate vector as a *parameter* rather
than as a computed *function*, so a rate vector assembled from other parts cannot be
plugged in. The one thing BEAST 2 offers that BEAST X does not is the Mascot structured
coalescent together with the targeted tree operators. Running this clock with that tree
prior is the only reason to port it, and it needs Java.

The model is a log-link generalised linear model on branch rates:

    log r_i  =  beta_0  +  sum_k X_ik beta_k  +  eps_i,      eps_i ~ Normal(0, sigma^2)

`X_ik` is 1 when branch *i* belongs to clade *k*. Exponentiating, a branch rate is a
background rate, times a fold change for each clade the branch belongs to, times a
per-branch random deviation.

---

## 1. `MixedEffectsClockModel.java` — the clock (560 lines)

`extends beast.base.evolution.branchratemodel.UCRelaxedClockModel`

**The central decision is that it inherits almost everything.** Two of the three terms
above already exist in BEAST 2's stock uncorrelated relaxed clock: the clock rate is the
exponentiated intercept, and the branch multipliers are the exponentiated deviations,
drawn from a lognormal pinned to mean one in real space. Subclassing rather than starting
from scratch means the mean-one pinning that keeps the intercept identifiable comes for
free, the optimised relaxed clock operators keep working, and the dispersion parameter
keeps exactly the meaning it has in the existing BEAST 2 analyses.

So the entire model addition is one line: the rate for a branch is the parent class's
rate multiplied by the exponential of the sum of the coefficients whose columns that
branch loads on. Everything else in the file works out which columns those are, and makes
sure that answer is never stale.

**Inputs beyond the inherited ones**

| Input | Type | Meaning |
| --- | --- | --- |
| `coefficient` | RealParameter | the `beta_k`, on the log scale, one per design column, unbounded so a clade can slow down |
| `clade` | list of `CladeDesign` | the design matrix, one or more entries per column. Optional when `timeEffect` is on |
| `timeEffect` | Boolean | add a time-dependent rate decay as the LAST column, covariate `log(t_i / referenceTime)` with `t_i` the branch midpoint age (Lemey et al. 2026) |
| `referenceTime` | Double | required with `timeEffect`: the age at which `clock.rate` is the branch rate. Uncentred, `clock.rate` would mean the rate at age 1 and every prior written for it would be wrong |
| `timeFloor` | Double | effective ages below this are treated as equal to it; a pure `log(0)` guard for a zero-length branch at the present, nothing more |
| `timeThreshold` | RealParameter | optional, estimable: the Lemey et al. TDRmix threshold. With it the covariate is the branch-length average of `max(age, threshold)` instead of the midpoint — BEAST X's `ContinuousBranchValueProvider.ConstrainedMidPoint`. **Not** the same as flooring the midpoint; see README |

The decay column is **not** part of the cached `boolean[][]` design and is not stored or
restored. Its covariate is a function of the node heights, so it changes on every height
move; caching it would convert a few arithmetic operations into a per-state matrix copy in
`store()`. `getTimeCovariate(node)` computes it on demand, and `requiresRecalculation`
already invalidates on any tree change, height-only moves included.

When `timeThreshold` is present it is **also** checked in `requiresRecalculation`: it
enters every branch's covariate, so a move on it changes every rate with the tree
untouched, and nothing else in the dirty chain would notice. Leaving that check out is
invisible to a unit test that calls `getRateForBranch` directly — it recomputes anyway —
and inside an MCMC it is silent and fatal: BEAST keeps the stale likelihood and the chain
converges to something that is not the posterior. `ThresholdTest` has one test aimed
squarely at it, which had to clean the fixture's parameters by hand to discriminate at
all, because a freshly built `rates` parameter is born dirty outside a real `State` and
makes the inherited `requiresRecalculation` return true unconditionally.

The intercept is **not** an input. It is carried by the inherited `clock.rate` as
`exp(beta_0)`, which is what keeps the existing up-and-down operators meaningful.

**What the methods do**

- `getRateForBranch(node)` returns the parent's rate times the clade factor. The root
  returns 1, matching the parent's convention that the root has no branch.
- `computeDesign()` builds the branch-by-column matrix against the current tree: for each
  clade it finds the most recent common ancestor of the taxon set, marks every branch in
  that subtree, and marks the stem when asked. It returns a fresh matrix without touching
  the cache, so a validator can compare the two.
- `requiresRecalculation()` invalidates the cached design whenever the tree changes.
  **The parent class has its own tree-dirty check commented out in the BEAST source**, so
  without this override the design would never be rebuilt after a topology move and the
  model would be quietly wrong.
- `store()` and `restore()` keep a copy of the design so a rejected proposal restores the
  previous matrix rather than recomputing it.
- `warnIfNotMonophyletic()` warns once, on the first design build, about any clade that is
  already broken on the starting tree, with a sharper message when the stem is included.
  It runs on the first build and not in `initAndValidate` because at that point the tree
  is still BEAST's default one and the starting tree has not been installed yet.
- `isMonophyletic(clade)` asks whether a clade is monophyletic on the current tree, by
  comparing the number of tips under its ancestor with the size of the taxon set.

---

## 2. `CladeDesign.java` — one entry of the design matrix

A small holder describing one clade and how it maps onto branches.

| Input | Default | Meaning |
| --- | --- | --- |
| `taxonset` | required | the taxa whose common ancestor defines the clade |
| `includeStem` | false | also assign the branch subtending that ancestor |
| `includeTerminal` | **`!excludeClade`** | assign the terminal (tip) branches inside the clade. Not a constant: unset, it follows `excludeClade`, so `excludeClade="true"` means the stem alone, as it did before this flag existed |
| `excludeClade` | false | exclude the internal (non-terminal) branches inside the clade. A poor name for what it does; `excludeInternal` would be clearer, but renaming would break existing XMLs |
| `category` | 0 | which coefficient this clade loads on |

The three branch-selection flags decompose a clade's subtree into three parts
— stem, internal, terminal — and control each independently. `includeTerminal` defaults
to `!excludeClade` rather than to a constant; the two rows below that need it set
explicitly are marked. Between e61c649 and 2026-12-11 the default was a constant `true`,
which silently repainted the tip branches of every `excludeClade="true"` clade:

| includeStem | includeTerminal | excludeClade | Result |
| --- | --- | --- | --- |
| false | true  | false | internal + terminal (default: all descendants) |
| true  | true  | false | stem + internal + terminal |
| true  | *(default)* | true  | stem only |
| false | true **(explicit)** | true  | **terminal only** |
| false | false | false | internal only |
| true  | true **(explicit)** | true  | stem + terminal |
| true  | false | false | stem + internal |
| false | *(default)* | true  | rejected (no branches) |

**Non-monophyletic groups and the Steiner subtree.** The MRCA of a
non-monophyletic taxon set subtends more taxa than the set contains.
Marking every descendant branch would paint unrelated lineages and cause
overlapping columns. Instead, the code marks only branches on the
**Steiner subtree** — the minimal set of branches connecting the MRCA to
the tips in the taxon set. For monophyletic groups the Steiner subtree is
the full subtree, so behaviour is identical. The three flags then select
which parts of the Steiner subtree to include:

- Terminal branches are marked only for tips **in the taxon set** (not
  every leaf under the MRCA).
- Internal branches are marked only if they are on a path from the MRCA
  to a taxon tip.

Several entries may share a `category`, which is how two disjoint groups of
branches share one coefficient.

---

## 3. `DesignLogger.java` — the diagnostics (120 lines)

A `Loggable` that writes, at every sampled state:

| Column | Meaning |
| --- | --- |
| `nPainted.X1..XK` | branches loading on each column |
| `nPainted.background` | branches carrying the intercept alone |
| `nPainted.multiple` | branches in more than one column; must be 0 for disjoint clades |
| `monophyletic.<clade>` | 1 or 0 per clade, mirroring the `monophyly(...)` columns the BEAST X runs in this project already log and filter on |
| `design.staleEntries` | optional, see below |

**Why the last column exists.** Per-column counts cannot detect a stale design. If the
cache were never rebuilt after a topology move, the same entries would stay marked and the
totals would look perfectly normal while pointing at the wrong branches. With
`validate="true"` the logger recomputes the design from scratch at each sample and reports
how many entries disagree with the cache. It must always be 0. This column caught two real
wiring errors during development.

---

## How they fit together

```xml
<branchRateModel id="clock" spec="mixedeffectsclock.MixedEffectsClockModel"
                 tree="@Tree" rates="@rates" clock.rate="@clockRate"
                 coefficient="@coefficient">
  <distr spec="...LogNormalDistributionModel" S="@ucldStdev" meanInRealSpace="true">
    <parameter estimate="false" name="M">1.0</parameter>
  </distr>
  <clade id="hyper" spec="mixedeffectsclock.CladeDesign" category="0" includeStem="true">
    <taxonset idref="taxa.hyper"/>
  </clade>
  <!-- one clade element per design column -->
</branchRateModel>
```

Three things about the surrounding XML matter and are not obvious.

**The clock must sit inside the posterior**, normally hanging off a tree likelihood. BEAST
invalidates a cache only for objects reachable from the posterior, so a clock declared
inside a logger is never told the tree moved and its design silently goes stale. For a
prior-only run, keep the tree likelihood but make the alignment entirely ambiguous: the
likelihood is then flat and the wiring stays correct.

**Constrain every clade that carries a column**, and point the constraint at the clock's
own `TaxonSet` by `idref` rather than redeclaring the taxa. Without monophyly a clade's
ancestor subsumes unrelated branches, columns overlap, and a branch in two columns carries
the sum of their coefficients. A second copy of the taxa would let the constraint and the
design drift apart with nothing to complain about.

**Every public class must be registered** in `version.xml` as a `beast.base.core.BEASTInterface`
service, or BEAST reports a missing class in a way that reads like a missing package.

---

## Decisions worth explaining

**No Hamiltonian Monte Carlo.** None exists in BEAST 2 or in any installed package, and
the project's own benchmark puts tuned gradient sampling at 7.4 seconds per effective
sample of the dispersion against 10.9 for plain Metropolis, while losing on the intercept,
the fixed effect and the mean rate. Little is given up.

**Overlapping columns are reported, never thrown.** A proposal that transiently breaks
monophyly is evaluated *before* the prior rejects it, so an exception would kill otherwise
valid chains.

**The dispersion is the log-scale standard deviation, which is the published sigma.** It is
not BEAST X's `branchRates.scale`, which is a real-space coefficient of variation. Convert
with `sigma = sqrt(log(1 + scale^2))`. The two agree to a couple of percent below about 0.3
and diverge badly above 1.

**Under a mixed-effects clock the dispersion is a residual**, left over after the named
clades have taken their share. In the BEAST X production posterior it is 0.26 against a
realised branch-rate coefficient of variation of 1.04. A small dispersion means the clade
assignments are doing work, not that the tree is clocklike.

---

## Status

Verified: the package builds and installs; the design matrix reproduces the BEAST X
reference counts in both stem configurations; the design stays correct while the topology
moves, with no stale cache entries; and branch rates are numerically exact, including a
slowdown and overlapping columns.

Not yet done: **the coefficient vector has never been sampled** by any operator, so the
moves are untested; the lazy rebuild uses double-checked locking on a non-volatile flag,
which matters only under the threaded likelihood; and prior-only recovery, the known-truth
simulation and agreement with BEAST X are all still ahead. No XML combining this clock with
Mascot exists yet, which is the actual objective.

The surrounding files are not Java: `examples/` holds small XMLs and two generators that
build design checks from the real data, `validation/` holds an independent rate checker
written with dendropy and an R script that draws the trees coloured by design column, and
`../lepromatosis/MIXED_EFFECTS_BEAST2_PLAN.md` is the specification and validation plan.

---

For the time-dependent rate model itself — the mathematics, the threshold, how to choose
`referenceTime` — see [docs/TIME_DEPENDENT_RATES.md](docs/TIME_DEPENDENT_RATES.md).
