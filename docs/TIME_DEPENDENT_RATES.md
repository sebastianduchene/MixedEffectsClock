# The time-dependent rate model

How `MixedEffectsClockModel`'s `timeEffect` works, in depth: the mathematics, what each
input controls, and what has and has not been checked. The [README](../README.md) gives
the short version; this is the reference.

The model is Lemey et al. (2026), itself an extension of the mixed-effects clock of
Bletsa et al. (2019). This package implements it for BEAST 2; BEAST X carries the
authors' own implementation, and the two are checked against each other to 1.3e-15 on
every branch (§7).

---

## 1. The problem it solves

Substitution rates estimated from sequences sampled over a few decades come out an order
of magnitude or more higher than rates estimated across host species or from ancient DNA.
The same virus, measured over different timescales, yields different rates. This is the
**time-dependent rate phenomenon** (TDR), and the usual explanations are mechanistic:
slightly deleterious mutations that have not yet been purged inflate short-term rates,
and substitution saturation deflates long-term ones.

For a dated phylogeny the consequence is concrete. A single clock rate fitted to a tree
whose branches span three orders of magnitude in age is a compromise between two regimes,
and the compromise falls on the deep nodes — the ones a phylogeographic or epidemiological
conclusion usually rests on. A relaxed clock does not fix this. Its per-branch deviations
are exchangeable: they are drawn from one distribution with no knowledge of where a
branch sits in time, so a *systematic* trend with age is exactly what they cannot absorb.

The time-dependent rate model adds that trend as a **fixed effect whose covariate is the
age of the branch**.

---

## 2. The model

![Four panels. A: branch rate against branch age on log-log axes for several values of beta_t, every curve passing through the point (t_ref, clock.rate). B: three branches drawn on a time axis, one wholly younger than the threshold, one straddling it and one wholly older, each annotated with the formula for its effective age. C: the rate curve for three threshold values, each flat below its threshold and following the power law above it. D: effective age against branch midpoint age, comparing the exact branch average with a floored midpoint, which disagree for every branch that straddles the threshold.](tdr_model.png)

Branch rates are built on the log scale, as a background rate plus a sum of fixed effects
plus a per-branch random effect:

```
log r_i  =  beta_0  +  sum_k X_ik beta_k  +  beta_t * log(a_i / t_ref)  +  eps_i
```

| symbol | what it is |
| --- | --- |
| `r_i` | the realised substitution rate of branch *i* |
| `beta_0` | the intercept. **Not a separate parameter**: it is carried by the inherited `clock.rate` as `exp(beta_0)` |
| `X_ik`, `beta_k` | the clade design matrix and its log fold changes — the Bletsa et al. part, optional here |
| `beta_t` | **the decay exponent**, the subject of this document |
| `a_i` | the **effective age** of branch *i* (§4) |
| `t_ref` | `referenceTime`, the age at which the covariate is zero |
| `eps_i` | the per-branch random effect, `eps_i ~ Normal(0, sigma^2)`, inherited from the uncorrelated relaxed clock |

Exponentiating, the time term is a **power law on branch age**:

```
r_i  =  clock.rate * (a_i / t_ref)^beta_t * exp(eps_i)
```

`beta_t` is normally **negative**: older branches are slower. It is a pure elasticity —
a 10-fold increase in branch age multiplies the rate by `10^beta_t`, whatever the age.
At the published value `beta_t = -0.621` that is a **4.2-fold** slowdown per decade of
age, so a branch 1000× older than another runs about 73× slower.

**Panel A** draws this family. Note what every curve has in common.

### 2.1 Why the covariate is centred, and why that matters

The covariate is `log(a_i / t_ref)`, not `log(a_i)`. These differ by a constant, so in
principle centring only shifts the intercept — but the intercept is `clock.rate`, a
parameter you have already written a prior for, and the shift is not small.

Uncentred, `clock.rate` is the rate of a branch of age **1** (one year, if the tree is in
years). Extrapolating a 4.2-fold-per-decade power law from a realistic branch age down to
one year moves the rate by orders of magnitude. On an HHV-8 tree ~30,000 years deep,
`clock.rate` would come to mean something around `1e-2` substitutions/site/year — while
the prior written for it, and every published rate it was based on, sit near `1e-5`. The
run still produces plausible-looking trees. The prior is simply no longer the prior you
wrote.

Centred, **`clock.rate` is the rate of a branch of age exactly `t_ref`**, whatever
`beta_t` is. That is the pivot in panel A and in the README's animation, and it is why
`referenceTime` is **required** rather than optional when `timeEffect="true"`.

Centring also decorrelates `beta_0` from `beta_t`, which the sampler needs. A good choice
of `t_ref` makes the two nearly orthogonal; §6 gives the rule.

---

## 3. The covariate without a threshold

With no `timeThreshold`, the effective age is the branch **midpoint**:

```
a_i  =  (c_i + p_i) / 2
```

for a branch running from child height `c_i` to parent height `p_i`. This is BEAST X's
`ContinuousBranchValueProvider.MidPoint`, and it is what Phase 1 of this implementation
was validated against bit for bit.

Three consequences worth knowing:

- **The root has no branch**, so it carries no time effect; `getTimeCovariate` returns 0
  for it and `getRateForBranch` returns 1, matching the parent class.
- **The covariate changes on every node-height move**, not just on topology changes. The
  clade columns are cached; the time column deliberately is **not**, because caching it
  would turn a few arithmetic operations into a per-state matrix copy in `store()`.
- **A branch of length zero at the present** gives `a_i = 0` and `log(0) = -inf`. That
  needs two node heights to coincide exactly at the present, which is measure-zero but
  not impossible over a long chain. `timeFloor` guards it.

---

## 4. The TDRmix threshold

Mechanistic modelling of saturation (Ghafari et al. 2021) implies the decay does not
begin at the present: going back in time, saturation only starts to bite after some age.
Lemey et al. therefore extend the model so that **the effect applies only to the part of
a branch older than an estimable threshold `b`**. Without it, a power law calibrated on
deep divergences is extrapolated all the way down to the tips, where it has no mechanistic
justification.

Set `timeThreshold` and the effective age becomes the **branch-length average of
`max(age, b)`** along the branch:

```
a_i  =  (1 / (p - c))  *  integral_c^p  max(t, b)  dt
```

which has three cases, shown as three branches in **panel B**:

| regime | condition | effective age `a_i` |
| --- | --- | --- |
| wholly younger than the threshold | `p <= b` | `b` |
| **straddles the threshold** | `c < b < p` | `(p²/2 + b²/2 - bc) / (p - c)` |
| wholly older | `c >= b` | `(c + p) / 2`, the plain midpoint |

The middle row is the exact integral, not an approximation. Splitting it at `b`:

```
integral_c^p max(t,b) dt  =  integral_c^b b dt  +  integral_b^p t dt
                          =  b(b - c)  +  (p² - b²)/2
                          =  p²/2 + b²/2 - bc
```

and dividing by `(p - c)` gives the formula. The three cases agree at their boundaries:
at `c = b` the straddling formula reduces to `(c + p)/2`, and at `p = b` it reduces to
`b`, so `a_i` is continuous in `b` and in both node heights. That matters for sampling —
a kink would be a discontinuity in the gradient of the posterior with respect to a node
height.

This is BEAST X's `ContinuousBranchValueProvider.ConstrainedMidPoint`. **Panel C** shows
what it does to the rate curve: flat below `b`, power law above.

### 4.1 The threshold is not a floor on the midpoint

This is the trap, and it is why `timeFloor` and `timeThreshold` are **separate inputs
doing different jobs**.

The tempting simplification is `a_i = max(midpoint, b)`. It is wrong for every branch
that straddles the threshold, and wrong in *both directions* relative to the midpoint.
Two worked cases at `b = 0.75`, from the package's own validation fixture:

| branch | midpoint | floored midpoint | correct average | floor is |
| --- | --- | --- | --- | --- |
| `c=0, p=1` | 0.5 | 0.75 | **0.78125** | too low |
| `c=0, p=2` | 1.0 | 1.0 (no change) | **1.140625** | too low, and silently so |

The second case is the dangerous one: the midpoint is already above the threshold, so a
floor leaves the branch alone entirely, while the correct answer is 14% older — because
part of that branch *is* younger than the threshold and must be flattened.

**Panel D** plots both for a 600-year branch slid across a 400-year threshold. They agree
away from the threshold and part company over the whole region where branches straddle it
— which is precisely the set of branches the threshold exists to describe.

A floor also puts a **kink** in `a_i` as a function of the node heights, where the exact
average is smooth. Harmless while `b` is fixed; not harmless once `b` is being sampled.

### 4.2 Expect the threshold to be prior-driven

Lemey et al. are explicit: *"Initial inference attempts using vague prior specifications
indicated challenges to obtain an informed estimate for the threshold parameter."* They
fall back on `Normal(187.5, 60)` years, from Ghafari et al. (2021) for group VII RT-DNA
viruses, and recover a posterior of 43 years (95% HPD 0.23–89).

That was on 414 HBV genomes **including 137 ancient ones spanning 300–10,598 years BP**.
On a modern-only alignment, treat the threshold as a sensitivity analysis rather than an
estimate, and say so in the methods.

---

## 5. Parameters

### 5.1 Inputs on `MixedEffectsClockModel`

| input | type | default | what it does |
| --- | --- | --- | --- |
| `timeEffect` | Boolean | `false` | Switches the decay on. The time covariate becomes the **last** column of `coefficient`, after any clade columns. |
| `referenceTime` | Double | — | **Required when `timeEffect="true"`.** The age `t_ref` at which `clock.rate` is the branch rate. Must be > 0. See §2.1 for what goes wrong without it and §6 for how to choose it. |
| `timeThreshold` | RealParameter | none | The TDRmix threshold `b`. Optional; **estimable**. With it the covariate is the branch average of `max(age, b)` instead of the midpoint (§4). Lower-bounded at 0 by the clock itself, so an operator cannot propose a negative age unnoticed. |
| `timeFloor` | Double | `0.0` | A **numerical guard only**: effective ages below this are raised to it, preventing `log(0)` on a zero-length branch at the present. Not a model component, and **not** a cheap threshold (§4.1). A value well below the shallowest branch midpoint — 1 year on a tree in years — touches nothing real. |
| `coefficient` | RealParameter | — | The fixed-effect vector on the log scale. Its dimension must equal `(number of clade columns) + 1` when `timeEffect` is on. **The time entry is always last.** |
| `clade` | list | empty | The clade design. Optional when `timeEffect="true"`: with none, the decay is the only fixed effect. |

### 5.2 The quantities you estimate, and sensible priors

| parameter | role | prior to start from | notes |
| --- | --- | --- | --- |
| `beta_t` (the last entry of `coefficient`) | the decay exponent | **Informative:** `Normal(-0.621, 0.035)`, Lemey et al.'s own, from Membrebe et al. (2019) lentiviruses. **Vague:** `Normal(0, 0.5)` — mode at zero, so "no time dependence" is the null the data must overturn, and the sign is not assumed. | Unbounded, no lower bound. Fix it with `estimate="false"` for an imposed-decay sensitivity analysis; see §8 on estimating it. |
| `timeThreshold` | where the decay starts | `Normal(187.5, 60)` yr, truncated at 0 — Ghafari et al. (2021) via Lemey et al. | Informative on purpose (§4.2). |
| `clock.rate` | `exp(beta_0)`, the rate at age `t_ref` | whatever you would have used without the time effect | This is the point of centring: the prior carries over unchanged. |
| `ORCsigma` | the dispersion `sigma` of `eps_i` | as for a plain relaxed clock | Under this clock it is a **residual**: a small value means the time effect has already absorbed the rate variation. |

### 5.3 Diagnostics written by `DesignLogger`

With the time effect on, `DesignLogger` adds four columns. Read them before anything else:

| column | what it tells you |
| --- | --- |
| `timeEffect.minCovariate` | the most negative `log(a_i / t_ref)` in the tree |
| `timeEffect.maxCovariate` | the most positive |
| `rate.min`, `rate.max` | the realised rate span across branches |

If the covariate range is wildly asymmetric about zero, `t_ref` is in the wrong place
(§6). If `rate.max / rate.min` is implausible, `beta_t` is too steep for your tree depth.

---

## 6. Choosing `t_ref`

`t_ref` is not a free dial: a bad choice makes `clock.rate` mean something you did not
intend and correlates it with `beta_t`.

The rule: pick `t_ref` so that the branch-length-weighted mean of the covariate is zero,

```
sum_i  L_i * log(a_i / t_ref)  =  0
```

where `L_i` is branch length. Solving gives `t_ref` = the **length-weighted geometric
mean of the effective ages**. Then `clock.rate` is the length-weighted average rate — the
same quantity a strict clock would have estimated — and `beta_0` is orthogonal to
`beta_t` to first order.

In practice: run the analysis once without the time effect, take the MCC tree, compute
the weighted geometric mean of the branch midpoint ages, and round it. For the HHV-8
dataset in `hhv_8/tdr_sensitivity/` that gave 2284.5 years, rounded to **2000**.

Two checks that it was a reasonable choice: `timeEffect.minCovariate` and
`maxCovariate` should straddle zero, and `clock.rate`'s posterior should land in the same
region as the clock rate from the run without the time effect.

---

## 7. What has been checked

The arithmetic — decay and threshold alike — is checked three ways, each more independent
than the last.

| check | what it compares | result |
| --- | --- | --- |
| `examples/tdr_rate_check_6taxon.xml` | every logged rate against the power law, computed by hand, with the tree and every rate input pinned so each branch rate is deterministic | agrees to **2e-16** |
| `examples/tdr_threshold_check_6taxon.xml` | the same for the threshold, on a fixture where all three regimes of §4 occur at once | **exact — 0 ulp** on all four logged quantities |
| `ThresholdTest` | the closed form against **brute-force quadrature** of the defining integral | agrees to **1e-9** |
| `validation/beastx_crosscheck/` | against **BEAST X**, the authors' own implementation, run live | **1.5e-15** (decay) and **1.3e-15** (threshold) on every branch |

27 unit tests cover the two features. Every mutation tried was caught — including one that
survived the first five threshold tests and would have been silent and fatal: omitting
`timeThreshold` from `requiresRecalculation`, which inside an MCMC makes BEAST keep the
stale likelihood when the threshold moves, so the chain converges to something that is not
the posterior, with no symptom but wrong numbers.

**All of this is synthetic.** It is a fixed 6-taxon ultrametric tree with all-`N`
sequences, chosen so every branch rate is a deterministic function of its age and can be
checked against hand arithmetic. It establishes that the arithmetic is right. It says
nothing about whether `beta_t` is estimable from any particular dataset.

---

## 8. Estimating `beta_t`: what is known

**Fixing `beta_t`** (`estimate="false"`) is fully supported and is what an imposed-decay
sensitivity analysis needs: sweep a grid of values and report how the conclusion moves.

**Estimating it** is not yet validated here, and the honest statement of why has changed
with the evidence.

The *a priori* worry was that `beta_t` would be unsampleable: it competes with
`clock.rate` and with the tree height for the same information, no joint move for
`beta_t` and the node heights exists in BEAST 2 — the multiplier `(a_i/t_ref)^beta_t` is
not a uniform rescaling of the tree, so an up-down operator would be *wrong*, not merely
inefficient — and Lemey et al. needed joint Hamiltonian Monte Carlo over branch rates and
node heights.

A pilot on 251 HHV-8 ORF-K1 sequences (6 chains, 20M states, three priors × two seeds)
does not bear that out. Measured against the *same analysis without the time effect*, at
the same chain length and logging interval:

| | ESS treeHeight | ESS clockRate |
| --- | --- | --- |
| no time effect, 3 replicates | 56, 14, 72 | 38, 8, 42 |
| `beta_t` estimated, 6 replicates | 733, 815, 613, 1001, 1001, *14* | 13, 12, 30, 44, 67, *9* |

The tree mixed **better** with the time effect, not worse, and `clock.rate` — already the
binding constraint with no time effect at all — was comparable. `beta_t` itself reached
ESS 48–211 at 20M states across the five chains that mixed. The vague arm, started at
zero, returned -0.57 and -0.58 in two independent chains, against Lemey et al.'s
lentivirus prior mean of -0.621 that it was never told.

Two cautions attach to that. One chain in six became **trapped** — tree ESS 14 on a
completed run, mean posterior ~440 log units below its siblings. It is not slow, it is
stuck, and a longer run will not rescue it; run replicates and compare their posterior
levels before pooling. And this is one pilot on one dataset.

**The missing piece is a simulation study under a known `beta_t`.** Until data are
simulated with a decay and the model is shown to recover it, "the sampler copes" is an
observation, not a validation.

---

## 9. A minimal XML

Decay only, no clades, `beta_t` fixed — the imposed-decay case:

```xml
<branchRateModel id="clock" spec="mixedeffectsclock.MixedEffectsClockModel"
                 timeEffect="true" referenceTime="2000.0" timeFloor="1.0"
                 clock.rate="@clockRate" tree="@Tree" rates="@ORCRates">
    <coefficient spec="parameter.RealParameter" estimate="false"
                 dimension="1">-0.621</coefficient>
    <LogNormal id="ORCLogNormal" S="@ORCsigma" meanInRealSpace="true" name="distr">
        <M spec="parameter.RealParameter" estimate="false">1</M>
    </LogNormal>
</branchRateModel>
```

To estimate `beta_t`, move `coefficient` into `<state>`, point at it with
`coefficient="@tdrBeta"`, and give it a prior and an operator:

```xml
<parameter id="tdrBeta" spec="parameter.RealParameter" name="stateNode">-0.621</parameter>

<prior id="TDRBetaPrior" name="distribution" x="@tdrBeta">
    <Normal name="distr" mean="-0.621" sigma="0.035"/>
</prior>

<operator id="TDRBetaRandomWalk"
          spec="beast.base.inference.operator.kernel.BactrianRandomWalkOperator"
          parameter="@tdrBeta" scaleFactor="0.03" weight="3.0"/>
```

Add the threshold with one more attribute on the clock,
`timeThreshold="@tdrThreshold"`, plus its own bounded parameter, prior and operator:

```xml
<parameter id="tdrThreshold" spec="parameter.RealParameter" lower="0.0"
           name="stateNode">187.5</parameter>

<prior id="TDRThresholdPrior" name="distribution" x="@tdrThreshold">
    <Normal name="distr" mean="187.5" sigma="60.0"/>
</prior>
```

Generators that build all of this from an existing analysis are in
`hhv_8/tdr_sensitivity/` — `make_tdr_xmls.py` for the fixed grid and
`make_tdr_estimated_xmls.py` for the estimated arms.

---

## 10. References

- **Lemey P. et al. (2026).** Time-dependent rates in a mixed-effects molecular clock,
  applied to hepatitis B virus. Preprint. *The source of this model, the TDRmix
  threshold, and the `Normal(-0.621, 0.035)` prior.*
- **Bletsa M. et al. (2019).** Divergence dating using mixed effects clock modelling.
  *Virus Evolution* 5: vez036. *The mixed-effects clock this extends.*
- **Membrebe J.V. et al. (2019).** Bayesian inference of evolutionary histories under
  time-dependent substitution rates. *Mol Biol Evol* 36: 1793–1803. *The lentivirus
  estimate behind the informative prior on `beta_t`.*
- **Ghafari M. et al. (2021).** A mechanistic evolutionary model explains the
  time-dependent pattern of substitution rates in viruses. *Current Biology* 31:
  4689–4696. *The saturation mechanism and the threshold prior.*

Verify these against the actual papers before citing them; the details here are recorded
from reading, and the Lemey et al. entry is a preprint whose final venue may differ.

---

## See also

- [README](../README.md) — the package overview, with an animated version of this model.
- [JAVA_CLASSES.md](../JAVA_CLASSES.md) — what each class does and where the caching lives.
- [validation/ANALYSES.md](../validation/ANALYSES.md) — every validation run and its result.
- [validation/beastx_crosscheck/](../validation/beastx_crosscheck/) — the BEAST X comparison.
