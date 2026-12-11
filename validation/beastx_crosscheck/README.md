# Cross-check against BEAST X

BEAST X carries an independent implementation of the time-dependent rate effect, written
by the authors of the model (`@author Marc A. Suchard, @author Philippe Lemey` on
`PiecewiseLinearTimeDependentModel.java`). Checking this package against it is the
strongest validation available that does not depend on our own arithmetic being right.

**Result: the two agree to 1.5e-15 relative, on every branch — for the plain decay, and
again for the TDRmix threshold.**

## What is compared

Both XMLs fit the same six-taxon ultrametric fixture (root at height 3), with everything
that could move a branch rate pinned, so each branch rate is a deterministic function of
its midpoint age.

| | BEAST 2, this package | BEAST X |
|---|---|---|
| file | `../../examples/tdr_rate_check_6taxon.xml` | `tdr_crosscheck_beastx.xml` |
| clock | `mixedeffectsclock.MixedEffectsClockModel` `timeEffect="true"` | `arbitraryBranchRates` + `fixedEffects timeEffect="true"` + `<signTransform/>` |
| covariate | `log(t / referenceTime)` | `log(t)`, **uncentred** |
| intercept | `clock.rate = 1.0e-4` at `referenceTime = 1.5` | `beta_0 = -8.958546539841011` |

**The covariate differs, and that is the point.** BEAST X reaches
`ContinuousBranchValueProvider.MidPoint`, which returns a bare `Math.log(midpoint)`; this
package centres it. The two are the same model with a shifted intercept:

    beta_0 = log(clockRate) - beta_t * log(t_ref)
           = ln(1e-4) + 0.621 * ln(1.5)
           = -8.958546539841011

Getting the same rates out of both is therefore a check on the centring as well as on the
power law.

## Result

    $ ./check_crosscheck.py

    branch           n                 analytic                  BEAST X   rel. error
    ----------------------------------------------------------------------------------
    ok   tip(0.5)       4   0.00019783006750178107   0.00019783006750178134     1.37e-15
    ok   tip(1.0)       2   0.00012863308098685596   0.00012863308098685615     1.48e-15
    ok   stem(1.5)      2                   0.0001   0.00010000000000000009     8.13e-16
    ok   deep(2.5)      2   7.2816856492687959e-05   7.2816856492688068e-05     1.49e-15

    BEAST X against BEAST 2 directly
    ok   rate.min       7.2816856492688068e-05   7.2816856492687973e-05     1.30e-15
    ok   rate.max       0.00019783006750178134   0.00019783006750178104     1.51e-15

BEAST X also prints its design matrix at startup, which confirms the covariate directly:

    Using a fixed effects model with initial design matrix:
        [ 1.0, -0.6931471805599453 ] : t1

`-0.6931471805599453` is `log(0.5)`, the midpoint age of `t1`'s branch — uncentred, as
expected, with the intercept column alongside it.

## Reproducing

    java -cp <beast-mcmc>/build/dist/beast.jar dr.app.beast.BeastMain \
         -overwrite -seed 1 tdr_crosscheck_beastx.xml
    (cd ../../examples && beast -overwrite -seed 1 tdr_rate_check_6taxon.xml)
    ./check_crosscheck.py tdr_crosscheck_beastx.trees tdr_rate_check_6taxon.log

Run with `beast-mcmc` 10.6.0-beta5 and BEAST 2.7.8.

## Three things worth knowing if you rebuild this

**`<signTransform/>` must be there and must be childless.** Without it `getEffect` returns
the raw sum and the rates come out as `b0 + b_t*log(t)` rather than the exponential of it.
`<transform type="log"/>` is silently ignored in this position. At state 0, `meanRate`
should be near `exp(beta_0)`, not near `beta_0`.

**`<scale>` cannot be omitted** — that is a `NullPointerException` in
`setupTransform()`. It is set to `1e-8` here rather than `0` so the mean-one lognormal
collapses to a point mass at 1 without dividing by zero; the residual multiplier is
`1 + 4e-9`, which is why the agreement is 1e-15 and not 1e-16.

**`rateStatistic mode="mean"` is branch-length-weighted.** The reported `meanRate` of
1.37624e-4 is not the unweighted mean of the ten rates (1.39422e-4); it is the mean
weighted by branch length, over a total tree length of 12. Both are correct answers to
different questions, and the unweighted one is the natural thing to compute by hand.

## Files

| | |
|---|---|
| `tdr_crosscheck_beastx.xml` | the BEAST X build |
| `tdr_crosscheck_beastx.trees` | its output; the `rate` annotations are the realised branch rates |
| `tdr_crosscheck_beastx.log` | its trace |
| `tdr_rate_check_6taxon.log` | the BEAST 2 run's trace, copied here so the check is self-contained |
| `check_crosscheck.py` | scores both against the analytic power law and against each other |


## The TDRmix threshold

A second pair of XMLs repeats the whole comparison with Lemey et al.'s threshold switched
on at `b = 0.75`, which on this fixture is chosen so that **all three regimes** of
`ContinuousBranchValueProvider.ConstrainedMidPoint` are exercised at once: the six tip
branches straddle it, and both deeper pairs sit entirely above it.

| | BEAST 2, this package | BEAST X |
| --- | --- | --- |
| file | `../../examples/tdr_threshold_check_6taxon.xml` | `tdr_crosscheck_threshold_beastx.xml` |
| threshold | `timeThreshold="@timeThreshold"` on the clock | a `<timeEffect>` CHILD element inside `<fixedEffects>` |

**The BEAST X syntax is a trap worth naming.** `timeEffect` is both the boolean *attribute*
that switches the time column on and a *child element* that carries the threshold
parameter. The attribute alone gives `MidPoint`; adding the element silently swaps in
`ConstrainedMidPoint`. Dropping just the element gives the Phase 1 model back with no
warning.

    java -cp <beast-mcmc>/build/dist/beast.jar dr.app.beast.BeastMain \
         -overwrite -seed 1 tdr_crosscheck_threshold_beastx.xml
    (cd ../../examples && beast -overwrite -seed 1 tdr_threshold_check_6taxon.xml)
    cp ../../examples/tdr_threshold_check_6taxon.log .
    ./check_crosscheck.py --threshold 0.75

BEAST X's startup design matrix is the first confirmation, before any rate is computed —
it prints the uncentred covariate per branch, and all four effective ages appear exactly:

| branch | child → parent | effective age | BEAST X covariate `log(age)` |
| --- | --- | --- | --- |
| t1..t4 | 0 → 1 (straddles) | 0.78125 | -0.24686007793152578 |
| t5, t6 | 0 → 2 (straddles) | 1.140625 | 0.13157635778871926 |
| (t1,t2), (t3,t4) | 1 → 2 (older) | 1.5 | 0.4054651081081644 |
| the two below the root | 2 → 3 (older) | 2.5 | 0.9162907318741551 |

and the rates then agree:

| branch | n | analytic | BEAST X | rel. error |
| --- | --- | --- | --- | --- |
| tip(0.78125) | 4 | 1.4994433519449705e-4 | 1.4994433519449724e-4 | 1.27e-15 |
| tip(1.140625) | 2 | 1.1854055045086891e-4 | 1.1854055045086905e-4 | 1.14e-15 |
| stem(1.5) | 2 | 1.0e-4 | 1.0000000000000009e-4 | 8.13e-16 |
| deep(2.5) | 2 | 7.2816856492687959e-5 | 7.2816856492688068e-5 | 1.49e-15 |

Direct BEAST X against BEAST 2: `rate.min` 1.30e-15, `rate.max` 1.27e-15.

Note how far the threshold moves things, and in which direction. The t1..t4 branches have
midpoint 0.5; flooring the midpoint at 0.75 would give 0.75, while the correct average is
0.78125. The t5,t6 branches have midpoint 1.0, already above the threshold, so a floor
would leave them alone, while the correct average is 1.140625. **A floor is wrong on both,
in opposite directions relative to the midpoint.** That is why `timeFloor` and
`timeThreshold` are separate inputs.
