#!/usr/bin/env python3
"""
Cross-check the BEAST 2 time-dependent rate effect against BEAST X.

BEAST X has an independent implementation of the same model by its authors
(dr.evomodel.branchratemodel.ContinuousBranchValueProvider.MidPoint, reached by
timeEffect="true" on <fixedEffects>). If the two disagree, one of them is wrong,
and that is much better found now than after a simulation study is built on top.

Reads:
  tdr_crosscheck_beastx.trees   BEAST X, per-branch `rate` annotations
  tdr_rate_check_6taxon.log     BEAST 2, rate.min / rate.max from DesignLogger

and compares both against the analytic power law computed here.

The two XMLs are the same model written two ways. BEAST X's covariate is
UNCENTRED log(t); the BEAST 2 port centres it on referenceTime. They agree when

    beta_0^X = log(clockRate) - beta_t * log(t_ref)

With --threshold B the comparison is instead against the TDRmix threshold model
(ContinuousBranchValueProvider.ConstrainedMidPoint), whose covariate is the branch-length
average of max(age, B) rather than the midpoint. The default file names change to the
threshold pair.

Usage:
    check_crosscheck.py [beastx.trees] [beast2.log]
    check_crosscheck.py --threshold 0.75
"""
import math
import re
import sys

# must match both XMLs
CLOCK_RATE = 1.0e-4
REFERENCE_TIME = 1.5
BETA_T = -0.621

# the six-taxon fixture, root at height 3: (child height, parent height, how many)
BRANCHES = [
    ("tip",  0.0, 1.0, 4),    # t1..t4
    ("tip",  0.0, 2.0, 2),    # t5, t6
    ("stem", 1.0, 2.0, 2),    # (t1,t2) and (t3,t4)
    ("deep", 2.0, 3.0, 2),    # the two branches below the root
]


def effective_age(child, parent, threshold):
    """Branch midpoint, or with a threshold the branch average of max(age, threshold).

    This is BEAST X ContinuousBranchValueProvider.ConstrainedMidPoint, transcribed.
    """
    if threshold is None:
        return 0.5 * (child + parent)
    if parent <= threshold:
        return threshold
    if child >= threshold:
        return 0.5 * (child + parent)
    return (0.5 * parent * parent + 0.5 * threshold * threshold
            - threshold * child) / (parent - child)

TOL = 1e-12          # relative; the two agree far inside this


def analytic(t):
    return CLOCK_RATE * (t / REFERENCE_TIME) ** BETA_T


def beastx_rates(path):
    """Every `rate` annotation from the last sampled tree."""
    last = None
    with open(path) as fh:
        for line in fh:
            if line.lstrip().startswith("tree STATE_"):
                last = line
    if last is None:
        raise SystemExit("no sampled trees in " + path)
    return [float(x) for x in re.findall(r"&rate=([0-9.Ee+-]+)", last)]


def beast2_minmax(path):
    header, row = None, None
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            if len(parts) == len(header):
                row = parts
    if row is None:
        raise SystemExit("no samples in " + path)
    col = {h: i for i, h in enumerate(header)}
    for n in ("rate.min", "rate.max"):
        if n not in col:
            raise SystemExit("column %s missing from %s" % (n, path))
    return float(row[col["rate.min"]]), float(row[col["rate.max"]])


def rel(a, b):
    d = abs(b) if b else 1.0
    return abs(a - b) / d


def main():
    argv = sys.argv[1:]
    threshold = None
    if "--threshold" in argv:
        i = argv.index("--threshold")
        threshold = float(argv[i + 1])
        del argv[i:i + 2]

    if threshold is None:
        tre = argv[0] if len(argv) > 0 else "tdr_crosscheck_beastx.trees"
        log = argv[1] if len(argv) > 1 else "tdr_rate_check_6taxon.log"
    else:
        tre = argv[0] if len(argv) > 0 else "tdr_crosscheck_threshold_beastx.trees"
        log = argv[1] if len(argv) > 1 else "tdr_threshold_check_6taxon.log"
        print("TDRmix threshold = %g" % threshold)

    ages, expected_count = {}, {}
    for kind, c, p, n in BRANCHES:
        a = effective_age(c, p, threshold)
        key = "%s(%g)" % (kind, a)
        ages[key] = a
        expected_count[key] = expected_count.get(key, 0) + n

    print("beta_0 for BEAST X = log(%.1e) - (%.3f) * log(%.1f) = %.15f"
          % (CLOCK_RATE, BETA_T, REFERENCE_TIME,
             math.log(CLOCK_RATE) - BETA_T * math.log(REFERENCE_TIME)))
    print()

    rates = beastx_rates(tre)
    if len(rates) != 10:
        raise SystemExit("expected 10 branch rates, got %d" % len(rates))

    failures = 0

    print("BEAST X per-branch rates against the analytic power law")
    print("%-12s %5s %24s %24s %12s" % ("branch", "n", "analytic", "BEAST X", "rel. error"))
    print("-" * 82)
    for name, t in sorted(ages.items(), key=lambda kv: kv[1]):
        want = analytic(t)
        got = [r for r in rates if rel(r, want) < 1e-6]
        n = len(got)
        if n != expected_count[name]:
            print("FAIL %-12s expected %d branches at this rate, found %d"
                  % (name, expected_count[name], n))
            failures += 1
            continue
        worst = max(rel(r, want) for r in got)
        ok = worst < TOL
        failures += 0 if ok else 1
        print("%-4s %-12s %3d %24.17g %24.17g %12.2e"
              % ("ok" if ok else "FAIL", name, n, want, got[0], worst))

    print()
    print("BEAST X against BEAST 2 directly")
    print("-" * 82)
    b2min, b2max = beast2_minmax(log)
    for label, bx, b2 in (("rate.min", min(rates), b2min),
                          ("rate.max", max(rates), b2max)):
        r = rel(bx, b2)
        ok = r < TOL
        failures += 0 if ok else 1
        print("%-4s %-12s %24.17g %24.17g %12.2e"
              % ("ok" if ok else "FAIL", label, bx, b2, r))

    print()
    if failures:
        print("%d CHECK(S) FAILED" % failures)
        return 1
    print("BEAST X and BEAST 2 implement the same time-dependent rate model,")
    print("and both reproduce clockRate * (t/t_ref)^beta_t.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
