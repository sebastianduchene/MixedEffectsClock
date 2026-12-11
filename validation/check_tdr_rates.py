#!/usr/bin/env python3
"""
Check the time-dependent rate effect end to end, against the analytic power law.

Reads the trace of examples/tdr_rate_check_6taxon.xml, in which everything that could
move a branch rate is pinned, and asserts that every logged value equals

    r_i = clockRate * (t_i / referenceTime)^beta_t

computed here independently of BEAST. The tree is the six-taxon ultrametric fixture
with the root at height 3, so the branch midpoint ages are exact:

    t1..t4 -> 0.5,  t5,t6 -> 1.0,  (t1,t2),(t3,t4) -> 1.5,  the two deep branches -> 2.5

Usage:
    validation/check_tdr_rates.py [path/to/tdr_rate_check_6taxon.log]
"""
import math
import sys

# the settings in examples/tdr_rate_check_6taxon.xml
CLOCK_RATE = 1.0e-4
REFERENCE_TIME = 1.5
BETA_T = -0.621
MIDPOINTS = [0.5, 0.5, 0.5, 0.5, 1.0, 1.0, 1.5, 1.5, 2.5, 2.5]

TOL = 1e-12          # relative


def expected():
    rates = [CLOCK_RATE * (t / REFERENCE_TIME) ** BETA_T for t in MIDPOINTS]
    covs = [math.log(t / REFERENCE_TIME) for t in MIDPOINTS]
    return {
        "timeEffect.minCovariate": min(covs),
        "timeEffect.maxCovariate": max(covs),
        "rate.min": min(rates),
        "rate.max": max(rates),
    }


def read_trace(path):
    header, rows = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if header is None:
                header = parts
                continue
            if len(parts) == len(header):
                rows.append(parts)
    return header, rows


def main():
    path = sys.argv[1] if len(sys.argv) > 1 else "tdr_rate_check_6taxon.log"
    header, rows = read_trace(path)
    if not rows:
        print("no samples in " + path)
        return 1

    want = expected()
    idx = {}
    for name in list(want) + ["design.staleEntries"]:
        if name not in header:
            print("FAIL: column '%s' is missing from %s" % (name, path))
            print("      columns present: %s" % ", ".join(header))
            return 1
        idx[name] = header.index(name)

    print("%d samples in %s" % (len(rows), path))
    print()
    print("%-26s %>24s %>24s %>12s" .replace(">", "")
          % ("quantity", "expected", "logged", "rel. error"))
    print("-" * 90)

    failures = 0

    # every state must carry the same value, since nothing the rates depend on moves
    for name, target in want.items():
        col = idx[name]
        values = sorted({r[col] for r in rows})
        if len(values) != 1:
            print("FAIL %-21s logged %d distinct values; nothing it depends on moves"
                  % (name, len(values)))
            failures += 1
            continue
        got = float(values[0])
        denom = abs(target) if target != 0 else 1.0
        rel = abs(got - target) / denom
        ok = rel < TOL
        failures += 0 if ok else 1
        print("%-4s %-21s %24.17g %24.17g %12.2e"
              % ("ok" if ok else "FAIL", name, target, got, rel))

    stale = {r[idx["design.staleEntries"]] for r in rows}
    if stale != {"0"}:
        print("FAIL design.staleEntries is not 0 at every state: %s" % sorted(stale))
        failures += 1
    else:
        print("ok   design.staleEntries   0 at every state")

    print()
    if failures:
        print("%d CHECK(S) FAILED" % failures)
        return 1
    print("all checks passed: BEAST reproduces r = clockRate * (t/t_ref)^beta exactly")
    return 0


if __name__ == "__main__":
    sys.exit(main())
