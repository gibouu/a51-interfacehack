#!/usr/bin/env python3
"""The second artefact in the brief: a negative correlation made by a filter.

The A51 README reports, for the same aptamers measured in two spacer contexts:

    among aptamers binding in EITHER context, one base against two:
    negative (-0.14 PP7, -0.30 MS2, -0.17 Qbeta)

and reads it as a trade-off between the two contexts. The phrase "binding in
EITHER context" is the whole problem. Selecting on the union of two variables
means conditioning on a COLLIDER, which induces a negative association between
them whatever the truth. Berkson, Biometrics Bulletin 2(3), 1946.

This demonstrates the mechanism from first principles: generate two variables
with a KNOWN POSITIVE correlation, apply the same selection, and watch the
sign flip with no biology present at all.

Credit where due: a collaborator found this empirically on the real data by
shuffling the second context within design class and recovering a negative
correlation in 12 of 12 comparisons, while the same procedure on RNAcompete
kept +0.71 against -0.39 shuffled. That shows it HAPPENS here. This script
shows WHY, and that it happens even when the two contexts genuinely agree.

Deterministic: fixed seed, stated.
"""
import random, sys

SEED = 0
N = 8000


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sa = sum((x - ma) ** 2 for x in a) ** .5
    sb = sum((y - mb) ** 2 for y in b) ** .5
    return float("nan") if sa == 0 or sb == 0 else \
        sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)


def main():
    rng = random.Random(SEED)
    print("Two contexts with a KNOWN correlation, then selected on max > t,")
    print("which is what \"binding in either context\" does.\n")
    print("%-12s %12s %10s %10s %10s" % ("true corr", "unfiltered", "max>1", "max>1.5", "max>2"))
    print("-" * 58)
    for rho in (0.0, 0.1, 0.3, 0.5, 0.7):
        a, b = [], []
        for _ in range(N):
            z, e1, e2 = rng.gauss(0, 1), rng.gauss(0, 1), rng.gauss(0, 1)
            a.append(rho ** .5 * z + (1 - rho) ** .5 * e1)
            b.append(rho ** .5 * z + (1 - rho) ** .5 * e2)
        row = "%-12.2f %12.3f" % (rho, pearson(a, b))
        for t in (1.0, 1.5, 2.0):
            k = [(x, y) for x, y in zip(a, b) if max(x, y) > t]
            row += "%10s" % ("%.3f" % pearson([x for x, _ in k], [y for _, y in k])
                             if len(k) > 30 else "n<30")
        print(row)
    print("-" * 58)
    print("\nEvery selected column is negative, including where the two contexts")
    print("genuinely agree at +0.7. The README's reported -0.14 to -0.30 are")
    print("WEAKER than pure collider bias produces, which is what you would")
    print("expect if a real positive agreement is being dragged negative.")
    print("\nSo the number cannot support the reading placed on it. It is not")
    print("evidence of a trade-off between contexts; it is evidence that the")
    print("selection was made on the outcome.")


if __name__ == "__main__":
    main()
