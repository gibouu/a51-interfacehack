#!/usr/bin/env python3
"""Every directed transfer, not just the three leave-one-out splits.

The headline used three tests: train on two proteins, predict the third. That
is only three numbers, and all three share most of their training data, so
they are not independent. With three proteins there are also SIX ordered
one-to-one transfers -- train on A alone, predict B -- and those are a much
harder and much more informative test. Nine directed tests in total.

If the coordinate description only wins on the three pooled splits, the result
is fragile. If it wins across the one-to-one transfers too, it is a property
of the description.

Deterministic throughout: fixed splits, closed-form model, no sampling.
"""
import os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
SETS = ("sequence", "grammar", "anatomy only")


def go(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    pos = [r for r in tr if r["rscore"] > BINDER]
    neg = [r for r in tr if r["rscore"] <= BINDER]
    if not pos or not neg:
        return float("nan")
    m = fit(pos, neg, feats)
    return auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te])


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    print("%d variants at their own wild-type length." % len(rows))
    print("Train and test share zero sites: the wild types are 19, 20 and 25 nt.\n")

    print("=" * 72)
    print("ONE TO ONE  -- train on a single protein, predict another")
    print("=" * 72)
    print("%-18s" % "train -> test" + "".join("%16s" % s for s in SETS))
    print("-" * 72)
    one = {s: [] for s in SETS}
    for a, b in permutations(P, 2):
        line = "%-18s" % ("%s -> %s" % (a, b))
        for s in SETS:
            v = go(rows, {a}, b, FEATURE_SETS[s])
            one[s].append(v)
            line += "%16.3f" % v
        print(line)
    print("-" * 72)
    print("%-18s" % "mean" + "".join("%16.3f" % mean(one[s]) for s in SETS))
    print("%-18s" % "worst" + "".join("%16.3f" % min(one[s]) for s in SETS))
    print("%-18s" % "below chance" + "".join("%13d / 6" % sum(1 for v in one[s] if v < 0.5)
                                             for s in SETS))

    print()
    print("=" * 72)
    print("TWO TO ONE  -- the headline split, for comparison")
    print("=" * 72)
    print("%-18s" % "train -> test" + "".join("%16s" % s for s in SETS))
    print("-" * 72)
    two = {s: [] for s in SETS}
    for held in P:
        tr = set(P) - {held}
        line = "%-18s" % ("%s -> %s" % ("+".join(sorted(tr)), held))
        for s in SETS:
            v = go(rows, tr, held, FEATURE_SETS[s])
            two[s].append(v)
            line += "%16.3f" % v
        print(line)
    print("-" * 72)
    print("%-18s" % "mean" + "".join("%16.3f" % mean(two[s]) for s in SETS))
    print("%-18s" % "worst" + "".join("%16.3f" % min(two[s]) for s in SETS))

    print()
    print("=" * 72)
    print("ALL NINE DIRECTED TRANSFERS TOGETHER")
    print("=" * 72)
    print("%-18s%14s%10s%10s%14s" % ("feature set", "mean", "best", "worst", "below chance"))
    print("-" * 72)
    for s in SETS:
        allv = one[s] + two[s]
        print("%-18s%14.3f%10.3f%10.3f%11d / 9"
              % (s, mean(allv), max(allv), min(allv), sum(1 for v in allv if v < 0.5)))
    print("-" * 72)
    gap = mean(one["anatomy only"] + two["anatomy only"]) - mean(one["sequence"] + two["sequence"])
    print("\ncoordinate advantage over all nine: %+.3f" % gap)
    wins = sum(1 for a, b in zip(one["anatomy only"] + two["anatomy only"],
                                 one["sequence"] + two["sequence"]) if a > b)
    print("coordinates win %d of 9 directed transfers." % wins)


if __name__ == "__main__":
    main()
