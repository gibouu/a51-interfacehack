#!/usr/bin/env python3
"""Is the below-chance transfer real, or an artefact?

Nobody in the literature reports below-chance cross-protein transfer. The
field reports degradation TOWARD chance, never past it. That makes our 0.333
on held-out PP7 the most attackable number we have, and a reviewer's prior
will be that it is an artefact. Two specific charges, both tested here.

CHARGE 1  "It is noise." A permutation null: shuffle the held-out protein's
          labels and recompute. If 0.333 sits inside that distribution, it is
          nothing.

CHARGE 2  "It is cross-responsiveness." Katz note that the MS2 and Qb wild-type
          sites are cross-responsive and not orthogonal. If a site binds two
          proteins, a model trained on one may be scoring the other's binders
          with an inverted sign for a trivial reason. Drop every site that
          binds more than one protein and see whether the effect survives.

Deterministic apart from the permutation null, whose seed is fixed and stated.
"""
import os, random, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.model import fit, score
from src.metrics import auc, mean

SEED, NPERM = 0, 2000
P = ("Qb", "MS2", "PP7")


def transfer(data, held, feats):
    tr = [r for r in data if r["rbp"] != held]
    te = [r for r in data if r["rbp"] == held]
    m = fit([r for r in tr if r["rscore"] > BINDER],
            [r for r in tr if r["rscore"] <= BINDER], feats)
    s = [score(r, m) for r in te]
    y = [r["rscore"] > BINDER for r in te]
    return auc(s, y), s, y


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    print("%d variants at their own wild-type length\n" % len(rows))

    print("=" * 70)
    print("CHARGE 1: permutation null  (seed %d, %d shuffles)" % (SEED, NPERM))
    print("=" * 70)
    print("%-6s %-14s %8s %10s %10s %9s" % ("held", "features", "AUC", "null 2.5%", "null 97.5%", "p"))
    print("-" * 70)
    rng = random.Random(SEED)
    for held in P:
        for fname in ("sequence", "anatomy only"):
            a, s, y = transfer(rows, held, FEATURE_SETS[fname])
            null = []
            yy = list(y)
            for _ in range(NPERM):
                rng.shuffle(yy)
                null.append(auc(s, yy))
            null.sort()
            lo, hi = null[int(.025 * NPERM)], null[int(.975 * NPERM)]
            # two-sided p: how often is the null at least as extreme as observed
            d = abs(a - 0.5)
            p = sum(1 for v in null if abs(v - 0.5) >= d) / NPERM
            print("%-6s %-14s %8.3f %10.3f %10.3f %9s"
                  % (held, fname, a, lo, hi, "<%.4f" % (1.0 / NPERM) if p == 0 else "%.4f" % p))

    print()
    print("=" * 70)
    print("CHARGE 2: is it cross-responsiveness?")
    print("=" * 70)
    # a site is cross-responsive if it binds (rscore > BINDER) for >1 protein
    binders = defaultdict(set)
    for r in rows:
        if r["rscore"] > BINDER:
            binders[r["aptamer_rna"]].add(r["rbp"])
    cross = {k for k, v in binders.items() if len(v) > 1}
    clean = [r for r in rows if r["aptamer_rna"] not in cross]
    print("sites binding more than one protein: %d" % len(cross))
    print("rows dropped: %d of %d  (%.1f%%)\n"
          % (len(rows) - len(clean), len(rows), 100 * (len(rows) - len(clean)) / len(rows)))
    print("%-6s %-14s %10s %10s %9s" % ("held", "features", "all rows", "orthogonal", "change"))
    print("-" * 70)
    keep = {}
    for fname in ("sequence", "anatomy only"):
        aa, bb = [], []
        for held in P:
            a, _s, _y = transfer(rows, held, FEATURE_SETS[fname])
            b, _s, _y = transfer(clean, held, FEATURE_SETS[fname])
            aa.append(a); bb.append(b)
            print("%-6s %-14s %10.3f %10.3f %+9.3f" % (held, fname, a, b, b - a))
        keep[fname] = (mean(aa), mean(bb))
        print("%-6s %-14s %10.3f %10.3f %+9.3f"
              % ("mean", fname, mean(aa), mean(bb), mean(bb) - mean(aa)))
        print("-" * 70)
    print()
    gap_all = keep["anatomy only"][0] - keep["sequence"][0]
    gap_cln = keep["anatomy only"][1] - keep["sequence"][1]
    print("coordinate advantage, all rows      %+.3f" % gap_all)
    print("coordinate advantage, orthogonal    %+.3f" % gap_cln)
    print()
    print("If the advantage survives dropping every cross-responsive site, the")
    print("effect is not an artefact of MS2 and Qb sharing binders.")


if __name__ == "__main__":
    main()
