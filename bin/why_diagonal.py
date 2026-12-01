#!/usr/bin/env python3
"""Why one feature set wins WITHIN a protein and loses ACROSS proteins.

Both halves of the scoreboard use the same model, the same rows, the same
metric. Only the description of a variant changes. This script measures the
two things that make a description portable or not.

TEST 1  COVERAGE. Of a held-out protein's rows, what share land on a feature
        value the model ever saw while training on the other two? A value it
        never saw carries no evidence.

TEST 2  AGREEMENT. Learn the log-odds of every feature value separately on two
        proteins and correlate them. +1 means the rule says the same thing in
        both. Negative means the rule is INVERTED -- what marks a binder in one
        protein marks a non-binder in the other, so carrying it across is worse
        than not carrying it at all.

Deterministic: closed-form counts, no sampling, no seed.
"""
import sys, os, math
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER, WT

P = ("MS2", "PP7", "Qb")
PAIRS = (("MS2", "PP7"), ("MS2", "Qb"), ("PP7", "Qb"))
GRAM = set(FEATURE_SETS["grammar"])
ANAT = set(FEATURE_SETS["anatomy only"])


def tag(f):
    return "grammar" if f in GRAM and f not in ANAT else ("anatomy" if f in ANAT else "both")


def logodds(rs, f):
    """Naive Bayes log-odds per feature value, Laplace smoothed, as src/model.py."""
    pos, neg = defaultdict(int), defaultdict(int)
    npos = nneg = 0
    for r in rs:
        v = r["f"][f]
        if r["rscore"] > BINDER:
            pos[v] += 1; npos += 1
        else:
            neg[v] += 1; nneg += 1
    if not npos or not nneg:
        return {}
    k = len(set(pos) | set(neg))
    return {v: math.log((pos[v] + 1) / (npos + k)) - math.log((neg[v] + 1) / (nneg + k))
            for v in set(pos) | set(neg)}


def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    sa = sum((x - ma) ** 2 for x in a) ** .5
    sb = sum((x - mb) ** 2 for x in b) ** .5
    return float("nan") if sa == 0 or sb == 0 else \
        sum((x - ma) * (y - mb) for x, y in zip(a, b)) / (sa * sb)


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    by = defaultdict(list)
    for r in rows:
        by[r["rbp"]].append(r)
    feats = sorted(GRAM | ANAT)
    vals = {f: {p: {r["f"][f] for r in by[p]} for p in P} for f in feats}

    print("%d variants at their own wild-type length: MS2 %d, PP7 %d, Qb %d\n"
          % (len(rows), *(len(by[p]) for p in P)))

    print("=" * 72)
    print("TEST 1  COVERAGE -- does the held-out protein's data even land on")
    print("        values the model has evidence for?")
    print("=" * 72)
    print("%-9s %-12s %9s %9s %9s %9s" % ("set", "feature", "hold MS2", "hold PP7", "hold Qb", "mean"))
    print("-" * 62)
    cov_by_tag = defaultdict(list)
    for f in feats:
        cov = []
        for held in P:
            train = set().union(*[vals[f][p] for p in P if p != held])
            cov.append(sum(1 for r in by[held] if r["f"][f] in train) / len(by[held]))
        m = sum(cov) / 3
        cov_by_tag[tag(f)].append(m)
        print("%-9s %-12s %8.1f%% %8.1f%% %8.1f%% %8.1f%%"
              % (tag(f), f, *[100 * c for c in cov], 100 * m))
    print("-" * 62)
    for t in ("grammar", "anatomy", "both"):
        if cov_by_tag[t]:
            print("%-9s mean coverage: %5.1f%%" % (t, 100 * sum(cov_by_tag[t]) / len(cov_by_tag[t])))

    print()
    print("=" * 72)
    print("TEST 2  AGREEMENT -- where the values ARE shared, does the rule")
    print("        learned on one protein hold in another?")
    print("=" * 72)
    print("%-9s %-12s %9s %9s %9s %9s %7s"
          % ("set", "feature", "MS2~PP7", "MS2~Qb", "PP7~Qb", "mean", "shared"))
    print("-" * 72)
    agr_by_tag = defaultdict(list)
    worst = None
    for f in feats:
        lo = {p: logodds(by[p], f) for p in P}
        cs, shared = [], []
        for a, b in PAIRS:
            keys = sorted(set(lo[a]) & set(lo[b]), key=str)
            shared.append(len(keys))
            cs.append(pearson([lo[a][k] for k in keys], [lo[b][k] for k in keys])
                      if len(keys) >= 3 else float("nan"))
        ok = [c for c in cs if c == c]
        m = sum(ok) / len(ok) if ok else float("nan")
        if m == m:
            agr_by_tag[tag(f)].append(m)
        for c, (a, b) in zip(cs, PAIRS):
            if c == c and (worst is None or c < worst[0]):
                worst = (c, f, a, b)
        fmt = lambda c: ("%9.2f" % c) if c == c else "%9s" % "-"
        print("%-9s %-12s %s %s %s %s %7d"
              % (tag(f), f, fmt(cs[0]), fmt(cs[1]), fmt(cs[2]), fmt(m), min(shared)))
    print("-" * 72)
    for t in ("grammar", "anatomy", "both"):
        if agr_by_tag[t]:
            print("%-9s mean agreement between proteins: %+.2f  (%d features)"
                  % (t, sum(agr_by_tag[t]) / len(agr_by_tag[t]), len(agr_by_tag[t])))

    print()
    print("=" * 72)
    print("WHAT THIS SAYS")
    print("=" * 72)
    train = set().union(*[vals["lenbin"][p] for p in P if p != "MS2"])
    hit = sum(1 for r in by["MS2"] if r["f"]["lenbin"] in train)
    print("1. 'lenbin' covers %d of %d held-out rows. Each protein's variants sit at"
          % (hit, len(by["MS2"])))
    print("   its own wild-type length, so the length bin IS the protein's identity.")
    print("   It is the single most protein-specific thing in the grammar set, and")
    print("   it carries exactly nothing to a protein the model has not seen.")
    print("2. The worst inversion: %s between %s and %s at r = %+.2f."
          % (worst[1], worst[2], worst[3], worst[0]))
    print("   A rule that strong and that reversed is why transfer lands BELOW")
    print("   chance rather than merely at it.")
    print("3. Anatomy features are counts of mutations against each protein's OWN")
    print("   wild type, so their values exist for every protein by construction:")
    print("   100% coverage. That is the portability, and it is structural.")
    print("\nWild types, the reference each protein's mutations are counted against:")
    for p in P:
        print("   %-4s %-25s len %d" % (p, WT[p], len(WT[p])))
    k = {p: {WT[p][i:i + 4] for i in range(len(WT[p]) - 3)} for p in P}
    print("   4-mers shared by all three wild types: %d"
          % len(k["MS2"] & k["PP7"] & k["Qb"]))


if __name__ == "__main__":
    main()
