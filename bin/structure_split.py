#!/usr/bin/env python3
"""Does the shape advantage grow with how strongly the RNA actually folds?

This tests OUR OWN EXCUSE. When the method lost at n=379 on RNAcompete we
said the probes barely fold -- median MFE -2.65 against -6.6 here -- so a
method reading the fold had little to read. That is either true or convenient,
and it is testable on the A51 data without any new dataset.

Split our own variants by folding energy and rerun every directed transfer
inside each band. If shape features beat sequence features by MORE in the
strongly-folded band than the weakly-folded one, the excuse has support. If
the advantage is flat or inverted across bands, the excuse is dead and we say
so.

Pre-registered reading, written before looking: support requires the advantage
to be larger in the strong band than the weak band by a clear margin, in the
same direction, across both the one-to-one and pooled transfers.

Deterministic: fixed bands, fixed splits, closed-form model.
"""
import os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")


def directed(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    pos = [r for r in tr if r["rscore"] > BINDER]
    neg = [r for r in tr if r["rscore"] <= BINDER]
    if len(pos) < 30 or len(neg) < 30 or len(te) < 100:
        return None
    y = [r["rscore"] > BINDER for r in te]
    if not any(y) or all(y):
        return None
    m = fit(pos, neg, feats)
    return auc([score(r, m) for r in te], y)


def all_nine(rows, feats):
    out = []
    for a, b in permutations(P, 2):
        v = directed(rows, {a}, b, feats)
        if v is not None:
            out.append(v)
    for held in P:
        v = directed(rows, set(P) - {held}, held, feats)
        if v is not None:
            out.append(v)
    return out


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    mfes = sorted(r["mfe"] for r in rows)
    n = len(mfes)
    # Tertiles of folding energy. More negative = folds more strongly.
    t1, t2 = mfes[n // 3], mfes[2 * n // 3]
    bands = [("strong fold", lambda r: r["mfe"] <= t1, "mfe <= %.1f" % t1),
             ("middle", lambda r: t1 < r["mfe"] <= t2, "%.1f to %.1f" % (t1, t2)),
             ("weak fold", lambda r: r["mfe"] > t2, "mfe > %.1f" % t2)]

    print("%d variants. Folding energy tertiles at %.1f and %.1f kcal/mol.\n" % (n, t1, t2))
    print("For reference, RNAcompete's probes have median MFE -2.65, which would")
    print("place almost all of them in the weak band or below it.\n")

    print("%-13s %-16s %7s %12s %12s %10s %8s"
          % ("band", "energy", "rows", "sequence", "shape", "advantage", "tests"))
    print("-" * 82)
    res = {}
    for name, pred, desc in bands:
        sub = [r for r in rows if pred(r)]
        sq = all_nine(sub, FEATURE_SETS["sequence"])
        sh = all_nine(sub, FEATURE_SETS["anatomy only"])
        if not sq or not sh:
            print("%-13s %-16s %7d  (too few usable transfers)" % (name, desc, len(sub)))
            continue
        adv = mean(sh) - mean(sq)
        res[name] = adv
        print("%-13s %-16s %7d %12.3f %12.3f %+10.3f %5d/9"
              % (name, desc, len(sub), mean(sq), mean(sh), adv, len(sh)))
    print("-" * 82)
    sq = all_nine(rows, FEATURE_SETS["sequence"])
    sh = all_nine(rows, FEATURE_SETS["anatomy only"])
    print("%-13s %-16s %7d %12.3f %12.3f %+10.3f %5d/9"
          % ("ALL", "", len(rows), mean(sq), mean(sh), mean(sh) - mean(sq), len(sh)))

    print()
    print("=" * 82)
    print("DOES OUR EXCUSE SURVIVE?")
    print("=" * 82)
    if "strong fold" in res and "weak fold" in res:
        d = res["strong fold"] - res["weak fold"]
        print("shape advantage in strongly-folded variants : %+.3f" % res["strong fold"])
        print("shape advantage in weakly-folded variants   : %+.3f" % res["weak fold"])
        print("difference                                  : %+.3f" % d)
        print()
        if d > 0.05:
            print("SUPPORTED. The advantage is clearly larger where the RNA actually")
            print("folds. That is consistent with the n=379 failure being a property")
            print("of RNAcompete's near-unstructured pool rather than of the method.")
        elif d < -0.05:
            print("CONTRADICTED, and in the opposite direction. The advantage is LARGER")
            print("where the RNA folds least. Our explanation for the n=379 failure is")
            print("wrong and should be withdrawn from the page.")
        else:
            print("NOT SUPPORTED. The advantage is essentially flat across folding")
            print("energy (difference %+.3f). We cannot claim the n=379 failure was" % d)
            print("caused by weak folding, because within our own data the method does")
            print("not care how strongly the RNA folds. The excuse should be dropped.")


if __name__ == "__main__":
    main()
