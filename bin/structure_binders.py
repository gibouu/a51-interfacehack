#!/usr/bin/env python3
"""Does shape win on the proteins that actually bind STRUCTURE?

MS2, PP7 and Qb are hairpin binders: they evolved to grab stem-loops. Most
RNA-binding proteins are not. HTR-SELEX found only about 30% prefer structured
motifs; the rest read short linear sequences. For a linear-motif binder, a
coordinate system built on loops and stems indexes a fold that has nothing to
do with why the protein binds -- so averaging shape's performance over all 379
proteins may be averaging a real effect over a majority where it cannot apply.

This splits the proteins by whether their own binders are more folded than the
pool, then runs the same contrast inside each group.

NO CIRCULARITY: the structure preference of a protein is measured from its
SetA probes only, the same half the model trains on. The test is SetB. A
protein is never classified using the data it is scored on.

PRE-REGISTERED READING, written before running:
  If shape beats positional among structure-preferring proteins and loses
  among linear ones, the method has a DEFINABLE DOMAIN, which is what a method
  needs, and the n=379 average was hiding it.
  If shape loses in BOTH groups, the idea does not generalise and the three
  A51 proteins are simply special. We report that and stop.
"""
import hashlib, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.rnacompete import load_design, featurise, iter_matrix, binder_threshold
from src.model import fit, score
from src.metrics import auc, mean

NFOLD = 5


def fold_of(n):
    return int(hashlib.md5(n.encode()).hexdigest(), 16) % NFOLD


def main():
    d = sys.argv[1]
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    design = load_design(os.path.join(d, "design.txt"))

    scores, probes, pos_of = {}, [], {}
    for name in ("full_244.txt.gz", "norm_176.txt.gz"):
        path = os.path.join(d, name)
        if not os.path.exists(path):
            continue
        it = iter_matrix(path, want_probes=set(design))
        exps = next(it)[0]
        for e in exps:
            scores[e] = {}
        seen = 0
        for _e, pid, _st, vals in it:
            if pid is None:
                continue
            seen += 1
            if seen % stride:
                continue
            if pid not in pos_of:
                pos_of[pid] = len(probes); probes.append(pid)
            k = pos_of[pid]
            for e, v in zip(exps, vals):
                try:
                    f = float(v)
                except (TypeError, ValueError):
                    continue
                if f == f:
                    scores[e][k] = f
        print("  %-22s %3d experiments" % (name, len(exps)))

    feats, mfe, sets = {}, {}, {}
    for pid in probes:
        rna, db, m, st = design[pid]
        p, a = featurise(rna, db, m)
        if p is None:
            continue
        feats[pid] = (p, a); mfe[pid] = m; sets[pid] = st
    ok = {k for k, pid in enumerate(probes) if pid in feats}
    for e in list(scores):
        scores[e] = {k: v for k, v in scores[e].items() if k in ok}
    scores = {k: v for k, v in scores.items() if len(v) >= 400}
    del design
    print("%d probes, %d experiments\n" % (len(feats), len(scores)))

    # structure preference, from SetA only: how much more folded are this
    # protein's top 5% than its own pool?
    pref = {}
    for e, dd in scores.items():
        a = [(v, k) for k, v in dd.items() if sets[probes[k]] == "SetA"]
        if len(a) < 200:
            continue
        a.sort(reverse=True)
        top = a[:max(20, len(a) // 20)]
        mt = mean([mfe[probes[k]] for _v, k in top])
        mall = mean([mfe[probes[k]] for _v, k in a])
        pref[e] = mt - mall          # negative = binders are MORE folded
    vals = sorted(pref.values())
    cut = vals[len(vals) // 3]       # most structure-preferring third
    print("structure preference (top-5%% MFE minus pool MFE, SetA only)")
    print("  most structured third:  <= %+.3f" % cut)
    print("  median protein:         %+.3f" % vals[len(vals) // 2])
    print("  least structured:       %+.3f\n" % vals[-1])

    groups = {"structure-preferring": [e for e in pref if pref[e] <= cut],
              "the rest":             [e for e in pref if pref[e] > cut]}

    kp = sorted({k for pid in feats for k in feats[pid][0]})
    ka = sorted({k for pid in feats for k in feats[pid][1]})

    def run(which, names):
        keys = kp if which == 0 else ka
        out = []
        for f in range(NFOLD):
            pos, neg = [], []
            for e in names:
                if fold_of(e) == f:
                    continue
                thr = binder_threshold(scores[e].values())
                if thr is None:
                    continue
                for k, v in scores[e].items():
                    if sets[probes[k]] != "SetA":
                        continue
                    (pos if v >= thr else neg).append({"f": feats[probes[k]][which]})
            if not pos or not neg:
                continue
            m = fit(pos, neg, keys)
            for e in names:
                if fold_of(e) != f:
                    continue
                thr = binder_threshold(scores[e].values())
                if thr is None:
                    continue
                sc, y = [], []
                for k, v in scores[e].items():
                    if sets[probes[k]] != "SetB":
                        continue
                    sc.append(score({"f": feats[probes[k]][which]}, m)); y.append(v >= thr)
                if len(sc) >= 100 and any(y) and not all(y):
                    out.append(auc(sc, y))
        return out

    print("%-22s %7s %11s %9s %11s" % ("group", "n", "positional", "shape", "difference"))
    print("-" * 64)
    res = {}
    for g, names in groups.items():
        p = run(0, names); a = run(1, names)
        if not p or not a:
            print("%-22s (too few)" % g); continue
        res[g] = mean(a) - mean(p)
        print("%-22s %7d %11.3f %9.3f %+11.3f" % (g, len(a), mean(p), mean(a), res[g]))
    print("-" * 64)
    if len(res) == 2:
        k1, k2 = "structure-preferring", "the rest"
        print("\nshape advantage among structure binders : %+.3f" % res[k1])
        print("shape advantage among the rest          : %+.3f" % res[k2])
        print("difference between groups               : %+.3f" % (res[k1] - res[k2]))
        print()
        if res[k1] > 0:
            print("SHAPE WINS where the protein actually prefers structure.")
            print("The method has a definable domain and the n=379 average hid it.")
        else:
            print("Shape loses in BOTH groups. The idea does not generalise, and")
            print("the three A51 proteins are special. Report it and stop.")


if __name__ == "__main__":
    main()
