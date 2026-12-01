#!/usr/bin/env python3
"""On how many of the 420 proteins does shape actually win?

A mean over 420 proteins hides everything. This reports the paired per-protein
comparison: for each held-out protein, shape's AUC and the positional
control's, on identical folds and identical probes, and the distribution of
the difference.

The question it answers: does the method fail everywhere, or does it work on a
subset we could name?
"""
import hashlib, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.rnacompete import load_design, featurise, iter_matrix, binder_threshold
from src.model import fit, score
from src.metrics import auc, mean

NFOLD = 5
def fold_of(n): return int(hashlib.md5(n.encode()).hexdigest(), 16) % NFOLD


def main():
    d = sys.argv[1]; stride = int(sys.argv[2]) if len(sys.argv) > 2 else 16
    design = load_design(os.path.join(d, "design.txt"))
    scores, probes, pos_of = {}, [], {}
    for name in ("full_244.txt.gz", "norm_176.txt.gz"):
        path = os.path.join(d, name)
        if not os.path.exists(path): continue
        it = iter_matrix(path, want_probes=set(design)); exps = next(it)[0]
        for e in exps: scores[e] = {}
        seen = 0
        for _e, pid, _st, vals in it:
            if pid is None: continue
            seen += 1
            if seen % stride: continue
            if pid not in pos_of: pos_of[pid] = len(probes); probes.append(pid)
            k = pos_of[pid]
            for e, v in zip(exps, vals):
                try: f = float(v)
                except (TypeError, ValueError): continue
                if f == f: scores[e][k] = f
    feats, mfe, sets = {}, {}, {}
    for pid in probes:
        rna, db, m, st = design[pid]
        p, a = featurise(rna, db, m)
        if p is None: continue
        feats[pid] = (p, a); mfe[pid] = m; sets[pid] = st
    ok = {k for k, pid in enumerate(probes) if pid in feats}
    for e in list(scores): scores[e] = {k: v for k, v in scores[e].items() if k in ok}
    scores = {k: v for k, v in scores.items() if len(v) >= 400}
    del design
    kp = sorted({k for pid in feats for k in feats[pid][0]})
    ka = sorted({k for pid in feats for k in feats[pid][1]})
    print("%d probes, %d experiments\n" % (len(feats), len(scores)))

    per = defaultdict(dict)
    for which, keys, label in ((0, kp, "pos"), (1, ka, "shape")):
        for f in range(NFOLD):
            pos, neg = [], []
            for e in scores:
                if fold_of(e) == f: continue
                thr = binder_threshold(scores[e].values())
                if thr is None: continue
                for k, v in scores[e].items():
                    if sets[probes[k]] != "SetA": continue
                    (pos if v >= thr else neg).append({"f": feats[probes[k]][which]})
            if not pos or not neg: continue
            m = fit(pos, neg, keys)
            for e in scores:
                if fold_of(e) != f: continue
                thr = binder_threshold(scores[e].values())
                if thr is None: continue
                sc, y = [], []
                for k, v in scores[e].items():
                    if sets[probes[k]] != "SetB": continue
                    sc.append(score({"f": feats[probes[k]][which]}, m)); y.append(v >= thr)
                if len(sc) >= 100 and any(y) and not all(y):
                    per[e][label] = auc(sc, y)

    both = {e: v for e, v in per.items() if "pos" in v and "shape" in v}
    diffs = sorted((v["shape"] - v["pos"], e) for e, v in both.items())
    n = len(diffs)
    wins = [x for x in diffs if x[0] > 0]
    print("=" * 62)
    print("PER-PROTEIN, paired, %d proteins scored under both" % n)
    print("=" * 62)
    print("shape BEATS positional on : %d of %d  (%.0f%%)" % (len(wins), n, 100*len(wins)/n))
    print("shape loses on            : %d of %d  (%.0f%%)" % (n-len(wins), n, 100*(n-len(wins))/n))
    print()
    print("distribution of the difference:")
    for q, lbl in ((0, "worst"), (n//10, "10th pct"), (n//4, "25th"), (n//2, "median"),
                   (3*n//4, "75th"), (9*n//10, "90th pct"), (n-1, "best")):
        print("   %-10s %+.3f   (%s)" % (lbl, diffs[q][0], diffs[q][1]))
    print()
    print("the 10 proteins shape wins by the most:")
    for dv, e in diffs[-10:][::-1]:
        print("   %-14s shape %.3f  pos %.3f   %+.3f" % (e, both[e]["shape"], both[e]["pos"], dv))
    print()
    print("shape above chance on      : %d of %d" % (sum(1 for e in both if both[e]["shape"] > .5), n))
    print("positional above chance on : %d of %d" % (sum(1 for e in both if both[e]["pos"] > .5), n))
    print()
    big = [e for dv, e in diffs if dv > 0.05]
    print("proteins where shape wins by more than 0.05: %d" % len(big))
    if big:
        print("   their mean structure preference: %+.3f"
              % mean([mean([mfe[probes[k]] for k in list(scores[e])[:200]]) for e in big[:40]]))


if __name__ == "__main__":
    main()
