#!/usr/bin/env python3
"""The REAL method at n=379, as one-shot transfer.

The n=379 run tested a weaker cousin, because RNAcompete has no reference
sites. This runs the actual thing. For each held-out protein, exactly ONE
probe is revealed -- its highest-scoring probe in the TRAINING half -- and
every other probe is described by how it differs from that reference, role by
role in the shared shape frame. The model is trained on other proteins'
reference-relative descriptions and never sees the held-out protein otherwise.

Why this is legitimate rather than leakage: the reference comes from SetA, the
test is SetB, and the quantity revealed is one sequence, which is exactly what
the A51 setting supplies for free (MS2, PP7 and Qb all have published wild-type
operators). The claim becomes one-shot rather than zero-shot, which is weaker
and honest.

THE CONTROL IS THE POINT. The same one-shot protocol is run with a POSITIONAL
comparison -- does the base at absolute position i match the reference's base
at position i -- against the SHAPE comparison. Identical information revealed,
identical folds, identical model. Only the alignment differs.

Deterministic throughout.
"""
import hashlib, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from src.rnacompete import load_design, iter_matrix, binder_threshold, TOP_FRAC, Sparse
from src.oneshot import role_map, compare
from src.anatomy import REGIONS
from src.model import fit, score
from src.metrics import auc, mean

NFOLD = 5


def fold_of(name):
    return int(hashlib.md5(name.encode()).hexdigest(), 16) % NFOLD


def pos_compare(rna, ref_rna):
    """The control: match by absolute position instead of by role."""
    f = Sparse()
    same = 0
    n = min(len(rna), len(ref_rna))
    for i in range(min(n, 41)):
        f["p%d" % i] = "=" if rna[i] == ref_rna[i] else "x"
        same += rna[i] == ref_rna[i]
    f["nmatch"] = min(same, 12)
    f["dlen"] = max(-5, min(5, len(rna) - len(ref_rna)))
    return f


def main():
    d = sys.argv[1]
    stride = int(sys.argv[2]) if len(sys.argv) > 2 else 12
    mfe_max = float(os.environ.get("MFE_MAX", "0"))

    design = load_design(os.path.join(d, "design.txt"))
    shape, seqs, sets = {}, {}, {}
    for pid, (rna, db, mfe, st) in design.items():
        if mfe_max and mfe > mfe_max:
            continue
        m, g = role_map(rna, db)
        if m is None:
            continue
        g = dict(g); g["mfe"] = mfe
        shape[pid] = (m, g); seqs[pid] = rna; sets[pid] = st
    print("usable probes: %d%s" % (len(shape), (" (MFE <= %.1f)" % mfe_max) if mfe_max else ""))

    scores = {}
    probes, pos_of = [], {}
    for name in ("full_244.txt.gz", "norm_176.txt.gz"):
        path = os.path.join(d, name)
        if not os.path.exists(path):
            continue
        it = iter_matrix(path, want_probes=set(shape))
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

    scores = {k: v for k, v in scores.items() if len(v) >= 400}
    print("%d experiments usable\n" % len(scores))

    # the one revealed probe per protein: top scorer in SetA
    ref = {}
    for e, d_ in scores.items():
        best, bv = None, None
        for k, v in d_.items():
            if sets[probes[k]] != "SetA":
                continue
            if bv is None or v > bv:
                best, bv = k, v
        if best is not None:
            ref[e] = best
    print("proteins with a reference: %d\n" % len(ref))

    def run(kind):
        out = []
        for f in range(NFOLD):
            pos, neg = [], []
            test = []
            for e, d_ in scores.items():
                if e not in ref:
                    continue
                if fold_of(e) == f:
                    test.append(e); continue
                thr = binder_threshold(d_.values())
                if thr is None:
                    continue
                rk = ref[e]
                for k, v in d_.items():
                    if sets[probes[k]] != "SetA":
                        continue
                    ft = (compare(shape[probes[k]], shape[probes[rk]], REGIONS)
                          if kind == "shape" else pos_compare(seqs[probes[k]], seqs[probes[rk]]))
                    if ft is None:
                        continue
                    (pos if v >= thr else neg).append({"f": ft})
            if not pos or not neg or not test:
                continue
            keys = sorted({k for r in pos[:400] + neg[:400] for k in r["f"]})
            m = fit(pos, neg, keys)
            for e in test:
                d_ = scores[e]; thr = binder_threshold(d_.values())
                if thr is None:
                    continue
                rk = ref[e]
                sc, y = [], []
                for k, v in d_.items():
                    if sets[probes[k]] != "SetB":
                        continue
                    ft = (compare(shape[probes[k]], shape[probes[rk]], REGIONS)
                          if kind == "shape" else pos_compare(seqs[probes[k]], seqs[probes[rk]]))
                    if ft is None:
                        continue
                    sc.append(score({"f": ft}, m)); y.append(v >= thr)
                if len(sc) >= 100 and any(y) and not all(y):
                    out.append(auc(sc, y))
        return out

    print("%-12s %8s %9s %9s %14s" % ("alignment", "proteins", "mean AUC", "worst", "below chance"))
    print("-" * 56)
    res = {}
    for kind in ("positional", "shape"):
        v = run(kind)
        if not v:
            print("%-12s  no usable held-out proteins" % kind); continue
        res[kind] = mean(v)
        print("%-12s %8d %9.3f %9.3f %11d /%d"
              % (kind, len(v), mean(v), min(v), sum(1 for x in v if x < 0.5), len(v)))
    print("-" * 56)
    if len(res) == 2:
        print("\nshape minus positional: %+.3f" % (res["shape"] - res["positional"]))
        print("At n=3 the same contrast was +0.177.")
        print("The zero-shot n=379 run, which could NOT use a reference, gave -0.052.")


if __name__ == "__main__":
    main()
