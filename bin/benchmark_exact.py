#!/usr/bin/env python3
"""The whole benchmark with every random number removed.

Folds are assigned by a stable hash of the aptamer id, not by a seeded
shuffle: fold(id) = md5(id) mod 5. That is a fixed function of the data, so
there is one possible fold assignment and one possible answer. Hashing rather
than sorted-order-mod-k also avoids any artefact from ids being issued in a
meaningful order.

Every row is predicted exactly once, by a model that never saw its fold --
"out of fold" predictions -- so each method yields ONE pooled AUC and ONE
pooled Spearman per protein, not an average over resamples.

Usage: python3 -I bin/benchmark_exact.py [interactions.csv]
"""
import hashlib, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from collections import defaultdict
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER, WT
from src.model import fit, score
from src.metrics import auc, spearman, mean
from src.exact import clopper_pearson

K = 5
fold = lambda i: int(hashlib.md5(i.encode()).hexdigest(), 16) % K

rows = usable(load(sys.argv[1] if len(sys.argv) > 1 else None))
print(__doc__.split("Usage")[0])
print(f"{len(rows)} usable rows, {K} hash-assigned folds, no seed anywhere\n")

ORDER = ["mutation count", "design_class", "fold geometry", "sequence",
         "grammar", "grammar+contacts", "grammar+anatomy", "anatomy only"]

print("=" * 88)
print("WITHIN PROTEIN — out-of-fold AUC and Spearman, each row predicted exactly once")
print("=" * 88)
print(f"{'method':<20}" + "".join(f"{p+' AUC':>11}{p+' rho':>10}" for p in ("MS2", "Qb", "PP7")))
print("-" * 88)
for name in ORDER:
    keys = FEATURE_SETS[name]
    line = f"{name:<20}"
    for p in ("MS2", "Qb", "PP7"):
        sub = [r for r in rows if r["rbp"] == p]
        oof = {}
        for f in range(K):
            tr = [r for r in sub if fold(r["aptamer_id"]) != f]
            te = [r for r in sub if fold(r["aptamer_id"]) == f]
            if not te:
                continue
            m = fit([r for r in tr if r["rscore"] > BINDER],
                    [r for r in tr if r["rscore"] <= BINDER], keys)
            for r in te:
                oof[id(r)] = score(r, m)
        s = [oof[id(r)] for r in sub if id(r) in oof]
        y = [r["rscore"] for r in sub if id(r) in oof]
        line += f"{auc(s, [v > BINDER for v in y]):>11.3f}{spearman(s, y):>10.3f}"
    print(line)

print()
print("=" * 88)
print("CROSS PROTEIN — train on two, predict the third. Already deterministic.")
print("=" * 88)
same = wt_length_only(rows)
print(f"{'method':<20}{'hold Qb':>11}{'hold MS2':>11}{'hold PP7':>11}{'mean':>9}")
print("-" * 88)
for name in ORDER:
    if name == "design_class":
        continue
    keys = FEATURE_SETS[name]
    vals = []
    for held in ("Qb", "MS2", "PP7"):
        tr = [r for r in same if r["rbp"] != held]
        te = [r for r in same if r["rbp"] == held]
        m = fit([r for r in tr if r["rscore"] > BINDER],
                [r for r in tr if r["rscore"] <= BINDER], keys)
        vals.append(auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te]))
    print(f"{name:<20}" + "".join(f"{v:>11.3f}" for v in vals) + f"{mean(vals):>9.3f}")

print()
print("=" * 88)
print("DO CRYSTAL CONTACT MAPS EARN THEIR PLACE? Paired, per fold, nothing sampled.")
print("=" * 88)
print(f"{'protein':<8}{'without':>9}{'with':>9}{'delta':>9}   per-fold deltas")
print("-" * 88)
for p in ("MS2", "Qb", "PP7"):
    sub = [r for r in wt_length_only(rows) if r["rbp"] == p]
    pooled = []
    per = []
    for keys in (FEATURE_SETS["grammar"], FEATURE_SETS["grammar+contacts"]):
        oof, byfold = {}, []
        for f in range(K):
            tr = [r for r in sub if fold(r["aptamer_id"]) != f]
            te = [r for r in sub if fold(r["aptamer_id"]) == f]
            if len(te) < 20:
                continue
            m = fit([r for r in tr if r["rscore"] > BINDER],
                    [r for r in tr if r["rscore"] <= BINDER], keys)
            sc = [score(r, m) for r in te]
            byfold.append(auc(sc, [r["rscore"] > BINDER for r in te]))
            for r, v in zip(te, sc):
                oof[id(r)] = v
        s = [oof[id(r)] for r in sub if id(r) in oof]
        y = [r["rscore"] > BINDER for r in sub if id(r) in oof]
        pooled.append(auc(s, y))
        per.append(byfold)
    d = pooled[1] - pooled[0]
    deltas = [b - a for a, b in zip(per[0], per[1])]
    nup = sum(1 for x in deltas if x > 0)
    print(f"{p:<8}{pooled[0]:>9.3f}{pooled[1]:>9.3f}{d:>+9.3f}   "
          + " ".join(f"{x:+.3f}" for x in deltas) + f"   ({nup}/{len(deltas)} up)")
print("\nA feature earns its place only if the gain is consistent across folds")
print("and large enough to matter. Read the per-fold column, not just the mean.")
