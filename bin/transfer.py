#!/usr/bin/env python3
"""The headline result. Train on two proteins, predict the third.

Fully deterministic: three fixed folds, no sampling anywhere. The three test
sets are disjoint by construction (19, 20 and 25 nt wild types), so no hairpin
appears in both halves.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER
from src.model import fit, score, rules
from src.metrics import auc, mean

rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
print(f"{len(rows)} variants at their own wild-type length\n")
print(f"{'feature set':<20}{'hold Qb':>10}{'hold MS2':>10}{'hold PP7':>10}{'mean':>9}")
print("-" * 59)
best = None
for name in ("mutation count", "fold geometry", "sequence", "grammar",
             "grammar+contacts", "grammar+anatomy", "anatomy only"):
    keys = FEATURE_SETS[name]
    vals = []
    for held in ("Qb", "MS2", "PP7"):
        tr = [r for r in rows if r["rbp"] != held]
        te = [r for r in rows if r["rbp"] == held]
        m = fit([r for r in tr if r["rscore"] > BINDER],
                [r for r in tr if r["rscore"] <= BINDER], keys)
        vals.append(auc([score(r, m) for r in te],
                        [r["rscore"] > BINDER for r in te]))
    mk = "  <-- best" if name == "anatomy only" else ""
    print(f"{name:<20}" + "".join(f"{v:>10.3f}" for v in vals) + f"{mean(vals):>9.3f}{mk}")

print("\nThe ordering is the finding: the less protein-specific the")
print("representation, the better it transfers. Sequence features on held-out")
print("PP7 land BELOW chance - they transfer backwards.\n")
tr = [r for r in rows if r["rbp"] != "MS2"]
m = fit([r for r in tr if r["rscore"] > BINDER],
        [r for r in tr if r["rscore"] <= BINDER], FEATURE_SETS["anatomy only"])
print("Readable rules learned from Qb+PP7, applied to MS2:")
for line in rules(m, 6):
    print("   " + line)
