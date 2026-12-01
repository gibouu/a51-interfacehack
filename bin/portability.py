#!/usr/bin/env python3
"""Does the headline result depend on Katz's folding pipeline?

The anatomy coordinates are read off a dot-bracket string. The A51 file ships
one precomputed; every other dataset in the world ships only sequences. So the
method is portable only if folding the sequences OURSELVES gives the same
answer.

This replaces every shipped dot-bracket with our own ViennaRNA MFE fold,
re-derives every feature from scratch, and reruns the hold-one-protein-out
transfer experiment.

Needs ViennaRNA:  bin/setup_fold.sh
Deterministic: MFE folding, fixed model details, no sampling anywhere.
"""
import os, sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "vendor"))
sys.path.insert(0, ROOT)

try:
    import RNA
except ImportError:
    sys.exit("ViennaRNA not importable. Run bin/setup_fold.sh first.")

from src.data import load, usable, wt_length_only, featurise, FEATURE_SETS, BINDER
from src.model import fit, score
from src.metrics import auc, mean
from src.anatomy import parse

P = ("Qb", "MS2", "PP7")
SETS = ("sequence", "grammar", "anatomy only")
# From bin/transfer.py on the shipped dot-brackets.
SHIPPED = {"sequence": 0.472, "grammar": 0.506, "anatomy only": 0.649}

DANGLES, NOLP = 2, 1


def refold(rows):
    md = RNA.md()
    md.dangles, md.noLP = DANGLES, NOLP
    cache = {}
    agree = 0
    for r in rows:
        s = r["aptamer_rna"]
        if s not in cache:
            cache[s] = RNA.fold_compound(s, md).mfe()
        db, m = cache[s]
        if db == r["structure"]:
            agree += 1
        r["structure"], r["mfe"] = db, m
    return agree


def transfer(data, name):
    feats = FEATURE_SETS[name]
    out = []
    for held in P:
        tr = [r for r in data if r["rbp"] != held]
        te = [r for r in data if r["rbp"] == held]
        m = fit([r for r in tr if r["rscore"] > BINDER],
                [r for r in tr if r["rscore"] <= BINDER], feats)
        out.append(auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te]))
    return out


def main():
    rows = load(sys.argv[1] if len(sys.argv) > 1 else None)
    n = len(rows)
    agree = refold(rows)
    print("ViennaRNA %s, dangles=%d noLP=%d" % (RNA.__version__, DANGLES, NOLP))
    print("Our fold reproduces their shipped dot-bracket on %d of %d rows (%.1f%%).\n"
          % (agree, n, 100.0 * agree / n))

    pc = {k: parse(k) for k in {r["structure"] for r in rows}}
    for r in rows:
        r["f"] = featurise(r, pc)
    data = wt_length_only(usable(rows))
    print("%d variants at their own wild-type length.\n" % len(data))

    print("%-16s%9s%10s%10s%9s %12s %9s"
          % ("feature set", "hold Qb", "hold MS2", "hold PP7", "mean", "shipped", "change"))
    print("-" * 77)
    res = {}
    for name in SETS:
        a = transfer(data, name)
        res[name] = mean(a)
        print("%-16s%9.3f%10.3f%10.3f%9.3f %12.3f %+9.3f"
              % (name, *a, mean(a), SHIPPED[name], mean(a) - SHIPPED[name]))
    print("-" * 77)

    d = res["anatomy only"] - SHIPPED["anatomy only"]
    gap = res["anatomy only"] - res["sequence"]
    print("\nanatomy moves %+.3f when we fold the sequences ourselves." % d)
    print("anatomy still beats sequence features by %+.3f (shipped gap +0.177)." % gap)
    print()
    if abs(d) < 0.04 and gap > 0.10:
        print("VERDICT: PORTABLE. The result does not come from their folding")
        print("pipeline. It can be applied to any dataset that ships sequences,")
        print("which removes the only technical barrier to scaling past 3 proteins.")
    else:
        print("VERDICT: NOT PORTABLE. The result depends on their folding, so")
        print("applying it to another dataset would not measure the same thing.")


if __name__ == "__main__":
    main()
