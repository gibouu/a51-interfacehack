#!/usr/bin/env python3
"""Answer the sharpest critique: is this just library provenance?

THE CRITIQUE. Every feature here is "distance from this protein's wild-type
site, decomposed by region". A reviewer will say that is a sophisticated
re-encoding of which protein the library was DESIGNED for, not RNA-protein
physics. A single binary feature -- was this RNA designed for the protein now
being tested -- reportedly reaches AUC 0.54-0.61 on the full dataset.

THE TEST. Three checks, in order of how much they would hurt.

  1. Do our splits share any sequence at all?
  2. How strong is the provenance feature ALONE in our subset?
  3. Does shape still beat sequence with provenance HELD CONSTANT -- run the
     nine transfers inside the cognate rows only, and inside the non-cognate
     rows only. If shape is re-encoding provenance, it collapses in both.

Also sweeps the A-form twist angle, because a collaborator's thesis proposes
cos(32.7 degrees * delta_stem_length) as helical phase and the claim is
checkable in one command.

Deterministic throughout.
"""
import math, os, sys
from collections import Counter
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER, WT
from src.anatomy import parse
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
SHAPE = FEATURE_SETS["anatomy only"]
SEQ = FEATURE_SETS["sequence"]


def cognate(r):
    return 1 if r["design_class"].lower().startswith(r["rbp"].lower()[:3]) else 0


def go(sub, train, test, feats):
    tr = [r for r in sub if r["rbp"] in train]
    te = [r for r in sub if r["rbp"] == test]
    pos = [r for r in tr if r["rscore"] > BINDER]
    neg = [r for r in tr if r["rscore"] <= BINDER]
    if len(pos) < 25 or len(neg) < 25 or len(te) < 80:
        return float("nan")
    y = [r["rscore"] > BINDER for r in te]
    if not any(y) or all(y):
        return float("nan")
    m = fit(pos, neg, feats)
    return auc([score(r, m) for r in te], y)


def nine(sub, feats):
    out = [go(sub, {a}, b, feats) for a, b in permutations(P, 2)]
    out += [go(sub, set(P) - {h}, h, feats) for h in P]
    return [v for v in out if v == v]


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    for r in rows:
        r["f"]["cog"] = cognate(r)

    print("1. DO OUR SPLITS SHARE ANY SEQUENCE?")
    s = {p: {r["aptamer_rna"] for r in rows if r["rbp"] == p} for p in P}
    for a, b in (("MS2", "PP7"), ("MS2", "Qb"), ("PP7", "Qb")):
        print("   %-12s %d shared" % ("%s n %s" % (a, b), len(s[a] & s[b])))
    print("   The wild types are 19, 20 and 25 nt, so this is disjoint by construction.\n")

    print("2. HOW STRONG IS PROVENANCE ALONE?")
    print("   %-8s %10s %10s %12s" % ("held out", "cognate", "non-cog", "AUC alone"))
    for held in P:
        te = [r for r in rows if r["rbp"] == held]
        rate = lambda v: 100 * sum(1 for r in v if r["rscore"] > BINDER) / len(v) if v else 0
        print("   %-8s %9.1f%% %9.1f%% %12.3f"
              % (held, rate([r for r in te if r["f"]["cog"]]),
                 rate([r for r in te if not r["f"]["cog"]]),
                 auc([r["f"]["cog"] for r in te], [r["rscore"] > BINDER for r in te])))

    print("\n3. DOES SHAPE SURVIVE WITH PROVENANCE HELD CONSTANT?")
    print("   %-22s %8s %9s %9s %8s" % ("stratum", "shape", "sequence", "gap", "n"))
    print("   " + "-" * 60)
    for lbl, sub in (("all rows", rows),
                     ("cognate only", [r for r in rows if r["f"]["cog"]]),
                     ("non-cognate only", [r for r in rows if not r["f"]["cog"]])):
        a, b = nine(sub, SHAPE), nine(sub, SEQ)
        if a and b:
            print("   %-22s %8.3f %9.3f %+9.3f %8d"
                  % (lbl, mean(a), mean(b), mean(a) - mean(b), len(sub)))

    print("\n4. IS 32.7 DEGREES PER BASE PAIR DOING ANY WORK?")
    cache, wtf = {}, {}
    for r in rows:
        if r["aptamer_rna"] == WT[r["rbp"]]:
            wtf[r["rbp"]] = r["structure"]
    dl = []
    for r in rows:
        db = r["structure"]
        if db not in cache:
            cache[db] = parse(db)
        g = cache[db][1]
        wg = cache.setdefault(wtf[r["rbp"]], parse(wtf[r["rbp"]]))[1]
        dl.append((g["up"] - wg["up"]) if (g and wg) else 0)
    y = [r["rscore"] > BINDER for r in rows]
    print("   %-12s %9s" % ("theta", "AUC"))
    for th in (10, 20, 25, 32.7, 36, 45, 60, 90, 180):
        print("   %-12s %9.4f" % (th, auc([math.cos(math.radians(th * d)) for d in dl], y)))
    print("   %-12s %9.4f   <- no geometry at all" % ("|dL| only", auc([-abs(d) for d in dl], y)))
    print("\n   Identical from 10 to 36 degrees, and |dL| alone matches exactly.")
    print("   The A-form geometry contributes nothing identifiable.")


if __name__ == "__main__":
    main()
