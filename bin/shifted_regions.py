#!/usr/bin/env python3
"""THE CONTROL THAT COULD KILL THE CLAIM: do the named regions matter?

Our claim is that indexing mutations by their ROLE IN THE FOLD -- loop, upper
stem, bulge, lower stem -- is what makes a description transfer across
proteins. A collaborator raised the control that actually tests it: SHIFT the
region boundaries so the labels are wrong, and rerun. He reports that two
shifted controls OUTSCORED the real regions.

If a wrong parcelling does as well, then the gain is not "the fold's anatomy".
It is positional grouping of mutations near the hairpin, and the biological
story has to go.

Three nulls, each keeping the SAME NUMBER of regions and the same counting
scheme, so only the boundaries move:

  SHIFT k   rotate every region boundary k positions along the sequence
  BLOCKS    ignore the fold entirely; cut the site into equal contiguous blocks
  SCRAMBLE  assign each position to a region by a fixed hash of its index,
            destroying contiguity as well as correctness

Deterministic: fixed rotations, fixed hashing, no sampling.
"""
import hashlib, os, sys
from collections import Counter
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, BINDER, WT
from src.anatomy import parse, REGIONS
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
NREG = len(REGIONS)


def roles_real(db, cache):
    if db not in cache:
        cache[db] = parse(db)
    r, _g = cache[db]
    return {i: v[0] for i, v in r.items()} if r else None


def roles_shift(db, cache, k):
    base = roles_real(db, cache)
    if base is None:
        return None
    n = len(db)
    return {i: base[(i - k) % n] for i in range(n) if (i - k) % n in base}


def roles_blocks(db, cache):
    n = len(db)
    per = max(1, n // NREG)
    return {i: REGIONS[min(i // per, NREG - 1)] for i in range(n)}


def roles_scramble(db, cache):
    n = len(db)
    return {i: REGIONS[int(hashlib.md5(("%d" % i).encode()).hexdigest(), 16) % NREG]
            for i in range(n)}


def featurise(rows, roler, cache):
    for r in rows:
        seq, wt = r["aptamer_rna"], WT[r["rbp"]]
        rl = roler(r["structure"], cache)
        f = r["f"]
        if rl is None or len(seq) != len(wt):
            for rg in REGIONS:
                f["z_" + rg] = "na"
            f["z_n"] = "na"
            continue
        mut = [i for i in range(len(wt)) if seq[i] != wt[i]]
        c = Counter(rl.get(i, "flank") for i in mut)
        for rg in REGIONS:
            f["z_" + rg] = min(c.get(rg, 0), 4)
        f["z_n"] = min(len(mut), 9)
    return ["z_" + rg for rg in REGIONS] + ["z_n"]


def go(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    m = fit([r for r in tr if r["rscore"] > BINDER],
            [r for r in tr if r["rscore"] <= BINDER], feats)
    return auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te])


def nine(rows, feats):
    out = [go(rows, {a}, b, feats) for a, b in permutations(P, 2)]
    out += [go(rows, set(P) - {h}, h, feats) for h in P]
    return out


def main():
    rows = wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None)))
    cache = {}
    print("%d variants. Every row below uses the SAME counting scheme and the" % len(rows))
    print("SAME number of regions. Only the boundaries move.\n")
    print("%-30s %8s %8s %8s %9s" % ("region definition", "mean", "worst", "best", "vs real"))
    print("-" * 68)
    real = None
    variants = [("REAL fold regions", lambda d, c: roles_real(d, c))]
    for k in (1, 2, 3, 5, 7):
        variants.append(("shifted by %d" % k, (lambda kk: lambda d, c: roles_shift(d, c, kk))(k)))
    variants.append(("equal blocks, fold ignored", roles_blocks))
    variants.append(("hash-scrambled positions", roles_scramble))
    for name, roler in variants:
        feats = featurise(rows, roler, cache)
        v = nine(rows, feats)
        if real is None:
            real = mean(v)
        tag = "" if name.startswith("REAL") else "%+9.3f" % (mean(v) - real)
        print("%-30s %8.3f %8.3f %8.3f %9s"
              % (name, mean(v), min(v), max(v), tag))
    print("-" * 68)
    print("\nIf a wrong parcelling matches the real one, the gain is positional")
    print("grouping and not the fold's anatomy, and the biological story goes.")


if __name__ == "__main__":
    main()
