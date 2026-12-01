#!/usr/bin/env python3
"""Improve the n=3 result from inside the shape framework.

The current 9 features count mutations per region. They discard two things
that are protein-independent and should matter:

  WHAT the base became. "A mutation in the loop" is one feature; "the second
  loop base became a G" is a different and much sharper one, and it is still
  portable because the role is shared across proteins.

  WHETHER A PAIR SURVIVED. A stem mutation that keeps the base pair intact
  (GC -> GU still pairs) is biophysically unlike one that breaks it. The
  current features cannot tell them apart.

Every addition stays in role coordinates, so nothing here reintroduces an
absolute position or a protein label. Each is tested on its own and in
combination, on the same nine directed transfers.

Deterministic: fixed splits, closed-form model, no sampling.
"""
import os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER, WT
from src.anatomy import parse, REGIONS
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
PAIRS = {("A","U"),("U","A"),("G","C"),("C","G"),("G","U"),("U","G")}


def enrich(rows):
    """Add role-identity and pair-survival features. Role coordinates only."""
    cache = {}
    for r in rows:
        db = r["structure"]
        if db not in cache:
            cache[db] = parse(db)
        roles, g = cache[db]
        f = r["f"]
        seq, wt = r["aptamer_rna"], WT[r["rbp"]]
        if roles is None or len(seq) != len(wt):
            for k in ("loop_to", "stem_to", "pair_broken", "pair_kept", "loop_from"):
                f[k] = "na"
            continue
        # pairing partner for every index
        st, partner = [], {}
        for i, c in enumerate(db):
            if c == "(":
                st.append(i)
            elif c == ")" and st:
                j = st.pop(); partner[j] = i; partner[i] = j
        broke = kept = 0
        loop_to = loop_from = stem_to = "-"
        for i in range(len(wt)):
            if seq[i] == wt[i]:
                continue
            region = roles[i][0] if i in roles else "flank"
            if region == "loop":
                # what it became, and what it was -- both in role space
                if loop_to == "-":
                    loop_to, loop_from = seq[i], wt[i]
            elif region in ("ustem5", "ustem3", "lstem5", "lstem3"):
                if stem_to == "-":
                    stem_to = seq[i]
                j = partner.get(i)
                if j is not None and j < len(seq):
                    if (seq[i], seq[j]) in PAIRS:
                        kept += 1
                    else:
                        broke += 1
        f["loop_to"] = loop_to
        f["loop_from"] = loop_from
        f["stem_to"] = stem_to
        f["pair_broken"] = min(broke, 4)
        f["pair_kept"] = min(kept, 4)
    return rows


def nine(rows, feats):
    out = []
    for a, b in permutations(P, 2):
        out.append(go(rows, {a}, b, feats))
    for held in P:
        out.append(go(rows, set(P) - {held}, held, feats))
    return out


def go(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    m = fit([r for r in tr if r["rscore"] > BINDER],
            [r for r in tr if r["rscore"] <= BINDER], feats)
    return auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te])


def main():
    rows = enrich(wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None))))
    base = FEATURE_SETS["anatomy only"]
    sets = {
        "shape (current, 9)":        base,
        "+ what the loop became":    base + ["loop_to"],
        "+ what it was and became":  base + ["loop_to", "loop_from"],
        "+ pair survival":           base + ["pair_broken", "pair_kept"],
        "+ what the stem became":    base + ["stem_to"],
        "ALL of the above":          base + ["loop_to", "loop_from", "stem_to",
                                             "pair_broken", "pair_kept"],
    }
    print("%d variants, nine directed transfers each\n" % len(rows))
    print("%-28s %5s %8s %8s %8s %8s" % ("feature set", "n", "mean", "worst", "best", "<chance"))
    print("-" * 70)
    ref = None
    for name, fs in sets.items():
        v = nine(rows, fs)
        if ref is None:
            ref = mean(v)
        tag = "" if name.startswith("shape (") else "  %+.3f" % (mean(v) - ref)
        print("%-28s %5d %8.3f %8.3f %8.3f %8d%s"
              % (name, len(fs), mean(v), min(v), max(v), sum(1 for x in v if x < .5), tag))
    print("-" * 70)
    print("\nSequence baseline on the same nine: 0.482 mean, 5 below chance.")


if __name__ == "__main__":
    main()
