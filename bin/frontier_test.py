#!/usr/bin/env python3
"""Does the 'frontier' 12-feature physics set beat our nine shape features?

Implements the three ideas from a collaborator's thesis and tests them on OUR
nine directed transfers, so the comparison is like for like. The thesis claims
0.673 mean and 9 of 9 wins against our 0.636; those numbers were produced by a
different system and have not been independently reproduced.

The three ideas:
  GOLDILOCKS   a thermodynamic window: too stable and the hairpin blocks the
               ribosome at zero protein (no dynamic range), too loose and it
               crashes. Verified separately: below -10 kcal/mol, 1 of 1,668
               rows has rscore > 10, against a 1.58% baseline -- a 25-fold
               depletion, and the crash rate climbs monotonically from 2.2%
               to 33.6%. The phenomenon is real.
  TWIST        A-form RNA adds 32.7 degrees of twist per base pair, so changing
               upper-stem length rotates the loop pocket relative to the bulge
               pocket. Feature: cos(32.7 * delta_upper_stem).
  POSTURE      decompose stem mutations into pairs BROKEN versus pairs still
               PAIRED after mutation, since a compensating A-U -> G-C should be
               tolerated where A-U -> A-C is not.

Deterministic throughout.
"""
import math, os, sys
from itertools import permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, FEATURE_SETS, BINDER, WT
from src.anatomy import parse
from src.model import fit, score
from src.metrics import auc, mean

P = ("MS2", "PP7", "Qb")
BASE = FEATURE_SETS["anatomy only"]
PAIRS = {("A","U"),("U","A"),("G","C"),("C","G"),("G","U"),("U","G")}
TWIST = 32.7


def add(rows):
    wtfold = {}
    for r in rows:
        if r["aptamer_rna"] == WT[r["rbp"]]:
            wtfold[r["rbp"]] = r["structure"]
    cache = {}
    for r in rows:
        db = r["structure"]
        if db not in cache:
            cache[db] = parse(db)
        roles, g = cache[db]
        f, seq, wt = r["f"], r["aptamer_rna"], WT[r["rbp"]]
        mfe = r["mfe"]

        # GOLDILOCKS: inside the window, and how far from its centre
        f["gold"] = 1 if -9.5 <= mfe <= -3.8 else 0
        f["gold_d"] = min(4, int(abs(mfe + 6.65)))
        f["deadlock"] = 1 if mfe < -10 else 0
        f["crashzone"] = 1 if mfe > -4 else 0

        if roles is None or len(seq) != len(wt):
            for k in ("twist", "bp_brk_up", "bp_cmp_up", "bp_brk_low", "bp_cmp_low", "bulgeA"):
                f[k] = "na"
            continue

        # TWIST: upper-stem length change rotates the two pockets apart
        wdb = wtfold.get(r["rbp"])
        wg = cache.setdefault(wdb, parse(wdb))[1] if wdb else None
        dup = (g["up"] - wg["up"]) if wg else 0
        f["twist"] = int(round(2 * math.cos(math.radians(TWIST * dup))))

        # POSTURE: broken versus compensated stem pairs
        st, partner = [], {}
        for i, c in enumerate(db):
            if c == "(":
                st.append(i)
            elif c == ")" and st:
                j = st.pop(); partner[j] = i; partner[i] = j
        brk = {"up": 0, "low": 0}; cmp_ = {"up": 0, "low": 0}
        for i in range(len(wt)):
            if seq[i] == wt[i] or i not in roles:
                continue
            reg = roles[i][0]
            if reg in ("ustem5", "ustem3"):
                key = "up"
            elif reg in ("lstem5", "lstem3"):
                key = "low"
            else:
                continue
            j = partner.get(i)
            if j is not None and j < len(seq) and (seq[i], seq[j]) in PAIRS:
                cmp_[key] += 1
            else:
                brk[key] += 1
        f["bp_brk_up"] = min(brk["up"], 3); f["bp_cmp_up"] = min(cmp_["up"], 3)
        f["bp_brk_low"] = min(brk["low"], 3); f["bp_cmp_low"] = min(cmp_["low"], 3)
        li = g["li"]
        f["bulgeA"] = 1 if (g["bulge"] and li - 1 >= 0 and seq[li-1] in "AG") else 0
    return rows


def nine(rows, feats):
    out = []
    for a, b in permutations(P, 2):
        out.append(go(rows, {a}, b, feats))
    for h in P:
        out.append(go(rows, set(P) - {h}, h, feats))
    return out


def go(rows, train, test, feats):
    tr = [r for r in rows if r["rbp"] in train]
    te = [r for r in rows if r["rbp"] == test]
    m = fit([r for r in tr if r["rscore"] > BINDER],
            [r for r in tr if r["rscore"] <= BINDER], feats)
    return auc([score(r, m) for r in te], [r["rscore"] > BINDER for r in te])


def main():
    rows = add(wt_length_only(usable(load(sys.argv[1] if len(sys.argv) > 1 else None))))
    GOLD = ["gold", "gold_d", "deadlock", "crashzone"]
    POST = ["bp_brk_up", "bp_cmp_up", "bp_brk_low", "bp_cmp_low"]
    sets = {
        "ours: 9 shape features":        BASE,
        "+ Goldilocks only":             BASE + GOLD,
        "+ twist only":                  BASE + ["twist"],
        "+ posture only":                BASE + POST,
        "+ bulge purine only":           BASE + ["bulgeA"],
        "ALL THREE (the thesis set)":    BASE + GOLD + ["twist"] + POST + ["bulgeA"],
        "physics ONLY (no shape)":       GOLD + ["twist"] + POST + ["bulgeA"],
    }
    print("%d variants, nine directed transfers each\n" % len(rows))
    print("%-30s %5s %8s %8s %8s %8s" % ("feature set", "n", "mean", "worst", "best", "<chance"))
    print("-" * 74)
    ref = None
    for name, fs in sets.items():
        v = nine(rows, fs)
        if ref is None:
            ref = mean(v)
        d = "" if name.startswith("ours") else "   %+.3f" % (mean(v) - ref)
        print("%-30s %5d %8.3f %8.3f %8.3f %8d%s"
              % (name, len(fs), mean(v), min(v), max(v), sum(1 for x in v if x < .5), d))
    print("-" * 74)
    print("\nThe thesis claims 0.673 mean and 9 of 9 wins over our 0.636.")
    print("Our computed ceiling for this data is 0.645 to 0.698, so a figure")
    print("inside that band is not evidence of a better method.")


if __name__ == "__main__":
    main()
