#!/usr/bin/env python3
"""Can the anatomy coordinates even be applied to RNAcompete?

RNAcompete (Ray et al. 2013 + Sasse et al. 2026) is the only public resource
with many RNA-binding proteins measured on ONE shared probe pool: 379 proteins
over 420 experiments on 241,357 probes. It is the only way to take this method
from n=3 to n in the hundreds.

But its probe pool was deliberately designed for LOW base-pairing. If the
probes do not fold, there is no anatomy to index them by, and the method
cannot be tested there at all. This script measures that before anything is
built on top of it.

Input: RBD_v3_design_unified.txt from
  https://hugheslab.ccbr.utoronto.ca/supplementary-data/RNAcompete_eukarya/
Columns (the header names only 10 of 14): 5 probe id, 10 set, 12 RNA,
13 dot-bracket, 14 MFE. Structure and MFE ship with the design, so nothing
needs folding here.

Deterministic: a pass over the file, no sampling.
"""
import os, sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from src.anatomy import parse

# Katz/A51 for comparison, from bin/audit.py over interactions.csv.
A51_MEDIAN_MFE = -6.6
A51_LEN = "17 to 25"


def survey(path):
    n = unpaired = parsed = 0
    hairpins, loops, sets = Counter(), Counter(), Counter()
    mfes, lens = [], []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 14 or not p[4].startswith("RBD"):
                continue
            rna, db = p[11], p[12]
            try:
                mfe = float(p[13])
            except ValueError:
                continue
            if not db or len(db) != len(rna):
                continue
            n += 1
            mfes.append(mfe)
            lens.append(len(rna))
            sets["SetA" if "SetA" in p[9] else ("SetB" if "SetB" in p[9] else "other")] += 1
            if "(" not in db:
                unpaired += 1
                hairpins[0] += 1
                continue
            st, pr = [], {}
            for i, c in enumerate(db):
                if c == "(":
                    st.append(i)
                elif c == ")" and st:
                    pr[st.pop()] = i
            hairpins[sum(1 for j, i in pr.items()
                         if all(db[k] == "." for k in range(j + 1, i)))] += 1
            roles, g = parse(db)
            if roles:
                parsed += 1
                loops[g["loop"]] += 1
    return dict(n=n, unpaired=unpaired, parsed=parsed, hairpins=hairpins,
                loops=loops, sets=sets, mfes=sorted(mfes), lens=sorted(lens))


def main():
    if len(sys.argv) < 2:
        sys.exit("usage: rnacompete_survey.py RBD_v3_design_unified.txt")
    s = survey(sys.argv[1])
    n, mfes, lens = s["n"], s["mfes"], s["lens"]
    print("=" * 70)
    print("RNACOMPETE PROBE POOL")
    print("=" * 70)
    print("probes with sequence and structure : %d" % n)
    print("set split                          : %s" % dict(s["sets"]))
    print("length                             : %d to %d, median %d"
          % (lens[0], lens[-1], lens[len(lens) // 2]))
    print("MFE                                : %.2f to %.2f, median %.2f, mean %.2f"
          % (mfes[0], mfes[-1], mfes[len(mfes) // 2], sum(mfes) / n))
    print("  below -5 kcal/mol                : %5.1f%%"
          % (100 * sum(1 for m in mfes if m <= -5) / n))
    print("  exactly 0 (no structure at all)  : %5.1f%%"
          % (100 * sum(1 for m in mfes if m == 0) / n))
    print()
    print("hairpin loops per probe:")
    for k in sorted(s["hairpins"]):
        print("  %d : %7d  (%5.1f%%)" % (k, s["hairpins"][k], 100 * s["hairpins"][k] / n))
    print()
    print("=" * 70)
    print("CAN OUR COORDINATES DESCRIBE THEM?")
    print("=" * 70)
    acc = s["parsed"] / n
    print("anatomy parser accepts : %d of %d  (%.1f%%)" % (s["parsed"], n, 100 * acc))
    print("loop sizes (top):")
    for k, c in sorted(s["loops"].items())[:8]:
        print("  loop %2d : %7d  (%4.1f%%)" % (k, c, 100 * c / s["parsed"]))
    print()
    print("For comparison, the A51 sites are %s nt with median MFE %.1f." % (A51_LEN, A51_MEDIAN_MFE))
    print()
    if acc > 0.90:
        print("VERDICT: APPLICABLE. %.0f%% of probes carry a hairpin the coordinates" % (100 * acc))
        print("can describe, so the method can be tested at n in the hundreds.")
        print()
        print("CAVEAT, and it is a real one: these folds are weak. The median MFE is")
        print("%.2f against %.1f for the A51 sites, and only %.1f%% fall below -5."
              % (mfes[len(mfes) // 2], A51_MEDIAN_MFE,
                 100 * sum(1 for m in mfes if m <= -5) / n))
        print("A structure this marginal is predicted, not necessarily present in")
        print("solution. So a null result here would not disprove the method -- it")
        print("would say the pool lacks the structure the method reads. A positive")
        print("result, on this pool, would be the stronger claim.")
    else:
        print("VERDICT: NOT APPLICABLE. Too few probes carry a describable hairpin.")


if __name__ == "__main__":
    main()
