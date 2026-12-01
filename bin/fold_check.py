#!/usr/bin/env python3
"""Can we reproduce the dataset's own secondary structures by folding?

This decides whether the method can be applied to ANY other dataset. Our
anatomy coordinates are read off a dot-bracket string. The A51 file ships one
precomputed. Every other dataset ships only sequences. So: does folding the
sequence ourselves give back the structure they shipped?

If yes, the method travels to any dataset that has sequences.
If no, the method is stuck on this one file.

Deterministic: ViennaRNA MFE folding at default parameters, no sampling.
"""
import os, sys, random
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "vendor"))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

try:
    import RNA
except ImportError:
    sys.exit("ViennaRNA not importable. pip install --target vendor ViennaRNA")

from src.data import load, usable
from src.anatomy import parse

rows = usable(load(sys.argv[1] if len(sys.argv) > 1 else None))
print("ViennaRNA %s, %d rows\n" % (RNA.__version__, len(rows)))

exact = mfe_close = anat_same = 0
mfe_err = []
worst = []
for r in rows:
    seq = r["aptamer_rna"]
    their_db, their_mfe = r["structure"], r["mfe"]
    our_db, our_mfe = RNA.fold(seq.replace("U", "T").replace("T", "U"))
    if our_db == their_db:
        exact += 1
    d = our_mfe - their_mfe
    mfe_err.append(d)
    if abs(d) < 0.25:
        mfe_close += 1
    # The question that actually matters: do the ANATOMY COORDINATES agree?
    a, _ = parse(their_db)
    b, _ = parse(our_db)
    if a and b and len(a) == len(b) and all(a[i] == b.get(i) for i in a):
        anat_same += 1
    elif len(worst) < 5 and our_db != their_db:
        worst.append((seq, their_db, our_db, their_mfe, our_mfe))

n = len(rows)
print("%-44s %7d / %d  (%5.1f%%)" % ("structure reproduced exactly", exact, n, 100*exact/n))
print("%-44s %7d / %d  (%5.1f%%)" % ("MFE within 0.25 kcal/mol", mfe_close, n, 100*mfe_close/n))
print("%-44s %7d / %d  (%5.1f%%)" % ("ANATOMY COORDINATES identical", anat_same, n, 100*anat_same/n))
mfe_err.sort()
print("\nMFE difference (ours minus theirs):")
print("  median %+.3f   mean %+.3f   min %+.3f   max %+.3f"
      % (mfe_err[n//2], sum(mfe_err)/n, mfe_err[0], mfe_err[-1]))

if worst:
    print("\nExamples where the string differs:")
    for seq, t, o, tm, om in worst:
        print("  %s" % seq)
        print("    theirs %s  %.1f" % (t, tm))
        print("    ours   %s  %.1f" % (o, om))

print("\n%s" % ("-" * 70))
if anat_same / n > 0.95:
    print("VERDICT: folding reproduces the coordinates. The method is portable to")
    print("any dataset that ships sequences -- which is all of them.")
else:
    print("VERDICT: folding does NOT reproduce the coordinates well enough.")
    print("Applying this to another dataset would not be measuring the same thing.")
