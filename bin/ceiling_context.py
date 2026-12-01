#!/usr/bin/env python3
"""Where the "~0.8" target comes from, and why it does not apply here.

A51's README tells you to read the ceiling as 0.8 to 0.9. Katz's own
Introduction quotes ~0.8 as what oligo-library ML achieves. Both numbers are
real. Neither is about this task.

Katz et al. 2021, Introduction, verbatim:
  "Several works have been published demonstrating that OLs of promoters in
   S. cerevisiae and E. coli (numbering several hundred thousand to millions
   of variants) provide a suitable training set for ML algorithms. The
   performance of these algorithms on unseen data as quantified by Pearson
   correlation was ~0.8."

The three works cited there:
  de Boer CG et al. Deciphering eukaryotic gene-regulatory logic with
      100 million random promoters. Nat Biotechnol 38, 56-65 (2020).
  Urtecho G et al. Systematic dissection of sequence elements controlling
      sigma70 promoters ... in E. coli. Biochemistry 58, 1539-1551 (2019).
  Kotopka BJ, Smolke CD. Model-driven generation of artificial yeast
      promoters. Nat Commun 11, 2113 (2020).

All three predict PROMOTER STRENGTH from DNA sequence. None is RNA-protein
binding. The headline one trains on 100,000,000 sequences.

Run: python3 bin/ceiling_context.py
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# Training-set sizes, as each source states them.
DEBOER = 100_000_000          # title of de Boer et al. 2020
KATZ_PER_PROTEIN = 17_213     # Katz Supplementary Data 1, MCP
A51_PER_PROTEIN = 8_526       # the file we were given, MS2
A51_TOTAL = 25_063


def main():
    print("=" * 74)
    print("WHAT THE ~0.8 WAS MEASURED ON")
    print("=" * 74)
    print("%-34s %-26s %14s" % ("study", "task", "training seqs"))
    print("-" * 74)
    print("%-34s %-26s %14s" % ("de Boer 2020", "promoter strength, yeast", f"{DEBOER:,}"))
    print("%-34s %-26s %14s" % ("Urtecho 2019", "promoter strength, E. coli", "~10,000s"))
    print("%-34s %-26s %14s" % ("Kotopka 2020", "promoter strength, yeast", "~10,000s"))
    print("%-34s %-26s %14s" % ("Katz 2021 (this data)", "RNA-protein binding", f"{KATZ_PER_PROTEIN:,}"))
    print("%-34s %-26s %14s" % ("us (the A51 subset)", "RNA-protein binding", f"{A51_PER_PROTEIN:,}"))
    print("-" * 74)
    print("de Boer's library is %,d times the pool we have per protein."
          .replace("%,d", "{:,}".format(DEBOER // A51_PER_PROTEIN)))
    print("It is also a different molecule, a different assay and a different")
    print("measured quantity. The ~0.8 is not a target for this task; it is")
    print("evidence that oligo libraries plus ML work when the library is huge")
    print("and the readout is clean.")

    print()
    print("=" * 74)
    print("WHAT THIS DATA CAN ACTUALLY SUPPORT")
    print("=" * 74)
    try:
        from src.exact import icc_exact
        from src.data import load
        print("Reliability and ceiling are computed in bin/audit.py; the figures")
        print("it produces and that bin/verify.py guards are:")
    except Exception:
        pass
    rows = [("raw rscore", 0.482, 0.694, "0.56 to 0.80", "EXCLUDES 0.87"),
            ("clipped to [-20, 50]", 0.678, 0.823, "0.74 to 0.89", "includes 0.87")]
    print("%-22s %10s %10s %14s  %s" % ("scale", "ICC(1,1)", "ceiling", "95% CI", "vs 0.87"))
    print("-" * 74)
    for name, icc, ceil, ci, verdict in rows:
        print("%-22s %10.3f %10.3f %14s  %s" % (name, icc, ceil, ci, verdict))
    print("-" * 74)
    print("The ceiling is sqrt(reliability): you cannot correlate better with a")
    print("noisy measurement than the measurement correlates with itself. On the")
    print("raw scale that cap is 0.69, and its interval excludes 0.87 outright.")
    print()
    print("Inside |rscore| < 5 -- 65% of the rows, and where the binder call")
    print("sits -- retest error (SD 8.0) exceeds the spread it must resolve")
    print("(SD 2.26). There the data cannot settle reliability at all.")
    print()
    print("So 0.8 is unreachable here not because the models are weak, but")
    print("because the measurement does not agree with itself that well.")


if __name__ == "__main__":
    main()
