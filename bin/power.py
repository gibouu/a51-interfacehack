#!/usr/bin/env python3
"""How many proteins does the deciding experiment actually need?

The comparison is PAIRED: every held-out protein is scored under both
descriptions, so what matters is the spread of the per-protein DIFFERENCE,
not the spread of either score. That is a large saving, and it is why this
experiment is smaller than it looks.

Inputs are stated, not assumed silently:
  sd_diff   spread of the per-protein difference in AUC. NPBIP reports
            0.414 +/- 0.20 for per-protein performance on RNAcompete; a
            paired difference is tighter, so 0.08 to 0.15 brackets it.
  effect    the difference worth detecting. Our n=3 saw +0.177, which no one
            should expect to hold; +0.05 is a difference that would still
            matter, and +0.03 is near the floor of usefulness.

Normal approximation for a paired two-sided test:
  n = ((z_alpha/2 + z_beta) * sd / effect)^2
Written out rather than imported, like the rest of src/exact.py.

Run: python3 bin/power.py
"""

def phi_inv(p):
    """Inverse standard normal, Acklam's rational approximation. |err| < 1.2e-9."""
    a = [-3.969683028665376e+01, 2.209460984245205e+02, -2.759285104469687e+02,
         1.383577518672690e+02, -3.066479806614716e+01, 2.506628277459239e+00]
    b = [-5.447609879822406e+01, 1.615858368580409e+02, -1.556989798598866e+02,
         6.680131188771972e+01, -1.328068155288572e+01]
    c = [-7.784894002430293e-03, -3.223964580411365e-01, -2.400758277161838e+00,
         -2.549732539343734e+00, 4.374664141464968e+00, 2.938163982698783e+00]
    d = [7.784695709041462e-03, 3.224671290700398e-01, 2.445134137142996e+00,
         3.754408661907416e+00]
    pl, ph = 0.02425, 1 - 0.02425
    if p < pl:
        q = (-2 * __import__("math").log(p)) ** 0.5
        return (((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    if p > ph:
        q = (-2 * __import__("math").log(1 - p)) ** 0.5
        return -(((((c[0]*q+c[1])*q+c[2])*q+c[3])*q+c[4])*q+c[5]) / ((((d[0]*q+d[1])*q+d[2])*q+d[3])*q+1)
    q = p - 0.5; r = q * q
    return (((((a[0]*r+a[1])*r+a[2])*r+a[3])*r+a[4])*r+a[5])*q / (((((b[0]*r+b[1])*r+b[2])*r+b[3])*r+b[4])*r+1)


def n_needed(effect, sd, alpha=0.05, power=0.80):
    z = phi_inv(1 - alpha / 2) + phi_inv(power)
    import math
    return math.ceil((z * sd / effect) ** 2)


def main():
    EFFECTS = (0.03, 0.05, 0.08, 0.10, 0.177)
    SDS = (0.08, 0.10, 0.15, 0.20)
    print("=" * 72)
    print("PROTEINS NEEDED, paired two-sided test, alpha 0.05, power 0.80")
    print("=" * 72)
    print("%-26s" % "difference to detect" + "".join("  sd=%.2f" % s for s in SDS))
    print("-" * 72)
    for e in EFFECTS:
        tag = "  <- what n=3 showed" if e == 0.177 else ""
        print("%-26s" % ("AUC +%.3f" % e)
              + "".join("%8d" % n_needed(e, s) for s in SDS) + tag)
    print("-" * 72)
    print()
    print("Read the middle of the table, not the corners. At sd 0.10 and a")
    print("difference of +0.05 -- a third of what n=3 showed, and still worth")
    print("having -- the experiment needs %d proteins." % n_needed(0.05, 0.10))
    print()
    print("That is the number that matters: this is a %d-protein screen, not a"
          % n_needed(0.05, 0.10))
    print("379-protein one. The paired design is what makes it affordable.")
    print()
    print("Add a margin for proteins that fail QC or turn out not to bind a")
    print("structured site at all. Budget %d, expect to analyse %d."
          % (int(n_needed(0.05, 0.10) * 1.6), n_needed(0.05, 0.10)))
    print()
    print("=" * 72)
    print("LIBRARY SIZE")
    print("=" * 72)
    nprot = int(n_needed(0.05, 0.10) * 1.6)
    per = 2000
    print("%d proteins x %d designed variants each = %s oligos"
          % (nprot, per, "{:,}".format(nprot * per)))
    print("Katz synthesised ~20,000 candidate sites at 5 barcodes = 100,000")
    print("oligos for 3 proteins. This is the same order of magnitude, spent")
    print("on breadth instead of depth -- which is the whole point.")


if __name__ == "__main__":
    main()
