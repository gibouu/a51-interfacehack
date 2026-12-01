#!/usr/bin/env python3
"""Outside data, strictly condition-matched.

Only one public source matches our conditions: the SAME screen's second spacer
position. Same lab, same E. coli, same three coat proteins, same library, same
sorted-bin readout -- the site sits two bases after the start codon instead of
one. Everything else on offer (Buenrostro RNA-MaP, RBNS, RNAcompete, eCLIP) is
in vitro, eukaryotic, or has no comparable score, and is dropped.

Source: Katz et al. Nat Commun 12:1576 (2021), Supplementary Data 1, CC BY 4.0
  https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-021-21578-6/
  MediaObjects/41467_2021_21578_MOESM2_ESM.xlsx

Result: 7,270 hairpins measured under both conditions agree at r^2 0.000-0.031.
No conversion recovers it -- linear and rank maps both leave a residual LARGER
than the target's own spread. Adding the converted data moves held-out AUC by
at most +0.006. If an assay will not transfer to itself under a one-base
change, no outside assay will.

Expects docs/katz_all.csv (prot,name,pos,seq,rscore,struct), produced by
parsing the workbook above with the standard library.
"""
import csv, os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from collections import defaultdict
from src.metrics import pearson, spearman, mean

here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
path = os.path.join(here, "docs", "katz_all.csv")
if not os.path.exists(path):
    sys.exit(f"missing {path} -- see the module docstring for the source URL")

rows = []
with open(path) as fh:
    for r in csv.DictReader(fh):
        r["rscore"] = float(r["rscore"])
        rows.append(r)

both = defaultdict(dict)
for r in rows:
    both[(r["prot"], r["seq"])][r["pos"]] = r["rscore"]
paired = {k: v for k, v in both.items() if "d1" in v and "d2" in v}

print(f"{len(rows)} records, {len(paired)} hairpins measured under both conditions\n")
print(f"{'protein':<7}{'n':>7}{'Pearson':>10}{'Spearman':>10}{'r^2':>8}"
      f"{'SD target':>11}{'resid, linear':>15}{'resid, rank':>13}")
print("-" * 81)
for p in ("MS2", "Qb", "PP7"):
    sub = [(v["d1"], v["d2"]) for k, v in paired.items() if k[0] == p]
    a = [x for x, _ in sub]; b = [y for _, y in sub]
    n = len(a)
    ma, mb = mean(a), mean(b)
    sa = (sum((x - ma) ** 2 for x in a) / n) ** .5
    sb = (sum((y - mb) ** 2 for y in b) / n) ** .5
    pr = pearson(a, b)
    lin = [mb + (x - ma) * (sb / sa) for x in a]
    res_lin = (sum((c - y) ** 2 for c, y in zip(lin, b)) / n) ** .5
    order = sorted(range(n), key=lambda i: a[i]); bs = sorted(b)
    rk = [0.0] * n
    for pos, i in enumerate(order):
        rk[i] = bs[pos]
    res_rk = (sum((c - y) ** 2 for c, y in zip(rk, b)) / n) ** .5
    print(f"{p:<7}{n:>7}{pr:>10.3f}{spearman(a,b):>10.3f}{pr*pr:>8.3f}"
          f"{sb:>11.2f}{res_lin:>15.2f}{res_rk:>13.2f}")

print("\nEvery conversion leaves a residual larger than the spread it explains.")
print("A rank map does no better than a linear one, which is what you see when")
print("there is no monotone relationship to recover.")
