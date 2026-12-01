#!/usr/bin/env python3
"""Write the three NPBIP input files from interactions.csv.

Separated out so the same inputs can be regenerated on any machine, including
the GPU box, without copying intermediate files around.

Writes, into the directory given as the first argument:
  RBPs.fasta   three coat proteins, UniProt P03612 (MS2), P03615 (Qb),
               P03630 (PP7), fetched once and cached beside this script
  RNA.fasta    every distinct variant at its own protein's wild-type length
  truth.csv    the binder call for each, to score predictions against
"""
import csv, os, sys, urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from src.data import load, usable, wt_length_only, BINDER

ACC = {"P03612": "MS2", "P03615": "Qb", "P03630": "PP7"}
CACHE = os.path.join(ROOT, "results", "coat_proteins.fasta")


def proteins():
    if os.path.exists(CACHE):
        return open(CACHE).read()
    out = []
    for acc, name in ACC.items():
        url = "https://rest.uniprot.org/uniprotkb/%s.fasta" % acc
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        body = urllib.request.urlopen(req, timeout=60).read().decode()
        seq = "".join(l.strip() for l in body.splitlines()[1:])
        out.append(">%s\n%s\n" % (name, seq))
    txt = "".join(out)
    os.makedirs(os.path.dirname(CACHE), exist_ok=True)
    open(CACHE, "w").write(txt)
    return txt


def main():
    d = sys.argv[1] if len(sys.argv) > 1 else "."
    os.makedirs(d, exist_ok=True)
    open(os.path.join(d, "RBPs.fasta"), "w").write(proteins())

    rows = wt_length_only(usable(load()))
    seen = {}
    for r in rows:
        seen.setdefault(r["aptamer_rna"], r)
    items = sorted(seen.items())
    with open(os.path.join(d, "RNA.fasta"), "w") as fh:
        for i, (seq, r) in enumerate(items):
            fh.write(">%s_%d\n%s\n" % (r["rbp"], i, seq))
    with open(os.path.join(d, "truth.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["id", "protein", "seq", "rscore", "binder"])
        for i, (seq, r) in enumerate(items):
            w.writerow(["%s_%d" % (r["rbp"], i), r["rbp"], seq,
                        r["rscore"], int(r["rscore"] > BINDER)])
    print("wrote %d proteins and %d variants to %s" % (len(ACC), len(items), d))


if __name__ == "__main__":
    main()
