"""Loading and featurisation. One contract, enforced for every method.

INPUT   one row of interactions.csv: aptamer_id, rbp, aptamer_rna, structure
        (dot-bracket), site_length, mfe, edit distances, design_class, rscore.
        Nothing else. No method sees anything another does not.
OUTPUT  every model emits one real number per row, higher = more binding.
        All four tasks consume that same column.
"""
import csv
import os
from collections import Counter

from .anatomy import parse, REGIONS

BINDER = 3.5

WT = {"MS2": "ACAUGAGGAUCACCCAUGU",
      "Qb":  "AUGCAUGUCUAAGACAGCAU",
      "PP7": "UAAGGAGUUUAUAUGGAAACCCUUA"}

# RNA positions within 4.0 A of protein, recomputed from the deposited
# structures. MS2 uses the BIOLOGICAL ASSEMBLY: the asymmetric unit alone
# spans symmetry mates and loses half the interface.
CONTACT = {"MS2": {1, 3, 4, 6, 7, 8, 9, 10},                  # 1ZDI-assembly1
           "Qb":  {1, 2, 3, 4, 6, 7, 8, 9, 10, 11, 12, 13},   # 4L8H
           "PP7": {1, 2, 3, 4, 5, 6, 7, 9, 10, 11, 12, 13,
                   14, 15, 19, 20, 21, 22}}                   # 2QUX

FEATURE_SETS = {
    "mutation count":   ["nmut"],
    "design_class":     ["dc"],
    "fold geometry":    ["loop", "up", "bulge", "low", "mfe"],
    "sequence":         ["close", "loopseq", "loop1", "loopN", "lenbin"],
    "grammar":          ["loop", "up", "bulge", "low", "mfe",
                         "close", "loopseq", "loop1", "loopN", "lenbin"],
    "grammar+contacts": ["loop", "up", "bulge", "low", "mfe",
                         "close", "loopseq", "loop1", "loopN", "lenbin", "nc"],
    "grammar+anatomy":  ["loop", "up", "bulge", "low", "mfe",
                         "close", "loopseq", "loop1", "loopN", "lenbin"]
                        + ["m_" + r for r in REGIONS] + ["loop_at"],
    "anatomy only":     ["m_" + r for r in REGIONS] + ["loop_at", "nmut"],
}


def default_path():
    return os.environ.get("A51_DATA", os.path.expanduser(
        "~/Downloads/data_set/interactions.csv"))


def load(path=None):
    path = path or default_path()
    rows = []
    with open(path, encoding="utf-8") as fh:
        for r in csv.DictReader(fh):
            r["rscore"] = float(r["rscore"])
            r["mfe"] = float(r["mfe"])
            rows.append(r)
    cache = {k: parse(k) for k in {r["structure"] for r in rows}}
    for r in rows:
        r["f"] = featurise(r, cache)
    return rows


def featurise(r, cache):
    roles, g = cache[r["structure"]]
    if roles is None:
        return None
    p, seq = r["rbp"], r["aptamer_rna"]
    wt = WT[p]
    loop = seq[g["li"] + 1:g["lj"]]
    f = {
        "loop": min(g["loop"], 9), "up": min(g["up"], 7),
        "bulge": min(g["bulge"], 4), "low": min(g["low"], 7),
        "mfe": min(int(-r["mfe"]) // 2, 8),
        "close": seq[g["li"]] + seq[g["lj"]] if g["lj"] < len(seq) else "??",
        "loopseq": loop if len(loop) <= 4 else loop[:4],
        "loop1": loop[0] if loop else "-",
        "loopN": loop[-1] if loop else "-",
        "lenbin": min(int(r["site_length"]) // 4, 6),
        "dc": r["design_class"],
    }
    same = len(seq) == len(wt)
    mut = [i for i in range(len(wt)) if seq[i] != wt[i]] if same else []
    f["nmut"] = min(len(mut), 9) if same else min(abs(len(seq) - len(wt)) + 9, 9)
    counts = Counter(roles[i][0] for i in mut) if same else {}
    for rg in REGIONS:
        f["m_" + rg] = min(counts.get(rg, 0), 4) if same else "na"
    hits = [roles[i][1] for i in mut if roles[i][0] == "loop"]
    f["loop_at"] = (min(hits) if hits else "none") if same else "na"
    f["nc"] = min(sum(1 for i in mut if (i + 1) in CONTACT[p]), 5) if same else "na"
    return f


def usable(rows):
    return [r for r in rows if r["f"]]


def wt_length_only(rows):
    """Variants matching their own protein's wild-type length. A side effect
    worth knowing: this makes the three protein sets disjoint by site, because
    the wild types are 19, 20 and 25 nt. The transfer test has zero overlap."""
    return [r for r in rows if len(r["aptamer_rna"]) == len(WT[r["rbp"]])]
