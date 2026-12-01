#!/usr/bin/env python3
"""Can the grip table predict what a protein needs, from its structure alone?

THE TEST. bin/grip_extract.py builds, from other proteins' crystal structures,
which amino acids contact which part of an RNA fold. bin/data gives us, from
the A51 measurements, which part of the fold each coat protein actually needs
intact. Those two are completely independent: one is 3D geometry from the PDB,
the other is binding assays in living cells.

So: take MS2, PP7 and Qbeta's own structures, read off the amino-acid
composition of their RNA-binding surfaces, score that composition against the
grip table built WITHOUT them, and ask whether it predicts the measured
preference.

If it does, we have a route to any protein with a structure -- which is the
protein-side information our model has never had.

The three structures are EXCLUDED from the table they are scored against.
"""
import json, os, sys
from collections import defaultdict

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import importlib.util as iu
sp = iu.spec_from_file_location("ge", os.path.join(ROOT, "bin", "grip_extract.py"))
GE = iu.module_from_spec(sp); sp.loader.exec_module(GE)

OURS = {"MS2": "1ZDI", "PP7": "2QUX", "Qb": "4L8H"}
ROLES = ("loop", "stem", "flank")


def table(cache, ids, exclude, limit):
    tab = defaultdict(int)
    used = 0
    for pid in ids:
        if pid.upper() in exclude or used >= limit:
            continue
        try:
            g = GE.grip(GE.fetch(pid, cache))
        except Exception:
            continue
        if not g or not g[0]:
            continue
        used += 1
        for aa, _b, role in g[0]:
            tab[(aa, role if role in ROLES else "flank")] += 1
            tab[(aa, "ANY")] += 1
            tab[("ANY", role if role in ROLES else "flank")] += 1
    tot = sum(tab[("ANY", r)] for r in ROLES)
    base = {r: tab[("ANY", r)] / tot for r in ROLES}
    enr = {}
    for aa in GE.AA:
        n = tab[(aa, "ANY")]
        if n >= 25:
            enr[aa] = {r: (tab[(aa, r)] / n) / base[r] for r in ROLES}
    return enr, base, used


def surface(cache, pdb_id):
    """The amino-acid composition of this protein's RNA-contacting surface."""
    g = GE.grip(GE.fetch(pdb_id, cache))
    if not g or not g[0]:
        return None
    c = defaultdict(int)
    for aa, _b, _r in g[0]:
        c[aa] += 1
    n = sum(c.values())
    return {a: v / n for a, v in c.items()}, n


def main():
    cache = sys.argv[1]
    ids = [l.strip() for l in open(sys.argv[2]) if l.strip()]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 120
    enr, base, used = table(cache, ids, set(OURS.values()), limit)
    print("grip table from %d structures, %d amino acids with enough contacts" % (used, len(enr)))
    print("baseline role share: " + "  ".join("%s %.1f%%" % (r, 100*base[r]) for r in ROLES))
    print("(the three coat protein structures are excluded from this table)\n")

    need = json.load(open(os.path.join(os.path.dirname(sys.argv[2]), "need.json")))

    print("%-6s %9s %10s %12s %12s" % ("", "surface", "predicted", "measured", ""))
    print("%-6s %9s %10s %12s %12s" % ("", "contacts", "loop pref", "loop need", "agree?"))
    print("-" * 56)
    pred, meas = [], []
    for name, pdb in OURS.items():
        s = surface(cache, pdb)
        if not s:
            print("%-6s  (structure unavailable)" % name); continue
        comp, n = s
        # predicted loop preference: composition-weighted loop enrichment
        num = sum(f * enr[a]["loop"] for a, f in comp.items() if a in enr)
        den = sum(f for a in comp for f in [comp[a]] if a in enr)
        p = num / den if den else float("nan")
        m = need[name]["loop"]
        pred.append(p); meas.append(m)
        print("%-6s %9d %10.3f %12.2f" % (name, n, p, m))
    print("-" * 56)

    if len(pred) == 3:
        # rank agreement: does a more loop-preferring surface mean a stronger
        # measured need for the loop (more negative)?
        rp = sorted(range(3), key=lambda i: -pred[i])
        rm = sorted(range(3), key=lambda i: meas[i])
        names = list(OURS)
        print("\npredicted most loop-gripping first : %s" % " > ".join(names[i] for i in rp))
        print("measured  most loop-needing first  : %s" % " > ".join(names[i] for i in rm))
        n = 3
        mp, mm = sum(pred)/n, sum(meas)/n
        num = sum((pred[i]-mp)*(meas[i]-mm) for i in range(n))
        den = (sum((pred[i]-mp)**2 for i in range(n)) * sum((meas[i]-mm)**2 for i in range(n))) ** .5
        r = num/den if den else float("nan")
        print("\ncorrelation between predicted grip and measured need: r = %+.3f" % r)
        print("(negative is the hit: more loop-gripping surface -> more negative loop need)")
        print("\nThree points. This is a direction check, not a result. It says whether")
        print("the route is worth building out, nothing more.")


if __name__ == "__main__":
    main()
