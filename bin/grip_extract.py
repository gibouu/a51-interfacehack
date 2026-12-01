#!/usr/bin/env python3
"""Build a GRIP TABLE from real protein-RNA structures.

THE GAP THIS FILLS. Our model has no representation of the protein at all. It
is one pooled model over RNA features, so it can only learn "what RNA looks
bindable in general" and cannot tell one protein's preferences from another's.
That is why it wins on three coat proteins and loses across 379.

THE IDEA, which is the robotics framing made quantitative. A grasp is contact
geometry: which part of the gripper touches which part of the object. So read
that off real structures. For every protein-RNA complex in the PDB with a
hairpin-sized RNA, record every contact as

    (amino acid type, RNA base, STRUCTURAL ROLE of that base)

where the role -- loop, stem, bulge -- is derived from the base pairing in the
3D coordinates, not from a prediction. That yields two things we do not have:

  a PROTEIN DESCRIPTOR: the amino-acid composition of its RNA-binding surface
  an INTERACTION PRIOR: which residue types prefer which structural roles

Both are protein-side information, which is precisely what is missing.

Downloads mmCIF from RCSB (open, no credentials). Parses with stdlib only.
"""
import gzip, math, os, sys, urllib.request
from collections import defaultdict

AA = {"ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE","LEU","LYS",
      "MET","PHE","PRO","SER","THR","TRP","TYR","VAL"}
RNA = {"A","U","G","C"}
CONTACT_A = 4.0          # heavy-atom distance that counts as a contact
WC_N = 3.5               # N-N distance that counts as a base pair


def fetch(pdb_id, cache):
    p = os.path.join(cache, pdb_id + ".cif.gz")
    if not os.path.exists(p):
        url = "https://files.rcsb.org/download/%s.cif.gz" % pdb_id
        req = urllib.request.Request(url, headers={"User-Agent": "research-client/1.0"})
        with urllib.request.urlopen(req, timeout=60) as r, open(p, "wb") as fh:
            fh.write(r.read())
    return p


def atoms(path):
    """Yield (chain, resname, resseq, atomname, x, y, z) from an mmCIF."""
    op = gzip.open if path.endswith(".gz") else open
    cols, inloop = None, False
    with op(path, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("_atom_site."):
                if cols is None:
                    cols, inloop = [], True
                cols.append(line.strip().split(".")[1])
                continue
            if inloop and cols and (line.startswith("ATOM") or line.startswith("HETATM")):
                f = line.split()
                if len(f) < len(cols):
                    continue
                g = dict(zip(cols, f))
                try:
                    yield (g.get("auth_asym_id") or g.get("label_asym_id"),
                           g.get("auth_comp_id") or g.get("label_comp_id"),
                           g.get("auth_seq_id") or g.get("label_seq_id"),
                           g.get("auth_atom_id") or g.get("label_atom_id"),
                           float(g["Cartn_x"]), float(g["Cartn_y"]), float(g["Cartn_z"]))
                except (KeyError, ValueError):
                    continue
            elif inloop and cols and line.startswith("#"):
                if any(True for _ in ()):
                    pass


def residues(path):
    prot, rna = defaultdict(list), defaultdict(list)
    for ch, comp, seq, at, x, y, z in atoms(path):
        if at.startswith("H"):
            continue
        key = (ch, seq)
        if comp in AA:
            prot[key].append((comp, at, x, y, z))
        elif comp in RNA:
            rna[key].append((comp, at, x, y, z))
    return prot, rna


def dist(a, b):
    return math.sqrt((a[2]-b[2])**2 + (a[3]-b[3])**2 + (a[4]-b[4])**2)


def pairs_from_geometry(rna):
    """Base pairs from N1/N3 proximity: the Watson-Crick hydrogen-bond donor
    and acceptor nitrogens. Derived from coordinates, not predicted."""
    n = {}
    for key, ats in rna.items():
        comp = ats[0][0]
        want = "N1" if comp in ("A", "G") else "N3"
        for c, at, x, y, z in ats:
            if at == want:
                n[key] = (c, at, x, y, z)
                break
    ks = sorted(n)
    pair = {}
    for i, a in enumerate(ks):
        for b in ks[i+1:]:
            if dist(n[a], n[b]) <= WC_N:
                if a not in pair and b not in pair:
                    pair[a] = b; pair[b] = a
    return pair


def roles(rna, pair):
    """loop / stem / bulge from the pairing pattern along each chain."""
    out = {}
    bych = defaultdict(list)
    for ch, seq in rna:
        try:
            bych[ch].append((int(seq), (ch, seq)))
        except ValueError:
            pass
    for ch, lst in bych.items():
        lst.sort()
        for idx, (num, key) in enumerate(lst):
            if key in pair:
                out[key] = "stem"
            else:
                left = any(lst[j][1] in pair for j in range(idx))
                right = any(lst[j][1] in pair for j in range(idx+1, len(lst)))
                out[key] = "loop" if (left and right) else "flank"
    return out


def grip(path):
    prot, rna = residues(path)
    if not prot or len(rna) < 8:
        return None
    pair = pairs_from_geometry(rna)
    rl = roles(rna, pair)
    seen = set()
    out = []
    for pk, pats in prot.items():
        for rk, rats in rna.items():
            if (pk, rk) in seen:
                continue
            hit = False
            for pa in pats:
                for ra in rats:
                    if dist(pa, ra) <= CONTACT_A:
                        hit = True; break
                if hit: break
            if hit:
                seen.add((pk, rk))
                out.append((pats[0][0], rats[0][0], rl.get(rk, "flank")))
    return out, len(pair) // 2, len(rna)


def main():
    cache = sys.argv[1]
    ids = [l.strip() for l in open(sys.argv[2]) if l.strip()]
    limit = int(sys.argv[3]) if len(sys.argv) > 3 else 60
    os.makedirs(cache, exist_ok=True)
    tab = defaultdict(int)
    per_entry = {}
    done = fail = 0
    for pid in ids[:limit]:
        try:
            g = grip(fetch(pid, cache))
        except Exception:
            fail += 1; continue
        if not g or not g[0]:
            fail += 1; continue
        contacts, npair, nres = g
        done += 1
        per_entry[pid] = (len(contacts), npair, nres)
        for aa, base, role in contacts:
            tab[(aa, role)] += 1
            tab[(aa, "ANY")] += 1
            tab[("ANY", role)] += 1
        if done % 10 == 0:
            print("  %d parsed, %d skipped" % (done, fail), flush=True)
    print("\nstructures used: %d   skipped: %d" % (done, fail))
    tot = tab[("ANY", "ANY")] = sum(v for (a, r), v in tab.items() if a != "ANY" and r != "ANY")
    print("protein-RNA residue contacts: %d\n" % tot)

    print("WHICH AMINO ACIDS GRIP WHICH PART OF THE FOLD")
    print("%-6s %8s %8s %8s %9s" % ("", "loop", "stem", "flank", "total"))
    print("-" * 44)
    rows = sorted(AA, key=lambda a: -tab[(a, "ANY")])
    for a in rows[:14]:
        t = tab[(a, "ANY")]
        if not t:
            continue
        print("%-6s %7.1f%% %7.1f%% %7.1f%% %9d"
              % (a, 100*tab[(a,"loop")]/t, 100*tab[(a,"stem")]/t, 100*tab[(a,"flank")]/t, t))
    print("-" * 44)
    base = {r: tab[("ANY", r)] / tot for r in ("loop", "stem", "flank")}
    print("%-6s %7.1f%% %7.1f%% %7.1f%% %9d"
          % ("all", 100*base["loop"], 100*base["stem"], 100*base["flank"], tot))
    print("\nEnrichment over that baseline, loop-preferring first:")
    enr = []
    for a in AA:
        t = tab[(a, "ANY")]
        if t >= 40:
            enr.append((tab[(a, "loop")] / t / max(base["loop"], 1e-9), a, t))
    enr.sort(reverse=True)
    for e, a, t in enr[:6]:
        print("   %-5s loop x%.2f   (n=%d)" % (a, e, t))
    print("   ...")
    for e, a, t in enr[-4:]:
        print("   %-5s loop x%.2f   (n=%d)" % (a, e, t))


if __name__ == "__main__":
    main()
