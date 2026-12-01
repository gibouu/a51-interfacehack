"""Audit of the A51 interactions table. Counts only -- no claim is taken on trust.

Re-derives every headline number A51 state in their README and problem statement,
then measures the split-class composition the brief predicts. Stdlib only.

Usage: python3 -I a51-dataset-audit.py /path/to/interactions.csv
"""
import csv, random, sys
from collections import Counter, defaultdict

PATH = sys.argv[1] if len(sys.argv) > 1 else "interactions.csv"
BINDER = 3.5

rows = []
with open(PATH, encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        r["rscore"] = float(r["rscore"])
        r["mfe"] = float(r["mfe"])
        r["site_length"] = int(r["site_length"])
        rows.append(r)

def rank(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    rk = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = (i + j) / 2 + 1
        for k in range(i, j + 1):
            rk[order[k]] = avg
        i = j + 1
    return rk

def pearson(a, b):
    n = len(a)
    ma, mb = sum(a) / n, sum(b) / n
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    da = sum((x - ma) ** 2 for x in a) ** 0.5
    db = sum((y - mb) ** 2 for y in b) ** 0.5
    return num / (da * db) if da and db else float("nan")

def spearman(a, b):
    return pearson(rank(a), rank(b))

def median(xs):
    s = sorted(xs); n = len(s)
    return s[n // 2] if n % 2 else (s[n // 2 - 1] + s[n // 2]) / 2

print("=" * 72)
print("1. SHAPE  (A51 say: 25,063 pairs / 9,850 RNA / 3 proteins / 6,003 crossed)")
print("=" * 72)
apt_ids = {r["aptamer_id"] for r in rows}
seqs = {r["aptamer_rna"] for r in rows}
rbps = Counter(r["rbp"] for r in rows)
print(f"rows                 {len(rows)}")
print(f"distinct aptamer_id  {len(apt_ids)}")
print(f"distinct aptamer_rna {len(seqs)}")
print(f"distinct variant_id  {len({r['variant_id'] for r in rows})}")
print(f"proteins             {dict(rbps)}")

by_apt = defaultdict(set)
for r in rows:
    by_apt[r["aptamer_id"]].add(r["rbp"])
crossed = sum(1 for v in by_apt.values() if len(v) == 3)
print(f"sites vs all 3       {crossed}")
deg_apt = Counter(r["aptamer_id"] for r in rows)
print(f"mean rows/aptamer    {len(rows)/len(apt_ids):.3f}   median {median(list(deg_apt.values()))}")
print(f"mean rows/protein    {len(rows)/len(rbps):.1f}")
shared = sum(1 for r in rows if sum(1 for q in rows if False) == 0)  # placeholder
seq_deg = Counter(r["aptamer_rna"] for r in rows)
share = sum(1 for r in rows if seq_deg[r["aptamer_rna"]] > 1)
print(f"rows sharing their RNA site with another row: {100*share/len(rows):.1f}%  (A51 say 97%)")

print()
print("=" * 72)
print("2. THE LABEL  (A51 say: -249.02..42.74, median -0.86; 987/683/1404 binders)")
print("=" * 72)
sc = [r["rscore"] for r in rows]
print(f"rscore min {min(sc):.2f}  max {max(sc):.2f}  median {median(sc):.4f}")
for p in ("PP7", "MS2", "Qb"):
    b = sum(1 for r in rows if r["rbp"] == p and r["rscore"] > BINDER)
    print(f"  {p:<4} binders (rscore > {BINDER})  {b}")
neg = sum(1 for r in rows if r["rscore"] < -20)
print(f"rows below -20 (long left tail): {neg}  ({100*neg/len(rows):.2f}%)")

print()
print("=" * 72)
print("3. NOISE FLOOR  (A51 say: 55 groups, rho=0.757 clipped / 0.636 raw, 20% flip)")
print("=" * 72)
groups = defaultdict(list)
for r in rows:
    if r["replicate_group"]:
        groups[r["replicate_group"]].append(r)
print(f"replicate groups {len(groups)}, rows {sum(len(v) for v in groups.values())}")
a, b, sds, flips, npair = [], [], [], 0, 0
for g in groups.values():
    v = [x["rscore"] for x in g]
    m = sum(v) / len(v)
    sds.append((sum((x - m) ** 2 for x in v) / (len(v) - 1)) ** 0.5 if len(v) > 1 else 0.0)
    for i in range(len(g)):
        for j in range(i + 1, len(g)):
            a.append(v[i]); b.append(v[j]); npair += 1
            if (v[i] > BINDER) != (v[j] > BINDER):
                flips += 1
clip = lambda xs: [max(-20.0, min(50.0, x)) for x in xs]
rho_raw = spearman(a, b)
rho_clip = spearman(clip(a), clip(b))
print(f"within-pair Spearman  raw {rho_raw:.3f}   clipped[-20,50] {rho_clip:.3f}")
print(f"attenuation ceiling sqrt(rho_clip) = {rho_clip**0.5:.3f}   (Katz et al. reached ~0.5)")
print(f"within-group sd  median {median(sds):.2f}  max {max(sds):.2f}")
print(f"binder-call disagreements {flips}/{npair} pairs = {100*flips/npair:.0f}%")

print()
print("=" * 72)
print("4. SPLIT CLASSES -- what each split can actually reach")
print("=" * 72)
def classify(test, train):
    A = {r["aptamer_id"] for r in train}; P = {r["rbp"] for r in train}
    c = Counter()
    for r in test:
        ai, pi = r["aptamer_id"] in A, r["rbp"] in P
        c["C1" if (ai and pi) else "C2a" if ai else "C2b" if pi else "C3"] += 1
    return c

def show(name, test, train):
    c = classify(test, train); t = sum(c.values())
    if not t or not train:
        print(f"{name:<34} EMPTY SPLIT"); return
    print(f"{name:<34} test {t:>6}  train {len(train):>6}  "
          + "  ".join(f"{k} {100*c[k]/t:5.1f}%" for k in ("C1", "C2a", "C2b", "C3")))

rng = random.Random(0)
sh = rows[:]; rng.shuffle(sh); cut = len(sh) // 5
show("random 80/20 over rows", sh[:cut], sh[cut:])

ids = sorted(apt_ids); rng.shuffle(ids)
hold = set(ids[: len(ids) // 5])
show("group split by aptamer_id", [r for r in rows if r["aptamer_id"] in hold],
     [r for r in rows if r["aptamer_id"] not in hold])

for p in ("Qb", "MS2", "PP7"):
    show(f"hold out protein {p}", [r for r in rows if r["rbp"] == p],
         [r for r in rows if r["rbp"] != p])

show("hold out Qb AND 20% of aptamers",
     [r for r in rows if r["rbp"] == "Qb" and r["aptamer_id"] in hold],
     [r for r in rows if r["rbp"] != "Qb" and r["aptamer_id"] not in hold])

print()
print("=" * 72)
print("5. design_class -- A51 call it 'a strong feature and a strong leak'")
print("=" * 72)
dc = defaultdict(list)
for r in rows:
    dc[r["design_class"]].append(r["rscore"])
print(f"{len(dc)} classes; largest: "
      + ", ".join(f"{k} ({len(v)})" for k, v in sorted(dc.items(), key=lambda kv: -len(kv[1]))[:4]))
gm = sum(sc) / len(sc)
ssb = sum(len(v) * (sum(v)/len(v) - gm) ** 2 for v in dc.values())
sst = sum((x - gm) ** 2 for x in sc)
print(f"variance in rscore explained by design_class ALONE: {100*ssb/sst:.1f}%")
spl = defaultdict(list)
for r in rows:
    spl[(r["design_class"], r["rbp"])].append(r["rscore"])
ssb2 = sum(len(v) * (sum(v)/len(v) - gm) ** 2 for v in spl.values())
print(f"              by design_class x protein:           {100*ssb2/sst:.1f}%")

print()
print("=" * 72)
print("6. WILD-TYPE DISTANCE -- A51 say median 7, 18% within 4 mutations")
print("=" * 72)
dmin = [min(int(r["edit_dist_pp7"]), int(r["edit_dist_ms2"]), int(r["edit_dist_qb"])) for r in rows]
print(f"distance to NEAREST wild type: median {median(dmin)}  mean {sum(dmin)/len(dmin):.2f}  max {max(dmin)}")
print(f"rows within 4 of any wild type: {100*sum(1 for d in dmin if d <= 4)/len(rows):.1f}%")
own = {"PP7": "edit_dist_pp7", "MS2": "edit_dist_ms2", "Qb": "edit_dist_qb"}
d_own = [int(r[own[r["rbp"]]]) for r in rows]
print(f"distance to its OWN protein's wild type: median {median(d_own)}  mean {sum(d_own)/len(d_own):.2f}")
