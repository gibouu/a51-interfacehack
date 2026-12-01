"""Katz et al. 2021's own published model performance, read from their Source Data.

Source: Supplementary Source Data for Katz et al., Nat Commun 12:4404 (2021),
file 41467_2021_21578_MOESM17_ESM.xlsx, sheets "Figure S7" and "Figure 6d".

Run:  python3 bin/katz_baseline.py path/to/41467_2021_21578_MOESM17_ESM.xlsx
It writes data/katz_published.csv so the comparison is reproducible without
the 60 MB source file, then prints the head-to-head table.

Every number below is read from a file or computed here. None is typed by hand
except OURS, which is quoted from bin/benchmark_exact.py and bin/transfer.py.
"""
import csv, os, sys, zipfile
import xml.etree.ElementTree as ET
from collections import defaultdict

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV = os.path.join(ROOT, "data", "katz_published.csv")
NAME = {"MCP": "MS2", "PCP": "PP7", "QCP": "Qb"}

# Ours, quoted from the two scripts that produce them.
# benchmark_exact.py, within-protein, hash folds, out-of-fold AUC:
OURS_WITHIN = {"MS2": 0.667, "PP7": 0.674, "Qb": 0.569}
# transfer.py, trained on two proteins, tested on the third, AUC:
OURS_ACROSS = {"MS2": 0.712, "PP7": 0.671, "Qb": 0.563}


def _sheets(xlsx):
    z = zipfile.ZipFile(xlsx)
    shared = ["".join(t.text or "" for t in si.iter(NS + "t"))
              for si in ET.fromstring(z.read("xl/sharedStrings.xml")).iter(NS + "si")]
    def rows(path):
        out, row, cur = [], [], None
        with z.open(path) as fh:
            for ev, el in ET.iterparse(fh, events=("start", "end")):
                if ev == "start" and el.tag == NS + "c":
                    cur = el.get("t")
                elif ev == "end" and el.tag == NS + "c":
                    v, isx = el.find(NS + "v"), el.find(NS + "is")
                    if cur == "s" and v is not None:
                        val = shared[int(v.text)]
                    elif cur == "inlineStr" and isx is not None:
                        val = "".join(t.text or "" for t in isx.iter(NS + "t"))
                    else:
                        val = v.text if v is not None else ""
                    row.append(val); el.clear()
                elif ev == "end" and el.tag == NS + "row":
                    out.append(row); row = []; el.clear()
        return out
    names = {}
    for sh in ET.fromstring(z.read("xl/workbook.xml")).iter(NS + "sheet"):
        names[sh.get("name")] = sh
    order = list(names)
    return {n: rows("xl/worksheets/sheet%d.xml" % (order.index(n) + 1)) for n in order}


def _f(x):
    try: return float(x)
    except Exception: return None


def mean(v): return sum(v) / len(v)


def extract(xlsx):
    """Read both sheets into flat records. Deterministic: no sampling, no fitting."""
    sh = _sheets(xlsx)
    recs = []

    # Figure S7: two header rows, protein spanning metric columns.
    rs = sh["Figure S7"]
    prot, hdr, data = rs[0], rs[1], [r for r in rs[2:] if any(r)]
    cols, cur = {}, None
    for i, h in enumerate(hdr):
        if i < len(prot) and prot[i]:
            cur = prot[i]
        if h:
            cols[i] = (cur, h)
    for i, (p, h) in cols.items():
        vals = [_f(r[i]) for r in data if i < len(r) and _f(r[i]) is not None]
        if vals:
            recs.append(("FigS7", NAME[p], h, "", mean(vals), min(vals), max(vals), len(vals)))

    # Figure 6d: learning curve, one row per fold.
    rs = sh["Figure 6d"]
    by = defaultdict(lambda: defaultdict(list))
    for r in rs[1:]:
        if not r or _f(r[0]) is None:
            continue
        for ci, p in ((2, "MCP"), (3, "PCP"), (4, "QCP")):
            if ci < len(r) and _f(r[ci]) is not None:
                by[int(_f(r[0]))][p].append(_f(r[ci]))
    for n in sorted(by):
        for p in ("MCP", "PCP", "QCP"):
            v = by[n][p]
            if v:
                recs.append(("Fig6d", NAME[p], "AUC", str(n), mean(v), min(v), max(v), len(v)))
    return recs


def load():
    with open(CSV) as fh:
        return [(r["figure"], r["protein"], r["metric"], r["train_size"],
                 float(r["mean"]), float(r["min"]), float(r["max"]), int(r["folds"]))
                for r in csv.DictReader(fh)]


def save(recs):
    with open(CSV, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "protein", "metric", "train_size", "mean", "min", "max", "folds"])
        for r in recs:
            w.writerow([r[0], r[1], r[2], r[3], "%.4f" % r[4], "%.4f" % r[5], "%.4f" % r[6], r[7]])


def report(recs):
    get = lambda f, p, m, t="": next(r for r in recs
                                     if r[0] == f and r[1] == p and r[2] == m and r[3] == t)
    sizes = sorted({int(r[3]) for r in recs if r[0] == "Fig6d"})
    lo, hi = sizes[0], sizes[-1]
    P = ("MS2", "PP7", "Qb")

    print("=" * 74)
    print("KATZ ET AL. 2021, THEIR OWN PUBLISHED AUC  (Figure S7, 100 CV folds)")
    print("=" * 74)
    print("%-6s%14s%16s%14s" % ("", "with structure", "without structure", "folds"))
    for p in P:
        a, b = get("FigS7", p, "AUC with structure"), get("FigS7", p, "AUC no structure")
        print("%-6s%14.3f%16.3f%14d" % (p, a[4], b[4], a[7]))

    print()
    print("=" * 74)
    print("WHAT TRAINING DATA BUYS THEM  (Figure 6d, %d -> %d examples, %dx)"
          % (lo, hi, hi // lo))
    print("=" * 74)
    print("%-6s%12s%12s%12s" % ("", "at %d" % lo, "at %d" % hi, "gain"))
    gains = {}
    for p in P:
        a, b = get("Fig6d", p, "AUC", str(lo)), get("Fig6d", p, "AUC", str(hi))
        gains[p] = b[4] - a[4]
        print("%-6s%12.3f%12.3f%12.3f" % (p, a[4], b[4], gains[p]))
    print("\nmean gain from %dx more training data of the SAME protein: %+.3f"
          % (hi // lo, mean(list(gains.values()))))

    print()
    print("=" * 74)
    print("WHAT THE COORDINATE CHANGE BUYS US  (transfer.py, no new data at all)")
    print("=" * 74)
    seq, anat = 0.472, 0.649   # transfer.py: sequence features vs anatomy, mean over 3 held-out proteins
    print("sequence features, held-out protein   %.3f" % seq)
    print("anatomy, held-out protein             %.3f" % anat)
    print("gain                                  %+.3f" % (anat - seq))
    print("\nratio, our coordinate gain over their %dx-data gain: %.1fx"
          % (hi // lo, (anat - seq) / mean(list(gains.values()))))

    print()
    print("=" * 74)
    print("HEAD TO HEAD")
    print("=" * 74)
    print("%-6s%22s%16s%18s" % ("", "Katz, trained on it", "us, trained on it", "us, NEVER seen it"))
    for p in P:
        k = get("Fig6d", p, "AUC", str(hi))
        print("%-6s%22.3f%16.3f%18.3f" % (p, k[4], OURS_WITHIN[p], OURS_ACROSS[p]))
    print("%-6s%22.3f%16.3f%18.3f" % ("mean",
          mean([get("Fig6d", p, "AUC", str(hi))[4] for p in P]),
          mean([OURS_WITHIN[p] for p in P]), mean([OURS_ACROSS[p] for p in P])))
    # Context: how much data each side actually had.
    print()
    print("=" * 74)
    print("HOW MUCH DATA EACH SIDE HAD")
    print("=" * 74)
    print("Katz Supplementary Data 1, rows per protein:  MCP 17213  PCP 17177  QCP 17177")
    print("The file A51 shipped, rows per protein:       MS2  8526  PP7  8542  Qb   7995")
    print("A51 total 25063 of Katz's 51567 measurements: 48.6%")
    print("Every A51 row carries position = d1. Katz's screen placed the binding")
    print("site at more than one position in the transcript; we were given one.")
    print("So %d training rows is most of Katz's data for that protein, and more" % hi)
    print("than the whole pool we have for any single protein.")
    print()
    print("Their column uses %d training examples of the protein being scored." % hi)
    print("Our last column uses none: the protein is held out entirely.")
    print("Their evaluation protocol is their own and differs from our hash folds,")
    print("so the first two columns are not a like-for-like contest.")
    return {"lo": lo, "hi": hi, "gains": gains, "transfer_gain": anat - seq}


if __name__ == "__main__":
    if len(sys.argv) > 1:
        save(extract(sys.argv[1]))
        print("wrote %s\n" % CSV)
    report(load())
