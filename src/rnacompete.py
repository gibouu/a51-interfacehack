"""RNAcompete loader and the role-indexed vs position-indexed contrast.

The A51 experiment described a variant by how it DIFFERS from its protein's
wild type ("two mutations in the loop"). RNAcompete has no wild type: every
probe is an independent designed sequence. So the idea has to be expressed in
its purer form, which is also the sharper test of it:

  POSITIONAL  the base at absolute position i.   "position 7 is a G"
  ANATOMICAL  the base at role+offset.           "the 2nd loop base is a G"

Same sequences, same model, same splits. The only difference is what a
feature is anchored to. If the thesis is right, the anatomical description
survives being carried to a protein the model has never seen and the
positional one does not.

Probes are 30-41 nt, so absolute position runs 0..40 and is mostly shared
across probes -- this is a FAIRER test than the A51 one, where the three
proteins' sites had different lengths and absolute position was partly a
protein label. Here length varies within every protein, so position cannot
encode protein identity.

Input files (not committed, see bin/fetch_rnacompete.sh):
  RBD_v3_design_unified.txt   probe id, set, RNA, dot-bracket, MFE
  norm_data.txt.gz            Probe_Set, RNA_Seq, Probe_ID + 244 experiments
  norm_probe_scores.txt.gz    same shape + 176 experiments
"""
import gzip
import os
from collections import Counter

from .anatomy import parse, REGIONS


class Sparse(dict):
    """A feature dict where a missing key is an explicit 'absent' category.

    Probes are 30-41 nt, so a short probe has no position 38; a probe with no
    bulge has no bulge base. Absence is informative -- it says something true
    about the shape -- so it is a value, not an error. Both descriptions get
    the same treatment, which keeps the comparison fair.
    """
    def __missing__(self, key):
        return "-"

# Probes scoring in the top TOP_FRAC of an experiment count as bound. The
# matrices are already centered and variance-normalised per experiment, so one
# fraction is meaningful across all of them.
TOP_FRAC = 0.05
MAX_OFFSET = 12         # offsets beyond this are pooled, keeping the vocab small
MIN_PROBES = 5000       # an experiment needs this many scored probes to be used


def load_design(path):
    """probe_id -> (rna, dot_bracket, mfe, set_name). Structure ships with it."""
    out = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 14 or not p[4].startswith("RBD"):
                continue
            try:
                mfe = float(p[13])
            except ValueError:
                continue
            rna, db = p[11], p[12]
            if not db or len(db) != len(rna):
                continue
            s = "SetA" if "SetA" in p[9] else ("SetB" if "SetB" in p[9] else "other")
            out[p[4]] = (rna, db, mfe, s)
    return out


def featurise(rna, db, mfe):
    """Both descriptions of one probe, from the same fold.

    Returns (positional, anatomical) dicts, or (None, None) if it will not
    parse. Deliberately symmetric: both are 'which base is where', and they
    differ only in what 'where' means.
    """
    roles, g = parse(db)
    if not roles:
        return None, None

    pos = Sparse(("p%d" % i, rna[i]) for i in range(len(rna)))
    pos["len"] = len(rna)
    pos["mfe"] = min(int(-mfe), 9)

    anat = Sparse()
    seen = Counter()
    # BUG FIXED HERE. src/anatomy.py assigns EVERY flank position offset 0, so
    # on a 36 nt probe with ~17 flank bases they all wrote to the key "flank0"
    # and only the last survived: 49% of the probe was being discarded. On a
    # 19 nt A51 site with almost no flank it is harmless, which is why this
    # went unseen at n=3 and destroyed the n=379 comparison.
    #
    # Flank positions now get their own offsets, numbered outward from the
    # hairpin on each side so the key means the same thing on every probe:
    # f5_1 is the base immediately 5' of the fold, f3_1 immediately 3'.
    lo = min((i for i, (r, _o) in roles.items() if r != "flank"), default=0)
    hi = max((i for i, (r, _o) in roles.items() if r != "flank"), default=len(rna) - 1)
    for i, (region, off) in roles.items():
        if i >= len(rna):
            continue
        if region == "flank":
            d = (lo - i) if i < lo else (i - hi)
            side = "f5" if i < lo else "f3"
            anat["%s_%d" % (side, min(d, MAX_OFFSET))] = rna[i]
        else:
            anat["%s%d" % (region, min(off, MAX_OFFSET))] = rna[i]
        seen[region] += 1
    # the shape itself, in the same vocabulary for every probe
    anat["loopsz"] = min(g["loop"], 9)
    anat["upsz"] = min(g["up"], 7)
    anat["bulgesz"] = min(g["bulge"], 4)
    anat["lowsz"] = min(g["low"], 7)
    anat["mfe"] = min(int(-mfe), 9)
    return pos, anat


def feature_keys(rows_pos, rows_anat):
    """Every key either description uses, so both models see a fixed schema."""
    kp, ka = set(), set()
    for d in rows_pos:
        kp |= set(d)
    for d in rows_anat:
        ka |= set(d)
    return sorted(kp), sorted(ka)


def iter_matrix(path, want_probes=None):
    """Yield (experiment_names, probe_id, set_name, [scores]) streaming.

    Tolerates a truncated gzip: stops cleanly at the last complete line.
    """
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf-8", errors="replace") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        exps = header[3:]
        yield exps, None, None, None
        try:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) != len(header):
                    continue
                pid = p[2]
                if want_probes is not None and pid not in want_probes:
                    continue
                yield None, pid, p[0], p[3:]
        except (EOFError, OSError):
            return


def binder_threshold(values, frac=TOP_FRAC):
    v = sorted(x for x in values if x == x)
    if not v:
        return None
    return v[int(len(v) * (1 - frac))]
