"""One-shot transfer: give the model ONE known site for the new protein.

WHY THIS EXISTS. The n=379 run tested a weaker cousin of our method, because
RNAcompete has no reference sites and "mutations relative to this protein's own
wild type" is undefined there. That was the right thing to report, but it was
never the method we actually built.

THE IDEA THAT UNBLOCKS IT. You cannot take an edit distance between two
unrelated 38-mers and get anything meaningful. But shape coordinates give you
a CANONICAL ALIGNMENT between any two hairpins: both have a loop, both have an
upper stem, both have offsets within them. So "does this base match the
reference" is answerable for any pair, however unrelated their sequences --
and that is exactly the comparison the A51 features make against a wild type.

Shape coordinates are what make the reference comparison possible at all.
That is a stronger argument for them than the one we have been making.

WHAT IT CHANGES ABOUT THE CLAIM. Zero-shot becomes one-shot: the model is
given a single known binding site for the held-out protein and ranks everything
else. That is weaker than zero-shot and it is honest -- and it matches the real
situation, since anyone who cares about a protein usually knows one site for it.
It is also exactly what the A51 setting is: MS2, PP7 and Qb all have published
wild-type operators.

Deterministic: the reference is the highest-scoring TRAINING-half probe, chosen
by a fixed rule, so there is no sampling and no leakage from the test half.
"""
from .anatomy import parse

MAXOFF = 6


def roles_of(rna, db):
    """position -> (region, capped offset), or None if it will not parse."""
    r, g = parse(db)
    if not r:
        return None, None
    out = {}
    for i, (region, off) in r.items():
        if i < len(rna):
            out[i] = (region, min(off, MAXOFF))
    return out, g


def role_map(rna, db):
    """(region, offset) -> base. The canonical frame two hairpins share."""
    r, g = roles_of(rna, db)
    if r is None:
        return None, None
    m = {}
    for i, key in r.items():
        m.setdefault(key, rna[i])
    return m, g


def compare(probe, reference, REGIONS):
    """Describe a probe by how it DIFFERS from a reference, role by role.

    This is the A51 featurisation, generalised: there, differences were
    mutations against a wild type of the same length. Here the two sequences
    need not be related at all -- the shared frame does the alignment.
    """
    pm, pg = probe
    rm, rg = reference
    if pm is None or rm is None:
        return None
    f = {}
    shared = 0
    for rg_name in REGIONS:
        same = diff = absent = 0
        for (region, off), base in rm.items():
            if region != rg_name:
                continue
            if (region, off) not in pm:
                absent += 1
            elif pm[(region, off)] == base:
                same += 1
            else:
                diff += 1
        shared += same
        f["m_" + rg_name] = min(diff, 4)          # mismatches, as A51 counts mutations
        f["a_" + rg_name] = min(absent, 3)        # roles the reference has and this probe lacks
    f["nmatch"] = min(shared, 12)
    # shape difference, which the A51 set also carried
    for k in ("loop", "up", "bulge", "low"):
        f["d_" + k] = max(-4, min(4, pg[k] - rg[k])) if pg and rg else 0
    f["mfe_d"] = max(-5, min(5, int(round((pg.get("mfe", 0) - rg.get("mfe", 0)))))) if False else 0
    return f
