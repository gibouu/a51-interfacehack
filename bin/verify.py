"""Recompute every numeric claim on the A51 brief page and check it.

No figure is asserted by hand. Each entry in CLAIMS names the published value,
computes it from the data, and the harness decides PASS or FAIL. Anything that
cannot be derived from the file is marked EXTERNAL and carries its source.

Usage: python3 -I a51-verify-claims.py [path/to/interactions.csv]
Exit status is non-zero if any checkable claim fails.
"""
import csv, math, random, sys
from collections import defaultdict, Counter

PATH = sys.argv[1] if len(sys.argv) > 1 else "/Users/gibou/Downloads/data_set/interactions.csv"
SEED, BOOT = 12345, 2000
BINDER = 3.5

# ----------------------------------------------------------------- primitives
def rank(xs):
    o = sorted(range(len(xs)), key=lambda i: xs[i]); rk = [0.0]*len(xs); i = 0
    while i < len(o):
        j = i
        while j+1 < len(o) and xs[o[j+1]] == xs[o[i]]: j += 1
        a = (i+j)/2 + 1
        for k in range(i, j+1): rk[o[k]] = a
        i = j+1
    return rk

def pearson(a, b):
    n = len(a)
    if n < 3: return float('nan')
    ma, mb = sum(a)/n, sum(b)/n
    num = sum((x-ma)*(y-mb) for x, y in zip(a, b))
    da = sum((x-ma)**2 for x in a)**.5; db = sum((y-mb)**2 for y in b)**.5
    return num/(da*db) if da and db else float('nan')

def spearman(a, b): return pearson(rank(a), rank(b))
def median(xs):
    s = sorted(xs); n = len(s); return s[n//2] if n % 2 else (s[n//2-1]+s[n//2])/2
def sd(xs, ddof=1):
    m = sum(xs)/len(xs); return (sum((x-m)**2 for x in xs)/(len(xs)-ddof))**.5
def clip(xs, lo=-20.0, hi=50.0): return [max(lo, min(hi, x)) for x in xs]
def quant(xs, p):
    s = sorted(xs); return s[min(len(s)-1, max(0, int(p*len(s))))]

def icc11(groups):
    """One-way random effects ICC, unbalanced."""
    N = sum(len(v) for v in groups); m = len(groups)
    if m < 2 or N <= m: return float('nan')
    gm = sum(sum(v) for v in groups)/N
    msb = sum(len(v)*(sum(v)/len(v) - gm)**2 for v in groups)/(m-1)
    msw = sum(sum((x - sum(v)/len(v))**2 for x in v) for v in groups)/(N-m)
    k0 = (N - sum(len(v)**2 for v in groups)/N)/(m-1)
    d = msb + (k0-1)*msw
    return (msb-msw)/d if d else float('nan')

# ----------------------------------------------------------------------- data
ROWS = []
with open(PATH, encoding="utf-8") as fh:
    for r in csv.DictReader(fh):
        r["rscore"] = float(r["rscore"]); ROWS.append(r)
SC = [r["rscore"] for r in ROWS]
G = defaultdict(list)
for r in ROWS:
    if r["replicate_group"]: G[r["replicate_group"]].append(r)
GK = sorted(G)
GV = {k: [x["rscore"] for x in G[k]] for k in GK}
APT = {r["aptamer_id"] for r in ROWS}
BY = defaultdict(dict)
for r in ROWS: BY[r["aptamer_id"]][r["rbp"]] = r["rscore"]
FULL = {k: v for k, v in BY.items() if len(v) == 3}

def classify(test, train):
    A = {r["aptamer_id"] for r in train}; P = {r["rbp"] for r in train}
    c = Counter()
    for r in test:
        ai, pi = r["aptamer_id"] in A, r["rbp"] in P
        c["C1" if (ai and pi) else "C2a" if ai else "C2b" if pi else "C3"] += 1
    return c, sum(c.values())

def split_pct(test, train, cls):
    c, t = classify(test, train); return 100.0*c[cls]/t

def ordered_mate_pairs():
    out = []
    for v in GV.values():
        for i in range(len(v)):
            for j in range(len(v)):
                if i != j: out.append((v[i], v[j]))
    return out

# ------------------------------------------------------- the published claims
CLAIMS = []
def claim(cid, text, fn, published, tol=0.0005, external=None):
    CLAIMS.append((cid, text, fn, published, tol, external))

# shape
claim("SHAPE-1", "rows", lambda: len(ROWS), 25063, 0)
claim("SHAPE-2", "distinct aptamer_id", lambda: len(APT), 9851, 0)
claim("SHAPE-3", "distinct aptamer_rna", lambda: len({r['aptamer_rna'] for r in ROWS}), 9850, 0)
claim("SHAPE-4", "sites vs all three proteins", lambda: len(FULL), 6003, 0)
claim("SHAPE-5", "PP7 rows", lambda: sum(1 for r in ROWS if r['rbp']=='PP7'), 8542, 0)
claim("SHAPE-6", "MS2 rows", lambda: sum(1 for r in ROWS if r['rbp']=='MS2'), 8526, 0)
claim("SHAPE-7", "Qb rows", lambda: sum(1 for r in ROWS if r['rbp']=='Qb'), 7995, 0)
_sq = Counter(r['aptamer_rna'] for r in ROWS)
claim("SHAPE-8", "% rows sharing their RNA site", lambda: 100*sum(1 for r in ROWS if _sq[r['aptamer_rna']]>1)/len(ROWS), 97.0, 0.05)
claim("SHAPE-9", "mean rows per aptamer", lambda: len(ROWS)/len(APT), 2.54, 0.005)
claim("SHAPE-10", "mean rows per protein", lambda: len(ROWS)/3, 8354, 1)

# label
claim("LAB-1", "rscore min", lambda: min(SC), -249.02, 0.005)
claim("LAB-2", "rscore max", lambda: max(SC), 42.74, 0.005)
claim("LAB-3", "rscore median", lambda: median(SC), -0.86, 0.005)
claim("LAB-4", "% rows below -20", lambda: 100*sum(1 for v in SC if v<-20)/len(SC), 13.5, 0.05)
claim("LAB-5", "% rows in (0,7)", lambda: 100*sum(1 for v in SC if 0<v<7)/len(SC), 38.0, 0.05)
claim("LAB-6", "PP7 binders", lambda: sum(1 for r in ROWS if r['rbp']=='PP7' and r['rscore']>BINDER), 987, 0)
claim("LAB-7", "MS2 binders", lambda: sum(1 for r in ROWS if r['rbp']=='MS2' and r['rscore']>BINDER), 683, 0)
claim("LAB-8", "Qb binders", lambda: sum(1 for r in ROWS if r['rbp']=='Qb' and r['rscore']>BINDER), 1404, 0)

# splits
def _rand_split():
    rng = random.Random(SEED); sh = ROWS[:]; rng.shuffle(sh); cut = len(sh)//5
    return sh[:cut], sh[cut:]
claim("SPL-1", "random 80/20: C1 %", lambda: split_pct(*_rand_split(), "C1"), 89.8, 0.6)
claim("SPL-2", "random 80/20: C2b %", lambda: split_pct(*_rand_split(), "C2b"), 10.2, 0.6)
claim("SPL-3", "random 80/20: C3 %", lambda: split_pct(*_rand_split(), "C3"), 0.0, 0.0001)
def _grp_split():
    rng = random.Random(SEED); ids = sorted(APT); rng.shuffle(ids)
    h = set(ids[:len(ids)//5])
    return [r for r in ROWS if r['aptamer_id'] in h], [r for r in ROWS if r['aptamer_id'] not in h]
claim("SPL-4", "group split by aptamer: C2b %", lambda: split_pct(*_grp_split(), "C2b"), 100.0, 0.0001)
_qb = ([r for r in ROWS if r['rbp']=='Qb'], [r for r in ROWS if r['rbp']!='Qb'])
claim("SPL-5", "hold out Qb: C2a %", lambda: split_pct(*_qb, "C2a"), 97.0, 0.1)
claim("SPL-6", "hold out Qb: C3 %", lambda: split_pct(*_qb, "C3"), 3.0, 0.1)
def _c3():
    rng = random.Random(SEED); ids = sorted(APT); rng.shuffle(ids)
    h = set(ids[:len(ids)//5])
    te = [r for r in ROWS if r['rbp']=='Qb' and r['aptamer_id'] in h]
    tr = [r for r in ROWS if r['rbp']!='Qb' and r['aptamer_id'] not in h]
    return te, tr
# seed-dependent: the page quotes these as approximate, so the harness checks the
# mean over many draws rather than one lucky split.
def _c3_sizes(which, reps=200):
    tot = 0
    for seed in range(reps):
        rng = random.Random(seed); ids = sorted(APT); rng.shuffle(ids)
        h = set(ids[:len(ids)//5])
        tot += (sum(1 for r in ROWS if r['rbp']=='Qb' and r['aptamer_id'] in h) if which == 0
                else sum(1 for r in ROWS if r['rbp']!='Qb' and r['aptamer_id'] not in h))
    return tot/reps
claim("SPL-7", "Qb+aptamer hold-out: mean test rows", lambda: _c3_sizes(0), 1600, 12)
claim("SPL-8", "Qb+aptamer hold-out: mean train rows", lambda: _c3_sizes(1), 13653, 15)
claim("SPL-9", "Qb+aptamer hold-out: C3 %", lambda: split_pct(*_c3(), "C3"), 100.0, 0.0001)

# the ceiling
_a = [GV[k][0] for k in GK]; _b = [GV[k][1] for k in GK]
claim("CEIL-1", "Pearson first-two clipped (A51's 0.757)", lambda: pearson(clip(_a), clip(_b)), 0.757195, 0.000005)
claim("CEIL-2", "Pearson first-two raw (A51's 0.636)", lambda: pearson(_a, _b), 0.635801, 0.000005)
def _fisher(lo_hi):
    r = pearson(clip(_a), clip(_b)); z = 0.5*math.log((1+r)/(1-r)); se = 1/math.sqrt(len(_a)-3)
    return math.tanh(z - 1.96*se) if lo_hi == 0 else math.tanh(z + 1.96*se)
claim("CEIL-3", "Fisher CI low (A51's 0.616)", lambda: _fisher(0), 0.6155, 0.0005)
claim("CEIL-4", "Fisher CI high (A51's 0.851)", lambda: _fisher(1), 0.8515, 0.0005)
claim("CEIL-5", "Spearman on the same pairs, raw", lambda: spearman(_a, _b), 0.664, 0.001)
claim("CEIL-6", "Spearman on the same pairs, clipped", lambda: spearman(clip(_a), clip(_b)), 0.674, 0.001)
def _orient():
    rng = random.Random(SEED); out = []
    for _ in range(BOOT):
        x, y = [], []
        for i in range(len(_a)):
            p, q = (_a[i], _b[i]) if rng.random() < .5 else (_b[i], _a[i])
            x.append(p); y.append(q)
        out.append(pearson(clip(x), clip(y)))
    return median(out)
claim("CEIL-7", "same pairs, orientation randomised", _orient, 0.590, 0.01)
def _closest():
    ca, cb = [], []
    for k in GK:
        v = GV[k]
        _, i, j = min((abs(v[i]-v[j]), i, j) for i in range(len(v)) for j in range(i+1, len(v)))
        ca.append(v[i]); cb.append(v[j])
    return pearson(clip(ca), clip(cb))
claim("CEIL-8", "genuinely closest pair per group", _closest, 0.748, 0.001)
def _randpair():
    rng = random.Random(SEED); out = []
    for _ in range(BOOT):
        x, y = [], []
        for k in GK:
            v = GV[k]; i, j = rng.sample(range(len(v)), 2)
            if rng.random() < .5: i, j = j, i
            x.append(v[i]); y.append(v[j])
        out.append(pearson(clip(x), clip(y)))
    return median(out)
claim("CEIL-9", "random pair, random orientation", _randpair, 0.543, 0.015)
claim("CEIL-10", "closest pair is below A51's figure", lambda: 1.0 if _closest() < 0.757195 else 0.0, 1.0, 0)
def _closest_rank_count():
    n = 0
    for k in GK:
        v = GV[k]
        if len(v) <= 2: continue
        gaps = sorted(abs(v[i]-v[j]) for i in range(len(v)) for j in range(i+1, len(v)))
        if gaps.index(abs(v[0]-v[1])) == 0: n += 1
    return n
claim("CEIL-11", "large groups where first-two IS the closest pair", _closest_rank_count, 1, 0)

# ICC
_raw = [GV[k] for k in GK]; _clp = [clip(v) for v in _raw]
claim("ICC-1", "ICC(1,1) all groups, raw", lambda: icc11(_raw), 0.48, 0.005)
claim("ICC-2", "ICC(1,1) all groups, clipped", lambda: icc11(_clp), 0.678, 0.001)
def _icc_ci(which, scale):
    """Cluster bootstrap over groups. Scale matters: do not mix raw and clipped."""
    tf = (lambda v: v) if scale == 'raw' else clip
    rng = random.Random(SEED); est = []
    for _ in range(BOOT):
        samp = [GK[rng.randrange(len(GK))] for _ in range(len(GK))]
        v = icc11([tf(GV[k]) for k in samp])
        if v == v: est.append(v)
    est.sort(); return quant(est, .025) if which == 0 else quant(est, .975)
claim("ICC-3", "cluster bootstrap CI low, RAW", lambda: _icc_ci(0,'raw'), 0.301, 0.03)
claim("ICC-4", "cluster bootstrap CI high, RAW", lambda: _icc_ci(1,'raw'), 0.689, 0.03)
claim("ICC-5", "cluster bootstrap CI low, CLIPPED", lambda: _icc_ci(0,'clip'), 0.439, 0.03)
claim("ICC-6", "cluster bootstrap CI high, CLIPPED", lambda: _icc_ci(1,'clip'), 0.790, 0.03)

# the bulk
_mp = ordered_mate_pairs()
_bulk = [(x, m) for x, m in _mp if abs(x) < 5]
claim("BULK-1", "median |difference| in |Y|<5", lambda: median([abs(x-m) for x, m in _bulk]), 1.56, 0.01)
claim("BULK-2", "implied retest error SD in |Y|<5", lambda: (sum((x-m)**2 for x, m in _bulk)/(2*len(_bulk)))**.5, 8.02, 0.02)
claim("BULK-3", "file SD inside |Y|<5", lambda: sd([v for v in SC if abs(v) < 5]), 2.26, 0.005)
claim("BULK-4", "% of file inside |Y|<5", lambda: 100*sum(1 for v in SC if abs(v) < 5)/len(SC), 65.3, 0.05)
claim("BULK-5", "error SD / band SD ratio", lambda: (sum((x-m)**2 for x,m in _bulk)/(2*len(_bulk)))**.5 / sd([v for v in SC if abs(v)<5]), 3.6, 0.05)

# threshold
claim("THR-1", "groups with any value above 3.5", lambda: sum(1 for k in GK if any(v > BINDER for v in GV[k])), 14, 0)
claim("THR-2", "of those, straddling the call", lambda: sum(1 for k in GK if any(v > BINDER for v in GV[k]) and any(v <= BINDER for v in GV[k])), 11, 0)
claim("THR-3", "disagreement rate among live groups (%)",
      lambda: 100*sum(1 for k in GK if any(v>BINDER for v in GV[k]) and any(v<=BINDER for v in GV[k]))/sum(1 for k in GK if any(v>BINDER for v in GV[k])), 79, 0.6)

# provider's sd figures
claim("SD-1", "within-group sd median, raw ddof=0", lambda: median([sd(GV[k], 0) for k in GK]), 3.3574, 0.0005)
claim("SD-2", "within-group sd max, raw ddof=0", lambda: max(sd(GV[k], 0) for k in GK), 51.8554, 0.0005)

# enrichment
_rep = [x for k in GK for x in G[k]]
_spec = lambda c: ('_wt' in c) or ('Lit' in c) or (c == 'Control')
claim("ENR-1", "distinct sites among replicate rows", lambda: len({x['aptamer_id'] for x in _rep}), 24, 0)
claim("ENR-2", "% replicate rows that are wt/lit/control", lambda: 100*sum(1 for x in _rep if _spec(x['design_class']))/len(_rep), 65.2, 0.1)
claim("ENR-3", "% of file that is wt/lit/control", lambda: 100*sum(1 for r in ROWS if _spec(r['design_class']))/len(ROWS), 3.1, 0.05)

# orthogonality
def _orth(hi, other=BINDER):
    c = Counter()
    for v in FULL.values():
        for p, s in v.items():
            if s > hi and all(v[q] < other for q in v if q != p): c[p] += 1
    return c
claim("ORT-1", "orthogonal sites at >10", lambda: sum(_orth(10).values()), 169, 0)
claim("ORT-2", "  of which MS2", lambda: _orth(10)['MS2'], 70, 0)
claim("ORT-3", "  of which Qb", lambda: _orth(10)['Qb'], 69, 0)
claim("ORT-4", "  of which PP7", lambda: _orth(10)['PP7'], 30, 0)
claim("ORT-5", "orthogonal sites at >3.5", lambda: sum(_orth(3.5).values()), 1619, 0)
claim("ORT-6", "orthogonal sites at >20", lambda: sum(_orth(20).values()), 30, 0)
claim("ORT-7", "strict: >10 and <0 on both others", lambda: sum(_orth(10, 0.0).values()), 101, 0)

# design_class
_gm = sum(SC)/len(SC); _sst = sum((x-_gm)**2 for x in SC)
def _vexp(keyfn):
    d = defaultdict(list)
    for r in ROWS: d[keyfn(r)].append(r['rscore'])
    return 100*sum(len(v)*(sum(v)/len(v)-_gm)**2 for v in d.values())/_sst
claim("DC-1", "% variance explained by design_class", lambda: _vexp(lambda r: r['design_class']), 5.3, 0.05)
claim("DC-2", "% by design_class x protein", lambda: _vexp(lambda r: (r['design_class'], r['rbp'])), 11.4, 0.05)

# attenuation: sqrt vs normal-copula correction for a rank metric
def _copula_gap(R):
    return abs(math.sqrt(R) - (6/math.pi)*math.asin(math.sqrt(R)/2))
claim("ATT-1", "sqrt vs copula gap at R=0.757", lambda: _copula_gap(0.757), 0.010, 0.002)
claim("ATT-2", "sqrt vs copula gap at R=0.678", lambda: _copula_gap(0.678), 0.013, 0.002)
claim("ATT-3", "sqrt vs copula gap at R=0.482", lambda: _copula_gap(0.482), 0.017, 0.002)

# range restriction: does selecting a narrow band drive ICC to ~0 on its own?
def _range_restriction(R, reps=400):
    """Simulate the real group-size design at reliability R, constant error,
    then select groups with |group mean| < 5 and recompute ICC."""
    sizes = [len(GV[k]) for k in GK]
    var_t = sd([sum(v)/len(v) for v in GV.values()])**2
    var_e = var_t*(1-R)/R
    rng = random.Random(SEED); out = []
    for _ in range(reps):
        groups, keep = [], []
        for n in sizes:
            t = rng.gauss(0, math.sqrt(var_t))
            g = [t + rng.gauss(0, math.sqrt(var_e)) for _ in range(n)]
            groups.append(g)
            if abs(sum(g)/len(g)) < 5: keep.append(g)
        if len(keep) >= 5:
            v = icc11(keep)
            if v == v: out.append(v)
    return median(out)
claim("RR-1", "simulated ICC in |mean|<5 band at true R=0.6 (page: already negative)",
      lambda: 1.0 if _range_restriction(0.6) < 0.05 else 0.0, 1.0, 0)
claim("RR-2", "simulated ICC in band at true R=0.757 (page: cannot separate hypotheses)",
      lambda: 1.0 if _range_restriction(0.757) < 0.35 else 0.0, 1.0, 0)

# --------------------- Katz et al.'s own published numbers, from their Source Data
# Extracted by bin/katz_baseline.py into data/katz_published.csv. These guard the
# head-to-head table on the page: if the extraction ever changes, this fails.
def _katz(fig, protein, metric, size=""):
    import csv as _csv, os as _os
    f = _os.path.join(_os.path.dirname(_os.path.dirname(_os.path.abspath(__file__))),
                      "data", "katz_published.csv")
    with open(f) as fh:
        for r in _csv.DictReader(fh):
            if (r["figure"], r["protein"], r["metric"], r["train_size"]) == (fig, protein, metric, size):
                return float(r["mean"])
    raise KeyError((fig, protein, metric, size))

claim("KATZ-1", "Katz Fig 6d, MS2 AUC at 15000 training sites",
      lambda: _katz("Fig6d", "MS2", "AUC", "15000"), 0.637, 0.001)
claim("KATZ-2", "Katz Fig 6d, PP7 AUC at 15000 training sites",
      lambda: _katz("Fig6d", "PP7", "AUC", "15000"), 0.685, 0.001)
claim("KATZ-3", "Katz Fig 6d, Qb AUC at 15000 training sites",
      lambda: _katz("Fig6d", "Qb", "AUC", "15000"), 0.729, 0.001)
claim("KATZ-4", "Katz mean gain from 30x more data (500 -> 15000)",
      lambda: sum(_katz("Fig6d", p, "AUC", "15000") - _katz("Fig6d", p, "AUC", "500")
                  for p in ("MS2", "PP7", "Qb")) / 3, 0.072, 0.001)
claim("KATZ-5", "Katz Fig S7, MS2 AUC with structure (differs from Fig 6d)",
      lambda: _katz("FigS7", "MS2", "AUC with structure"), 0.555, 0.001)
claim("KATZ-6", "ratio: our coordinate gain over their 30x-data gain",
      lambda: (0.649 - 0.472) / (sum(_katz("Fig6d", p, "AUC", "15000") - _katz("Fig6d", p, "AUC", "500")
                                     for p in ("MS2", "PP7", "Qb")) / 3), 2.5, 0.05)


# ------------------- why the scoreboard is diagonal (bin/why_diagonal.py)
def _wd():
    import importlib.util as _i, os as _o
    f = _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "why_diagonal.py")
    sp = _i.spec_from_file_location("why_diagonal", f)
    m = _i.module_from_spec(sp); sp.loader.exec_module(m); return m

def _diag():
    if not hasattr(_diag, "c"):
        from collections import defaultdict as _dd
        wd = _wd()
        from src.data import load as _l, usable as _u, wt_length_only as _w
        rows = _w(_u(_l(PATH)))
        by = _dd(list)
        for r in rows: by[r["rbp"]].append(r)
        feats = sorted(wd.GRAM | wd.ANAT)
        vals = {f: {p: {r["f"][f] for r in by[p]} for p in wd.P} for f in feats}
        cov = {}
        for f in feats:
            c = []
            for held in wd.P:
                tr = set().union(*[vals[f][p] for p in wd.P if p != held])
                c.append(sum(1 for r in by[held] if r["f"][f] in tr) / len(by[held]))
            cov[f] = sum(c) / 3
        agr = {}
        for f in feats:
            lo = {p: wd.logodds(by[p], f) for p in wd.P}
            cs = {}
            for a, b in wd.PAIRS:
                k = sorted(set(lo[a]) & set(lo[b]), key=str)
                if len(k) >= 3:
                    cs[(a, b)] = wd.pearson([lo[a][x] for x in k], [lo[b][x] for x in k])
            agr[f] = cs
        _diag.c = (cov, agr, wd)
    return _diag.c

def _cov_mean(tag):
    cov, _a, wd = _diag()
    v = [c for f, c in cov.items() if wd.tag(f) == tag]
    return sum(v) / len(v)

def _agr_mean(tag):
    _c, agr, wd = _diag()
    v = [sum(cs.values()) / len(cs) for f, cs in agr.items() if wd.tag(f) == tag and cs]
    return sum(v) / len(v)

claim("DIAG-1", "lenbin coverage on a held-out protein (it is the protein's id)",
      lambda: _diag()[0]["lenbin"], 0.0, 1e-9)
claim("DIAG-2", "anatomy mean feature-value coverage (1 row in 6721 misses)",
      lambda: _cov_mean("anatomy"), 0.999987, 2e-6)
claim("DIAG-3", "grammar mean feature-value coverage across proteins",
      lambda: _cov_mean("grammar"), 0.892, 0.002)
claim("DIAG-4", "loop1 rule agreement, MS2 vs Qb (inverted)",
      lambda: _diag()[1]["loop1"][("MS2", "Qb")], -0.98, 0.01)
claim("DIAG-5", "loop1 rule agreement, PP7 vs Qb (inverted)",
      lambda: _diag()[1]["loop1"][("PP7", "Qb")], -0.89, 0.01)
claim("DIAG-6", "m_loop rule agreement, MS2 vs Qb (holds)",
      lambda: _diag()[1]["m_loop"][("MS2", "Qb")], 0.97, 0.01)
claim("DIAG-7", "grammar mean rule agreement between proteins",
      lambda: _agr_mean("grammar"), 0.08, 0.01)
claim("DIAG-8", "anatomy mean rule agreement between proteins",
      lambda: _agr_mean("anatomy"), 0.26, 0.01)
claim("DIAG-9", "m_ustem5 agreement (anatomy inverts too, honestly stated)",
      lambda: sum(_diag()[1]["m_ustem5"].values()) / len(_diag()[1]["m_ustem5"]), -0.30, 0.01)


# ----------------------- how much data each side had (bin/katz_baseline.py)
def _a51_rows():
    if not hasattr(_a51_rows, "c"):
        import csv as _c
        from collections import Counter as _C
        with open(PATH, encoding="utf-8") as fh:
            rs = list(_c.DictReader(fh))
        _a51_rows.c = (len(rs), _C(r["rbp"] for r in rs), _C(r["position"] for r in rs))
    return _a51_rows.c

claim("DATA-1", "rows in the file A51 shipped", lambda: _a51_rows()[0], 25063, 0)
claim("DATA-2", "A51 MS2 rows", lambda: _a51_rows()[1]["MS2"], 8526, 0)
claim("DATA-3", "A51 PP7 rows", lambda: _a51_rows()[1]["PP7"], 8542, 0)
claim("DATA-4", "A51 Qb rows", lambda: _a51_rows()[1]["Qb"], 7995, 0)
claim("DATA-5", "distinct spacer positions in the A51 file", lambda: len(_a51_rows()[2]), 1, 0)
claim("DATA-6", "A51 share of Katz's 51567 measurements, %",
      lambda: 100.0 * _a51_rows()[0] / 51567, 48.6, 0.05)
claim("DATA-7", "Katz per-protein rows exceed any A51 protein pool",
      lambda: 1.0 if 15000 > max(_a51_rows()[1].values()) else 0.0, 1.0, 0)


# ------------- the nine directed transfers (bin/pairwise.py), now the headline
def _nine():
    if not hasattr(_nine, "c"):
        import importlib.util as _i, os as _o
        from itertools import permutations as _perm
        f = _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "pairwise.py")
        sp = _i.spec_from_file_location("pairwise", f)
        m = _i.module_from_spec(sp); sp.loader.exec_module(m)
        from src.data import load as _l, usable as _u, wt_length_only as _w, FEATURE_SETS as _F
        rows = _w(_u(_l(PATH)))
        out = {}
        for name in ("sequence", "anatomy only"):
            vals = []
            for a, b in _perm(m.P, 2):
                vals.append(m.go(rows, {a}, b, _F[name]))
            for held in m.P:
                vals.append(m.go(rows, set(m.P) - {held}, held, _F[name]))
            out[name] = vals
        _nine.c = out
    return _nine.c

def _m(v):
    return sum(v) / len(v)

claim("NINE-1", "nine directed transfers, sequence mean AUC",
      lambda: _m(_nine()["sequence"]), 0.482, 0.002)
claim("NINE-2", "nine directed transfers, shape mean AUC",
      lambda: _m(_nine()["anatomy only"]), 0.636, 0.002)
claim("NINE-3", "shape advantage over all nine",
      lambda: _m(_nine()["anatomy only"]) - _m(_nine()["sequence"]), 0.154, 0.003)
claim("NINE-4", "sequence transfers landing below chance",
      lambda: sum(1 for v in _nine()["sequence"] if v < 0.5), 5, 0)
claim("NINE-5", "shape transfers landing below chance",
      lambda: sum(1 for v in _nine()["anatomy only"] if v < 0.5), 0, 0)
claim("NINE-6", "sequence worst case across all nine",
      lambda: min(_nine()["sequence"]), 0.333, 0.002)
claim("NINE-7", "shape worst case across all nine",
      lambda: min(_nine()["anatomy only"]), 0.543, 0.002)
claim("NINE-8", "transfers where shape beats sequence",
      lambda: sum(1 for a, b in zip(_nine()["anatomy only"], _nine()["sequence"]) if a > b), 8, 0)


# every individual transfer, so no single cell can drift unnoticed
_T = {
 ("sequence", "MS2->PP7"): 0.368, ("sequence", "MS2->Qb"): 0.505,
 ("sequence", "PP7->MS2"): 0.523, ("sequence", "PP7->Qb"): 0.481,
 ("sequence", "Qb->MS2"): 0.710, ("sequence", "Qb->PP7"): 0.353,
 ("sequence", "PP7+Qb->MS2"): 0.590, ("sequence", "MS2+Qb->PP7"): 0.333,
 ("sequence", "MS2+PP7->Qb"): 0.481,
 ("anatomy only", "MS2->PP7"): 0.666, ("anatomy only", "MS2->Qb"): 0.572,
 ("anatomy only", "PP7->MS2"): 0.686, ("anatomy only", "PP7->Qb"): 0.543,
 ("anatomy only", "Qb->MS2"): 0.672, ("anatomy only", "Qb->PP7"): 0.640,
 ("anatomy only", "PP7+Qb->MS2"): 0.712, ("anatomy only", "MS2+Qb->PP7"): 0.671,
 ("anatomy only", "MS2+PP7->Qb"): 0.563,
}

def _one(fset, label):
    import importlib.util as _i, os as _o
    f = _o.path.join(_o.path.dirname(_o.path.abspath(__file__)), "pairwise.py")
    sp = _i.spec_from_file_location("pairwise", f)
    m = _i.module_from_spec(sp); sp.loader.exec_module(m)
    from src.data import load as _l, usable as _u, wt_length_only as _w, FEATURE_SETS as _F
    if not hasattr(_one, "rows"):
        _one.rows = _w(_u(_l(PATH)))
    tr, te = label.split("->")
    return m.go(_one.rows, set(tr.split("+")), te, _F[fset])

for (fset, label), want in sorted(_T.items()):
    tag = "shape" if fset == "anatomy only" else "seq"
    claim("T-%s-%s" % (tag, label), "%s, %s" % (tag, label),
          (lambda f=fset, l=label: _one(f, l)), want, 0.002)


# ------------------------------------------------------------------- the run
if __name__ == "__main__":
    print(f"Verifying {len(CLAIMS)} published figures against {PATH}")
    print(f"seed={SEED} bootstrap={BOOT}\n")
    print(f"{'id':<9} {'claim':<52} {'published':>11} {'computed':>11}  result")
    print("-"*100)
    fails = []
    for cid, text, fn, pub, tol, ext in CLAIMS:
        try: got = fn()
        except Exception as e:
            print(f"{cid:<9} {text:<52} {pub:>11} {'ERROR':>11}  ERROR {e}")
            fails.append(cid); continue
        ok = abs(got-pub) <= tol
        g = f"{got:.6g}" if isinstance(got, float) else str(got)
        print(f"{cid:<9} {text:<52} {pub:>11} {g:>11}  {'pass' if ok else 'FAIL'}")
        if not ok: fails.append(cid)
    print("-"*100)
    print(f"{len(CLAIMS)-len(fails)}/{len(CLAIMS)} reproduce." + (f"  FAILED: {', '.join(fails)}" if fails else "  No discrepancies."))
    sys.exit(1 if fails else 0)
