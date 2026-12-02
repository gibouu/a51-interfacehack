/* ===========================================================================
   data.js — the single source of truth for every number shown on any version
   of the Low Cortisol presentation site.

   EVERY value here is transcribed from something committed in this repo, and
   each block names which. Not all of it is a benchmark log: the design outputs
   (the candidate cassette, the array plan) are design outputs, and are labelled
   as predictions on the pages rather than as measurements.

   Each block below names its own source. They are not all the same file:

     results/unified_benchmark.log   the matched C3 ladder, the paired CIs, the
                                     selective-prediction table and the indel
                                     boundary. One pipeline, stdlib Python,
                                     deterministic (a rerun under a different
                                     PYTHONHASHSEED is byte-identical).
     bin/unified_benchmark.py        the parameters that produce that log, where
                                     the log itself does not print them (the
                                     random-gate null is 1,000 draws; the paired
                                     bootstrap is 2,000 resamples).
     results/gpu_frontier.log        the foundation-model band. sklearn + torch
                                     on CUDA, NOT the same implementation as the
                                     stdlib ladder, so it carries its own
                                     in-script baseline and is never mixed in.
     bin/verify.py                   119/119 claims reproduce, and the
                                     identity-vs-anatomy correlations (DIAG-4/5/6).
     assets/fig1_tactile_and_ladder.svg (from bin/figure_grip.py)  the per-region
                                     binding-drop ranges.
     README.md / bin/power.py        the candidate cassette and the 32-protein
                                     array plan. These are design outputs, not
                                     benchmark measurements, and the pages say so.
   =========================================================================== */

export const META = {
  team: "Team Low Cortisol",
  event: "A51 InterfaceHack",
  place: "Paris",
  date: "2 December 2026",
  repo: "https://github.com/gibouu/a51-interfacehack",
  rowsTotal: 25063,
  rowsUsable: 24947,
  rowsSameLength: 6721,
  rowsIndel: 18226,
  claims: 119,
  bootstraps: 2000,     // paired bootstrap resamples (unified_benchmark.py)
  nullDraws: 1000,      // random same-size gates in the selective-prediction null
};

/* --- the three grippers -------------------------------------------------- */
/* Wild-type operators and their real folds. Lengths 19 / 20 / 25 — no length
   is shared, which is why "0% sequence overlap" across proteins is true by
   construction and is NOT by itself evidence of anything. Said on the page.   */
export const WT = {
  MS2: { seq: "ACAUGAGGAUUACCCAUGU",       db: "(((((.((....)))))))",       mfe: -4.7, len: 19 },
  Qb:  { seq: "AUGCAUGUCUAAGACAGCAU",      db: "((((.((((...))))))))",      mfe: -6.0, len: 20 },
  PP7: { seq: "UAAGGAGUUUAUAUGGAAACCCUUA", db: "(((((.((((......)))))))))", mfe: -6.6, len: 25 },
};
export const PROTS = ["MS2", "Qb", "PP7"];
export const PRETTY = { MS2: "MS2", Qb: "Qβ", PP7: "PP7" };

/* --- the matched C3 ladder ----------------------------------------------- */
/* unified_benchmark.log §1. One learner (L2 logistic), one feature pipeline,
   identical 6,721 rows, 0% sequence overlap, held-out protein.               */
export const LADDER = [
  { key: "shift3",  name: "Fold regions shifted by +3",   note: "9 feat",   Qb: 0.5792, MS2: 0.4473, PP7: 0.4199, mean: 0.4822, kind: "control" },
  { key: "absseq",  name: "Absolute sequence one-hot",    note: "100 feat, no WT", Qb: 0.5154, MS2: 0.5410, PP7: 0.5047, mean: 0.5204, kind: "control" },
  { key: "scram",   name: "Hash-scrambled WT positions",  note: "9 feat",   Qb: 0.4787, MS2: 0.5672, PP7: 0.5695, mean: 0.5384, kind: "control" },
  { key: "nmut",    name: "WT distance only",             note: "1 feat",   Qb: 0.5206, MS2: 0.6057, PP7: 0.4919, mean: 0.5394, kind: "control" },
  { key: "shift5",  name: "Fold regions shifted by +5",   note: "9 feat",   Qb: 0.5454, MS2: 0.6091, PP7: 0.5486, mean: 0.5677, kind: "control" },
  { key: "shift1",  name: "Fold regions shifted by +1",   note: "9 feat",   Qb: 0.5542, MS2: 0.5488, PP7: 0.6482, mean: 0.5837, kind: "control" },
  { key: "bins",    name: "7 equal string bins",          note: "fold ignored, 9 feat", Qb: 0.5781, MS2: 0.6426, PP7: 0.6400, mean: 0.6202, kind: "rival" },
  { key: "real",    name: "REAL WT-frame fold regions",   note: "9 feat",   Qb: 0.5938, MS2: 0.7518, PP7: 0.6785, mean: 0.6747, kind: "ours" },
  { key: "pair",    name: "+ pair_broken & pair_retained", note: "13 feat", Qb: 0.5922, MS2: 0.7573, PP7: 0.6883, mean: 0.6793, kind: "ours" },
];

/* --- the paired bootstrap CIs -------------------------------------------- */
/* unified_benchmark.log §2. PAIRED on identical test rows, 2,000 resamples.
   A delta whose interval straddles 0 is shown straddling 0. No rounding up.  */
export const PAIRED = [
  {
    key: "vs_absseq", label: "REAL fold (9) − absolute sequence (100)",
    short: "vs. sequence",
    rows: {
      Qb:  { d: +0.0784, lo: +0.0393, hi: +0.1182 },
      MS2: { d: +0.2108, lo: +0.1599, hi: +0.2640 },
      PP7: { d: +0.1738, lo: +0.1385, hi: +0.2097 },
    },
    verdict: "3 / 3 exclude zero",
  },
  {
    key: "vs_bins", label: "REAL fold (9) − 7 equal string bins (9)",
    short: "vs. equal bins",
    rows: {
      Qb:  { d: +0.0157, lo: -0.0156, hi: +0.0486 },
      MS2: { d: +0.1092, lo: +0.0851, hi: +0.1327 },
      PP7: { d: +0.0385, lo: +0.0187, hi: +0.0593 },
    },
    verdict: "2 / 3 exclude zero — Qβ straddles",
  },
  {
    key: "vs_shift3", label: "REAL fold (9) − fold regions shifted by +3 (9)",
    short: "vs. shifted +3",
    rows: {
      Qb:  { d: +0.0146, lo: -0.0158, hi: +0.0453 },
      MS2: { d: +0.3045, lo: +0.2661, hi: +0.3427 },
      PP7: { d: +0.2586, lo: +0.2164, hi: +0.3029 },
    },
    verdict: "2 / 3 exclude zero — Qβ straddles",
  },
  {
    key: "pair_vs_real", label: "+ pair features (13) − REAL fold (9)",
    short: "pair features",
    rows: {
      Qb:  { d: -0.0016, lo: -0.0137, hi: +0.0096 },
      MS2: { d: +0.0054, lo: -0.0040, hi: +0.0142 },
      PP7: { d: +0.0098, lo: +0.0030, hi: +0.0166 },
    },
    verdict: "1 / 3 excludes zero — a small effect, reported small",
  },
];

/* --- selective prediction ------------------------------------------------ */
/* unified_benchmark.log §3. Coverage is matched exactly; the null is a random
   subsample of the SAME size, so p is the fraction of random gates that do at
   least as well as the MFE gate.                                            */
export const SENSOR = [
  { prot: "MS2", cov: 0.70, full: 0.7518, mfe: 0.7725, conf: 0.5649, nul: 0.7519, p: 0.055 },
  { prot: "PP7", cov: 0.83, full: 0.6785, mfe: 0.7131, conf: 0.6769, nul: 0.6785, p: 0.000 },
  { prot: "Qb",  cov: 0.84, full: 0.5938, mfe: 0.5853, conf: 0.6130, nul: 0.5941, p: 0.910 },
];

/* --- scope boundary: indels ---------------------------------------------- */
/* unified_benchmark.log §4. 18,226 rows, hashed by aptamer_rna so the test
   sequences are strictly disjoint. This is the part that does NOT work well.  */
export const INDELS = [
  { prot: "Qb",  n: 2932, edit: 0.4629, fold: 0.5399 },
  { prot: "MS2", n: 3232, edit: 0.4356, fold: 0.5174 },
  { prot: "PP7", n: 2805, edit: 0.5155, fold: 0.5523 },
];

/* --- the foundation-model band ------------------------------------------- */
/* gpu_frontier.log. Different implementation (sklearn / torch, CUDA, not
   deterministic), so it carries its OWN in-script hand-built baseline and is
   never mixed into the stdlib ladder above.                                  */
export const GPU = {
  note: "AWS g7e.2xlarge · 96 GB Blackwell · sklearn + torch · CUDA, not bit-deterministic",
  baselineKey: "hand13",
  rows: [
    { key: "hand13", name: "Hand-built 13 feat (fold + pair)", Qb: 0.5774, MS2: 0.7552, PP7: 0.6833, mean: 0.6720, kind: "ours" },
    { key: "hybrid", name: "Hybrid role-delta RNA-FM + fold/pair", Qb: 0.5810, MS2: 0.6911, PP7: 0.6869, mean: 0.6530, kind: "fm" },
    { key: "delta",  name: "Frozen WT-relative role-delta RNA-FM", Qb: 0.5822, MS2: 0.5868, PP7: 0.6600, mean: 0.6097, kind: "fm" },
    { key: "mean",   name: "Frozen mean-pooled RNA-FM (99.5M)",    Qb: 0.5717, MS2: 0.5687, PP7: 0.5502, mean: 0.5635, kind: "fm" },
    { key: "ftsia",  name: "Fine-tuned siamese delta RNA-FM",      Qb: 0.5714, MS2: 0.4456, PP7: 0.5390, mean: 0.5187, kind: "ft" },
    { key: "ftstd",  name: "Fine-tuned RNA-FM (standard)",         Qb: 0.5194, MS2: 0.4439, PP7: 0.5373, mean: 0.5002, kind: "ft" },
  ],
  caveat:
    "The two fine-tuned arms are an untuned recipe: one learning rate for a random head and three unfrozen transformer layers, 5 epochs, two training proteins, no warm-up, no validation split, one seed. They are reported as what they are — a negative control on naive high-capacity fine-tuning — not as a verdict on RNA-FM.",
};

/* --- the tactile map ----------------------------------------------------- */
/* Per-region binding drop when a mutation lands there, across all three
   proteins (assets/fig1_tactile_and_ladder.svg, from bin/figure_grip.py).     */
export const TACTILE = [
  { role: "loop",  title: "Loop apex",   sub: "primary contact patch", lo: -18.7, hi: -8.5,  verdict: "every gripper feels it" },
  { role: "bulge", title: "Bulge",       sub: "pinch / force closure", lo: -10.4, hi: -4.9,  verdict: "every gripper feels it" },
  { role: "ustem", title: "Upper stem",  sub: "structural linkage",    lo: null,  hi: null,  verdict: "matters only when the pair breaks" },
  { role: "lstem", title: "Lower stem",  sub: "handle shaft",          lo: -0.7,  hi: +8.2,  verdict: "inert — holds posture, not chemistry" },
];

/* --- why a rule learned on one protein inverts on the next ---------------- */
/* bin/verify.py DIAG-4 / DIAG-5 / DIAG-6. The cleanest single pair of numbers
   in the whole project.                                                      */
export const DIAG = {
  identity: [
    { pair: "MS2 vs Qβ", r: -0.98 },
    { pair: "PP7 vs Qβ", r: -0.89 },
  ],
  anatomy: [{ pair: "MS2 vs Qβ", r: +0.97 }],
};

/* --- three things we found in the assay itself ---------------------------- */
/* Not results about our model — results about the benchmark, useful to anyone
   who uses this dataset. All three are in bin/verify.py (CEIL-1, ICC-1, ICC-2,
   and the collider and MFE-regime blocks).                                    */
export const DISCOVERIES = [
  {
    key: "reliability",
    title: "The reliability figure depends on which replicate goes in which column",
    body:
      "The published figure is reproduced exactly \u2014 0.7572 \u2014 by correlating the first two replicates " +
      "as they appear in the file. Randomise which of the two occupies which column, same pairs and same " +
      "values, and it falls to 0.590. Draw a random pair with random orientation and it is 0.543. It is not " +
      "a best-pair effect either: the genuinely closest pair gives 0.748, and in only one large group is the " +
      "first-two pair actually the closest. ICC(1,1), which is orientation-invariant by construction, is 0.48 " +
      "raw and 0.68 clipped. Claims CEIL-1 to CEIL-11 and ICC-1 in bin/verify.py.",
    numbers: [
      { k: "first two, as filed", v: "0.757" },
      { k: "orientation randomised", v: "0.590" },
      { k: "random pair", v: "0.543" },
      { k: "ICC(1,1), raw", v: "0.48" },
    ],
  },
  {
    key: "collider",
    title: "Filtering on “binds in either context” manufactures a negative correlation",
    body:
      "Keep only the variants that bind in at least one of the two reporter contexts and the two contexts " +
      "anti-correlate — in 12 of 12 shuffled controls, where there is nothing to correlate. It is collider bias: " +
      "conditioning on a common effect of two independent causes. Any analysis that pre-filters this way inherits it.",
    numbers: [{ k: "shuffled controls showing it", v: "12 / 12" }],
  },
  {
    key: "regime",
    title: "Below −10 kcal/mol the assay has a floor, not a gradient",
    body:
      "Folding energy predicts outright failures — repression score under −20 — at AUC 0.69 to 0.73 across all " +
      "three proteins. Past −10 kcal/mol the hairpin is too stable to be read at all: one row in 1,668 clears a " +
      "repression score of 10. That is the physical reason the gate has an upper edge as well as a lower one.",
    numbers: [
      { k: "crash AUC from energy alone", v: "0.69 – 0.73" },
      { k: "rows past −10 that still work", v: "1 / 1,668" },
    ],
  },
];


/* --- the baseline the brief names ---------------------------------------- */
/* results/katz_headtohead.txt, which joins data/katz_published.csv (read from
   Katz et al.'s own Source Data workbook by bin/katz_baseline.py) to our
   leave-one-out AUCs in docs/lab/model.json.

   Their protocol is their own - 100 random folds on the full Katz screen,
   not our hash folds on the 48.6% A51 shipped - so this is two reported
   results side by side, not a controlled contest. What is not in doubt is
   the asymmetry: they trained on the protein they scored, and we did not.   */
export const KATZ = {
  trainRows: 15000,
  rows: [
    { prot: "MS2", katz: 0.6369, ours: 0.7518 },
    { prot: "PP7", katz: 0.6846, ours: 0.6785 },
    { prot: "Qb",  katz: 0.7289, ours: 0.5938 },
  ],
  meanKatz: 0.6835,
  meanOurs: 0.6747,
  /* what 30x more training data buys them, against what the coordinate
     change buys us on identical rows and the same learner */
  theirGain30x: 0.0721,
  ourFrameGain: 0.1543,
  ratio: 2.1,
  caveat:
    "Katz et al. report 100 random folds on their full screen with their own " +
    "preprocessing; we report hash-fold hold-one-protein-out on the file A51 " +
    "shipped, which is 48.6% of their measurements. Two reported results placed " +
    "side by side, not a controlled contest on identical splits.",
};

/* --- the cross-assay side quest, answered with a negative ----------------- */
/* results/crossassay.txt. The brief sets the bar at r = 0.17, the published
   agreement between Buenrostro's in-vitro MS2 affinities and this screen.
   We measured something tighter: the SAME screen, same lab, same proteins,
   same library, with the binding site moved ONE base.                        */
export const CROSSASSAY = {
  bar: 0.17,
  hairpins: 7270,
  rows: [
    { prot: "MS2", n: 2401, pearson: 0.158, r2: 0.025 },
    { prot: "Qb",  n: 2452, pearson: 0.001, r2: 0.000 },
    { prot: "PP7", n: 2417, pearson: 0.175, r2: 0.031 },
  ],
  verdict:
    "This assay agrees with itself, one base apart, no better than it agrees " +
    "with a different assay in a different organism. The r = 0.17 bar is not a " +
    "cross-assay problem. It is the reproducibility of the measurement.",
};

/* --- ready-to-order switches --------------------------------------------- */
/* [target, sequence, dot-bracket, MFE, on-target rscore, worst off-target]
   These are DESIGN CANDIDATES with PREDICTED scores, not measurements. They sit
   in the candidate selection band of -9.5 to -3.8 kcal/mol (README section 4C),
   which is deliberately wider at the top than the -10 to -4 gate used for
   selective prediction — so a candidate at -3.8 is outside the gate by design.
   Nothing here has been measured in a cell.                                    */
export const SWITCHES = [
  ["MS2", "AGAACAGCAUUAGCGUUCU",       "(((((.((....)))))))",       -5.0, 19.8, -50.8],
  ["MS2", "ACACGAGGAUCACCCGUGC",       ".((((.((....)))))).",       -4.9, 31.7, -38.8],
  ["MS2", "UAAGGAGUUUGUGUAGAAACCCUUA", "(((((.((((......)))))))))", -6.0, 12.1, -51.5],
  ["MS2", "AUGACAAGUUAACUGUCAU",       "((((((.......))))))",       -4.9, 19.2, -24.7],
  ["MS2", "AGUGUAGGACUACCACACU",       "(((((.(.....).)))))",       -4.8, 20.1, -15.8],
  ["Qb",  "AAAGAUGUCAAAGACACUUU",      "((((.((((...))))))))",      -3.8, 13.3, -14.7],
  ["Qb",  "ACAUGACGGAUUACCGCAUGU",     "(((((.(((....))))))))",     -7.2, 18.4,  -3.6],
  ["Qb",  "UACUUAAUGUAUAUGGACAUAAGUA","((((((.(((......)))))))))", -4.9, 12.3,  -3.5],
  ["Qb",  "UUGCAUGUCCGUGACAGCAA",      ".(((.((((...))))))).",      -6.1, 10.2,  -0.0],
  ["PP7", "AUUCCAGUAUAUAUGGAUACGGAAU","(((((.((((......)))))))))", -6.3, 11.3, -21.3],
  ["PP7", "CAGAGAUUUCAUAUGGGAAACUCUG","(((((.((((.....)))).)))))", -7.8, 15.7,  -2.1],
  ["PP7", "AGGCAUCGCCAAGCGAGCCU",      "((((.((((...))))))))",      -9.4, 10.7,  -1.7],
];

/* --- the four scales ----------------------------------------------------- */
export const SCALES = [
  { key: "cell",  name: "Cell",       si: "≈ 2 µm",  blurb: "One E. coli. The switch decides whether this cell glows." },
  { key: "mrna",  name: "Transcript", si: "≈ 30 nm", blurb: "The mRNA. The operator hairpin sits just after the start codon, so a bound protein blocks the ribosome." },
  { key: "grasp", name: "Grasp",      si: "≈ 5 nm",  blurb: "One coat-protein dimer closing on one hairpin. Two subunits, two contacts." },
  { key: "base",  name: "Base",       si: "≈ 0.6 nm", blurb: "One nucleotide. Its anatomical role is what the model reads — not its index." },
];

/* --- the honest headline ------------------------------------------------- */
/* Written so that nothing here needs a footnote to survive a hostile read.    */
/* The headline and every lift below come from the SAME arm — the 9-feature
   WT-frame fold model — because that is the arm the controls are matched to.
   The 13-feature arm is a separate, smaller result and is quoted separately. */
export const HEADLINE = {
  arm: "9 fold features",
  auc: 0.6747,              // mean across the three held-out proteins
  vsSeq: +0.1543,           // 0.6747 - 0.5204
  vsBins: +0.0545,          // 0.6747 - 0.6202
  vsShiftMin: +0.0910,      // against shift +1, the closest shift
  vsShiftMax: +0.1926,      // against shift +3, the furthest (log §1)
  withPairFeatures: 0.6793, // the 13-feature arm, mean
  pairLift: +0.0045,        // log §1, '+ pair_broken & pair_retained' vs REAL
  scopePct: Math.round((META.rowsSameLength / META.rowsUsable) * 100),
  scopeOf: "usable rows",
};
