/* ===========================================================================
   model.js — the REAL fitted model, running in your browser.

   Everything here is a line-for-line port of bin/unified_benchmark.py, and the
   weights in model.json come out of bin/export_model.py, which reproduces the
   AUCs in results/unified_benchmark.log section 1 exactly:

       held out Qb   0.5938      held out MS2  0.7518      held out PP7  0.6785

   Each stored model was fitted on the OTHER TWO proteins and never saw the one
   it is keyed under. So when the page scores MS2 with the "MS2" model, it is
   the real zero-shot result, not a re-description of training data.

   Two things live here that the hand-built demo scorer in engine.js cannot do:
     · score any hairpin at all, including one that belongs to no real protein
     · say which proteins the model in use was actually trained on
   =========================================================================== */

export const REGIONS = ["loop", "ustem5", "ustem3", "bulge", "lstem5", "lstem3", "flank"];

let MODEL = null;

export async function loadModel(url = "./lab/model.json") {
  if (MODEL) return MODEL;
  const r = await fetch(url);
  if (!r.ok) throw new Error("model.json " + r.status);
  MODEL = await r.json();
  return MODEL;
}

export function modelFor(key) {
  if (!MODEL) return null;
  return MODEL.models[key] || MODEL.models.ALL || null;
}

/* --- the 7-region anatomy, ported exactly from parse_hairpin() ------------ */
/* Returns {role: [...]} where each entry is one of REGIONS, or null if the
   structure is not a simple hairpin the coordinates can describe.            */
export function anatomy7(db) {
  const stack = [], pair = {};
  for (let i = 0; i < db.length; i++) {
    const c = db[i];
    if (c === "(") stack.push(i);
    else if (c === ")") {
      if (!stack.length) return null;
      const j = stack.pop();
      pair[j] = i; pair[i] = j;
    }
  }
  if (stack.length || !Object.keys(pair).length) return null;

  let best = null;
  for (const k in pair) {
    const i = +k, j = pair[k];
    if (i >= j) continue;
    let allDot = true;
    for (let m = i + 1; m < j; m++) if (db[m] !== ".") { allDot = false; break; }
    if (allDot && (best === null || j - i < best[0])) best = [j - i, i, j];
  }
  if (!best) return null;

  const [, i, j] = best;
  const role = new Array(db.length).fill(null);
  for (let k = i + 1; k < j; k++) role[k] = "loop";
  role[i] = "ustem5"; role[j] = "ustem3";
  let a = i, b = j;
  while (a - 1 >= 0 && b + 1 < db.length && pair[a - 1] === b + 1) {
    a--; b++; role[a] = "ustem5"; role[b] = "ustem3";
  }
  let x = a - 1, y = b + 1;
  while (x >= 0 && y < db.length) {
    if (pair[x] === y) break;
    let moved = false;
    if (db[x] === ".") { role[x] = "bulge"; x--; moved = true; }
    if (y < db.length && db[y] === ".") { role[y] = "bulge"; y++; moved = true; }
    if (!moved) break;
  }
  while (x >= 0 && y < db.length && pair[x] === y) {
    role[x] = "lstem5"; role[y] = "lstem3"; x--; y++;
  }
  for (let k = 0; k < db.length; k++) if (!role[k]) role[k] = "flank";
  return { role, pair };
}

/* --- the 9 features, ported exactly from feat_wt_region_counts() ---------- */
export function features9(seq, wtSeq, wtRole) {
  if (seq.length !== wtSeq.length) return null;     // this model is same-length only
  const cnt = {};
  let n = 0;
  for (let i = 0; i < wtSeq.length; i++) {
    if (seq[i] !== wtSeq[i]) { n++; const r = wtRole[i]; cnt[r] = (cnt[r] || 0) + 1; }
  }
  const v = REGIONS.map((rg) => Math.min(cnt[rg] || 0, 4));
  v.push(Math.min(n, 9));
  v.push((cnt["loop"] || 0) > 0 ? 1.0 : 0.0);
  return v;
}

/* --- prediction, ported exactly from pred_lr() ---------------------------- */
export function predict(v, m) {
  if (!v || !m) return null;
  let z = m.w[m.w.length - 1];
  for (let i = 0; i < v.length; i++) z += m.w[i] * ((v[i] - m.mu[i]) / m.sd[i]);
  z = Math.max(-25, Math.min(25, z));
  return 1 / (1 + Math.exp(-z));
}

/** Score a variant against a reference hairpin with the real fitted model.
 *  `key` picks which fit: a protein name gives the model that never saw it. */
export function scoreReal(seq, wtSeq, wtDb, key) {
  const m = modelFor(key);
  if (!m) return { p: null, reason: "no-model", outsideTraining: [] };
  const an = anatomy7(wtDb);
  if (!an) return { p: null, reason: "reference-not-a-hairpin", outsideTraining: [] };
  if (seq.length !== wtSeq.length) {
    /* The 9-feature model indexes a variant against a reference of the SAME
       length. A length-changing variant has no position-for-position
       correspondence to index, so the model cannot score it at all - this is
       the documented scope boundary, not a glitch. */
    return {
      p: null,
      reason: "length",
      delta: seq.length - wtSeq.length,
      outsideTraining: [],
      trainedOn: m.trained_on,
      auc: m.auc_on_heldout,
    };
  }
  const v = features9(seq, wtSeq, an.role);
  if (!v) return { p: null, reason: "unscorable", outsideTraining: [] };

  /* A feature that never varied in training has sd 1e-9. On the three real
     operators that is `flank`: no mutation in this screen ever lands outside
     the hairpin, so the model has no basis at all for scoring one. On a rolled
     hairpin it can happen, and standardising divides by 1e-9 - a feature value
     of order 1e9 entering the model. In these three fits L2 has driven that
     coefficient to exactly zero, so the product is zero and the answer happens
     to survive; but an answer that holds only because one weight came out at
     zero is not an answer, and nothing guarantees that zero on a refit. So we
     decline explicitly and say the variant is outside what was fitted.       */
  const unseen = [];
  for (let i = 0; i < v.length; i++) {
    if (m.sd[i] < 1e-6 && Math.abs(v[i] - m.mu[i]) > 1e-9) unseen.push(REGIONS[i] || ["nmut", "loop_hit"][i - 7]);
  }

  return {
    p: unseen.length ? null : predict(v, m),
    features: v,
    trainedOn: m.trained_on,
    auc: m.auc_on_heldout,
    threshold: m.threshold,
    at: m.heldout_at_threshold,
    outsideTraining: unseen,
  };
}

/* ======================================================================= */
/*  A hairpin nobody has ever measured                                     */
/* ======================================================================= */

const PAIRS = [["G", "C"], ["C", "G"], ["A", "U"], ["U", "A"], ["G", "U"], ["U", "G"]];
const BASES = ["A", "C", "G", "U"];
const pick = (a, rnd) => a[Math.floor(rnd() * a.length)];

/* a small deterministic PRNG, so a rolled hairpin can be shared by its seed */
export function rng(seed) {
  let s = seed >>> 0 || 1;
  return () => {
    s ^= s << 13; s >>>= 0;
    s ^= s >> 17;
    s ^= s << 5;  s >>>= 0;
    return s / 4294967296;
  };
}

/** Roll a stem-loop that the anatomy can describe: an upper stem, an optional
 *  single bulge, a lower stem, and a loop. Returns null if the roll did not
 *  produce a clean hairpin, so the caller just rolls again. */
export function randomHairpin(seed) {
  const rnd = rng(seed);
  const loopN = 3 + Math.floor(rnd() * 5);        // 3..7
  const upN = 2 + Math.floor(rnd() * 3);          // 2..4 pairs
  const lowN = 3 + Math.floor(rnd() * 3);         // 3..5 pairs
  const bulge = rnd() < 0.7 ? 1 : 0;              // most real operators have one

  const up = Array.from({ length: upN }, () => pick(PAIRS, rnd));
  const low = Array.from({ length: lowN }, () => pick(PAIRS, rnd));
  const loop = Array.from({ length: loopN }, () => pick(BASES, rnd));
  const bulgeBase = pick(BASES, rnd);

  // 5' side: lower stem (outside in), bulge, upper stem, loop, then 3' mirror
  const five = [...low.map((p) => p[0]), ...(bulge ? [bulgeBase] : []), ...up.map((p) => p[0])];
  const three = [...up.map((p) => p[1]).reverse(), ...low.map((p) => p[1]).reverse()];
  const seq = [...five, ...loop, ...three].join("");

  const db =
    "(".repeat(lowN) + ".".repeat(bulge) + "(".repeat(upN) +
    ".".repeat(loopN) +
    ")".repeat(upN) + ")".repeat(lowN);

  if (db.length !== seq.length) return null;
  const an = anatomy7(db);
  if (!an) return null;
  if (seq.length < 12 || seq.length > 32) return null;

  // a rough stacking energy, only so the page has something to show; it is an
  // estimate and the page says so
  let e = 0;
  for (const p of [...up, ...low]) e -= { GC: 3.0, CG: 3.0, AU: 1.6, UA: 1.6, GU: 1.1, UG: 1.1 }[p.join("")];
  const mfe = Math.round(Math.max(-14, Math.min(-0.5, e * 0.55 + 2.2 + loopN * 0.25)) * 10) / 10;

  return { seq, db, mfe, loopN, upN, lowN, bulge, seed };
}

/** Roll until a clean hairpin comes out. */
export function rollHairpin(seed) {
  let s = (seed >>> 0) || ((Math.random() * 4294967295) >>> 0);
  for (let i = 0; i < 60; i++) {
    const h = randomHairpin(s);
    if (h) return h;
    s = (s * 1664525 + 1013904223) >>> 0;
  }
  return null;
}
