/* ===========================================================================
   engine.js — the grasp simulator, shared by every version of the site.

   Three things live here and nowhere else:
     1. RNA   — an in-browser hairpin folder and an anatomical parser that
                turns a dot-bracket into named parts (loop / bulge / upper
                stem / lower stem). This is the object frame.
     2. GRIP  — the object-frame grasp scorer. Same features as the paper
                model; the weights are hand-set so the demo behaves like the
                fitted model. It is a DEMONSTRATION, labelled as one on the
                page. The published AUCs come from results/, never from here.
     3. LENS  — a single camera over one canvas that moves continuously from
                a whole cell down to a single nucleotide, with the grasp
                animating on a timeline underneath.

   Performance contract, because this runs on a projector at a hackathon:
     · device pixel ratio capped at 2, backing store resized to the real box
     · no shadowBlur in the frame loop — glows are pre-rendered sprites
     · the loop stops when the canvas is off screen or the tab is hidden
     · prefers-reduced-motion draws exactly one still frame
   =========================================================================== */

import { WT, PROTS, TACTILE } from "./data.js";

/* ------------------------------------------------------------------ RNA -- */

const PAIR_E = { GC: -3.0, CG: -3.0, AU: -1.6, UA: -1.6, GU: -1.1, UG: -1.1 };
export const NEXT_BASE = { A: "C", C: "G", G: "U", U: "A" };
const canPair = (a, b) => PAIR_E[a + b] !== undefined;

/** Nussinov fold with stacking weights. Returns a dot-bracket and an MFE
 *  ESTIMATE in kcal/mol. It is not ViennaRNA; the page says so. Wild types
 *  short-circuit to their real published folds. */
export function foldRNA(seq) {
  for (const k of PROTS) if (seq === WT[k].seq) return { db: WT[k].db, mfe: WT[k].mfe, exact: true };
  const n = seq.length;
  if (n < 6) return { db: ".".repeat(n), mfe: -0.5, exact: false };
  const dp = Array.from({ length: n }, () => new Float64Array(n));
  const bt = Array.from({ length: n }, () => new Int16Array(n).fill(-1));
  for (let len = 5; len <= n; len++) {
    for (let i = 0; i + len - 1 < n; i++) {
      const j = i + len - 1;
      let best = dp[i + 1][j], choice = -1;
      if (dp[i][j - 1] > best) { best = dp[i][j - 1]; choice = -2; }
      if (canPair(seq[i], seq[j])) {
        const sc = dp[i + 1][j - 1] + Math.abs(PAIR_E[seq[i] + seq[j]]);
        if (sc > best) { best = sc; choice = -3; }
      }
      for (let k = i + 1; k < j; k++) {
        const sc = dp[i][k] + dp[k + 1][j];
        if (sc > best) { best = sc; choice = k; }
      }
      dp[i][j] = best; bt[i][j] = choice;
    }
  }
  const db = new Array(n).fill(".");
  (function trace(i, j) {
    while (i < j) {
      const c = bt[i][j];
      if (c === -1) { i = i + 1; }
      else if (c === -2) { j = j - 1; }
      else if (c === -3) { db[i] = "("; db[j] = ")"; i++; j--; }
      else { trace(i, c); i = c + 1; }
    }
  })(0, n - 1);
  const est = Math.max(-14, Math.min(-0.5, -(dp[0][n - 1] * 0.48 - 2.2)));
  return { db: db.join(""), mfe: Math.round(est * 10) / 10, exact: false };
}

/** Turn a dot-bracket into anatomy. This IS the object frame: every base gets
 *  a part name, so "the second base of the loop" means the same place on a
 *  19-mer and a 25-mer. */
export function parseHairpin(db) {
  const st = [], pair = {};
  let balanced = true;
  for (let i = 0; i < db.length; i++) {
    const c = db[i];
    if (c === "(") st.push(i);
    else if (c === ")") {
      if (!st.length) { balanced = false; break; }
      const j = st.pop(); pair[j] = i; pair[i] = j;
    } else if (c !== ".") balanced = false;   // pseudoknot brackets are not handled
  }
  if (st.length) balanced = false;
  const spans = [];
  for (const k in pair) {
    const i = +k, j = pair[k];
    if (i < j) {
      let allDot = true;
      for (let m = i + 1; m < j; m++) if (db[m] !== ".") { allDot = false; break; }
      if (allDot) spans.push([j - i, i, j]);
    }
  }
  const roles = new Array(db.length).fill("lstem");
  const nHairpins = spans.length;
  if (!spans.length) {
    const c = Math.floor(db.length / 2);
    return { roles, pair, li: c - 2, lj: c + 2, loop: 4, up: 0, bulge: 0, low: 0, ok: false, nHairpins: 0, balanced };
  }
  spans.sort((a, b) => a[0] - b[0]);
  const [, i, j] = spans[0];
  for (let k = i + 1; k < j; k++) roles[k] = "loop";
  let a = i, b = j, up = 1;
  roles[a] = "ustem"; roles[b] = "ustem";
  while (a - 1 >= 0 && b + 1 < db.length && pair[a - 1] === b + 1) { a--; b++; roles[a] = "ustem"; roles[b] = "ustem"; up++; }
  let x = a - 1, y = b + 1, bulge = 0;
  while (x >= 0 && y < db.length) {
    if (pair[x] === y) break;
    let moved = false;
    if (db[x] === ".") { roles[x] = "bulge"; x--; bulge++; moved = true; }
    if (y < db.length && db[y] === ".") { roles[y] = "bulge"; y++; bulge++; moved = true; }
    if (!moved) break;
  }
  let low = 0;
  while (x >= 0 && y < db.length && pair[x] === y) { roles[x] = "lstem"; roles[y] = "lstem"; low++; x--; y++; }
  return { roles, pair, li: i, lj: j, loop: j - i - 1, up, bulge, low, ok: balanced, nHairpins, balanced };
}

export const WT_PARSED = Object.fromEntries(PROTS.map((p) => [p, parseHairpin(WT[p].db)]));

/** Register a reference hairpin under a key the scene can then select. Used
 *  for a rolled hairpin that belongs to no measured protein. */
export function setReference(key, seq, db, mfe, label) {
  WT[key] = { seq, db, mfe, len: seq.length, label: label || key, synthetic: true };
  WT_PARSED[key] = parseHairpin(db);
}

/* ----------------------------------------------------------------- GRIP -- */

export const MFE_BAND = [-10.0, -4.0];

/** Object-frame grasp score. Demonstration weights, not fitted coefficients. */
export function scoreGrasp(seq, db, mfe, prot) {
  const wt = WT[prot], wp = WT_PARSED[prot];
  const p = parseHairpin(db);
  const sameLen = seq.length === wt.seq.length;
  let mLoop = 0, mBulge = 0, broken = 0, retained = 0, mLow = 0, nmut = 0;
  if (sameLen) {
    for (let i = 0; i < seq.length; i++) {
      if (seq[i] !== wt.seq[i]) {
        nmut++;
        const r = wp.roles[i];
        if (r === "loop") mLoop++;
        else if (r === "bulge") mBulge++;
        else if (r === "lstem") mLow++;
      }
    }
    const seen = new Set();
    for (const k in wp.pair) {
      const i = +k, j = wp.pair[k];
      if (i < j && !seen.has(i + "," + j)) {
        seen.add(i + "," + j);
        if (wp.roles[i] === "ustem") {
          const still = p.pair[i] === j;
          const mut = seq[i] !== wt.seq[i] || seq[j] !== wt.seq[j];
          if (!still) broken++;
          else if (mut) retained++;
        }
      }
    }
  } else {
    const l1 = seq.slice(p.li + 1, p.lj), l2 = wt.seq.slice(wp.li + 1, wp.lj);
    const m = Math.min(l1.length, l2.length);
    let diff = Math.abs(l1.length - l2.length);
    for (let k = 0; k < m; k++) if (l1[k] !== l2[k]) diff++;
    mLoop = diff;
    mBulge = Math.abs(p.bulge - wp.bulge);
    broken = Math.abs(p.up - wp.up);
    nmut = Math.abs(seq.length - wt.seq.length) + diff;
  }
  const z = 2.65 - 1.25 * mLoop - 0.95 * mBulge - 0.85 * broken + 0.15 * retained - 0.12 * nmut;
  const prob = 1 / (1 + Math.exp(-z));
  const inBand = mfe >= MFE_BAND[0] && mfe <= MFE_BAND[1];
  const gate = !inBand ? (mfe > MFE_BAND[1] ? "unstable" : "overstable") : "pass";
  const grip = prob >= 0.55 ? "lock" : "slip";
  return { prob, inBand, gate, grip, mLoop, mBulge, broken, retained, mLow, nmut, sameLen, parsed: p };
}

/* ----------------------------------------------------------------- LENS -- */

const clamp = (v, a, b) => (v < a ? a : v > b ? b : v);
const lerp = (a, b, t) => a + (b - a) * t;
const smooth = (e0, e1, x) => { const t = clamp((x - e0) / (e1 - e0), 0, 1); return t * t * (3 - 2 * t); };
const easeOut = (t) => 1 - Math.pow(1 - t, 3);

/* Camera stops given as the world extent each one must FIT, so the framing is
   right on a 1440px desktop and on a 354px phone without separate tuning.
   Cell to base is about 350x on any canvas. */
const FITS = [
  { key: "cell",  w: 46000, h: 18000, cy: 500 },
  { key: "mrna",  w: 4400,  h: 1700,  cy: 120 },
  { key: "grasp", w: 720,   h: 470,   cy: null },  // null -> centre of the scene
  { key: "base",  w: 205,   h: 150,   cy: null },  // -> the focused base
];
export const ZOOM_STOPS = FITS.map((s) => s.key);

/** zoom t in [0,1] -> camera. t splits evenly across the four stops, so the
 *  slider feels linear while the scale moves logarithmically. */
function cameraAt(t, W, H, sceneCy, focus) {
  const n = FITS.length - 1;
  const u = clamp(t, 0, 1) * n;
  const i = Math.min(n - 1, Math.floor(u));
  const f = u - i;
  const sc = (k) => Math.min(W / FITS[k].w, H / FITS[k].h);
  const cyOf = (k) => (FITS[k].cy !== null ? FITS[k].cy : k === 3 && focus ? focus.y : sceneCy);
  const cxOf = (k) => (k === 3 && focus ? focus.x : 0);
  return {
    scale: Math.exp(lerp(Math.log(sc(i)), Math.log(sc(i + 1)), f)),
    cx: lerp(cxOf(i), cxOf(i + 1), f),
    cy: lerp(cyOf(i), cyOf(i + 1), f),
    graspScale: sc(2),
    ratio: sc(3) / sc(0),
    idx: i, f,
  };
}

/* pre-rendered radial glow, so the frame loop never touches shadowBlur */
const glowCache = new Map();
function glowSprite(color, r) {
  const key = color + "|" + r;
  let c = glowCache.get(key);
  if (c) return c;
  c = document.createElement("canvas");
  c.width = c.height = r * 2;
  const g = c.getContext("2d");
  const grad = g.createRadialGradient(r, r, 0, r, r, r);
  grad.addColorStop(0, color);
  grad.addColorStop(0.45, color.replace(/[\d.]+\)$/, "0.30)"));
  grad.addColorStop(1, color.replace(/[\d.]+\)$/, "0)"));
  g.fillStyle = grad;
  g.fillRect(0, 0, r * 2, r * 2);
  glowCache.set(key, c);
  return c;
}

/* --- hairpin geometry in world units ------------------------------------- */
/* One nucleotide is 1 unit across ≈ 0.6 nm, so the whole scene is to scale
   relative to itself: hairpin ~ 300 units, mRNA ~ 6000, cell ~ 34000.        */
/** Lay the hairpin out as a LADDER: paired bases sit on the same rung, an
 *  unpaired base bumps out sideways, the loop arcs over the closing pair.
 *  That is how a hairpin is drawn in every RNA paper, and it keeps the
 *  base-pair rungs horizontal instead of sheared. */
export function layoutHairpin(seq, db, time, jitter) {
  const p = parseHairpin(db);
  const n = seq.length;
  const SX = 44, SY = 32, BUMP = 30;
  const coords = new Array(n).fill(null);

  // the loop arcs above the closing pair, which sits at y = 0
  // no hairpin, or a structure we do not model: draw a plain strand, not anatomy
  if (!p.ok) {
    const nodes = [];
    const step = Math.min(SY, 640 / Math.max(1, n - 1));
    const span = (n - 1) * step;
    for (let k = 0; k < n; k++) {
      const x = -span / 2 + k * step;
      const jx = jitter * Math.sin(time * 2.4 + k * 1.7);
      nodes.push({ i: k, base: seq[k], role: "lstem", x: x + jx, y: 0, bx: x, by: 0 });
    }
    return { nodes, p, cy: 0, height: 0, width: span, nodeR: Math.min(13, step * 0.45) };
  }

  const loopN = Math.max(1, p.lj - p.li - 1);
  const loopR = Math.max(SX * 1.08, loopN * 11);
  for (let k = 0; k < loopN; k++) {
    const ang = Math.PI * (1 - (k + 0.5) / loopN);
    coords[p.li + 1 + k] = { x: Math.cos(ang) * loopR, y: -loopR * 0.18 - Math.sin(ang) * loopR * 0.86 };
  }

  // walk the two strands outward from the closing pair, in step
  let i = p.li, j = p.lj, y = 0, guard = 0;
  while ((i >= 0 || j < n) && guard++ < 400) {
    if (i >= 0 && j < n && p.pair[i] === j) {
      coords[i] = { x: -SX, y }; coords[j] = { x: SX, y };
      i--; j++; y += SY;
      continue;
    }
    const iFree = i >= 0 && p.pair[i] === undefined;
    const jFree = j < n && p.pair[j] === undefined;
    if (iFree || jFree) {
      if (iFree) { coords[i] = { x: -SX - BUMP, y }; i--; }
      if (jFree) { coords[j] = { x: SX + BUMP, y }; j++; }
      y += SY * 0.84;
      continue;
    }
    // paired, but not to each other — stack both and keep going
    if (i >= 0) { coords[i] = { x: -SX, y }; i--; }
    if (j < n) { coords[j] = { x: SX, y }; j++; }
    y += SY;
  }
  for (let k = 0; k < n; k++) if (!coords[k]) coords[k] = { x: 0, y };

  let minY = Infinity, maxY = -Infinity, minX = Infinity, maxX = -Infinity;
  for (const c of coords) { if (c.y < minY) minY = c.y; if (c.y > maxY) maxY = c.y; if (c.x < minX) minX = c.x; if (c.x > maxX) maxX = c.x; }
  const cy = (minY + maxY) / 2;

  const nodes = [];
  for (let k = 0; k < n; k++) {
    const c = coords[k];
    const jx = jitter * Math.sin(time * 2.4 + k * 1.7);
    const jy = jitter * Math.cos(time * 2.1 + k * 2.3);
    nodes.push({ i: k, base: seq[k], role: p.roles[k], x: c.x + jx, y: c.y - cy + jy, bx: c.x, by: c.y - cy });
  }
  return { nodes, p, cy: 0, height: maxY - minY, width: maxX - minX, nodeR: 13 };
}

/* --- two-link inverse kinematics ----------------------------------------- */
function ik2(bx, by, tx, ty, L1, L2, flip) {
  const dx = tx - bx, dy = ty - by;
  let d = Math.hypot(dx, dy);
  d = Math.max(Math.abs(L1 - L2) + 2, Math.min(L1 + L2 - 2, d));
  const a = Math.atan2(dy, dx);
  const cosA = clamp((L1 * L1 + d * d - L2 * L2) / (2 * L1 * d), -1, 1);
  const ang = a + (flip ? -1 : 1) * Math.acos(cosA);
  return { ex: bx + Math.cos(ang) * L1, ey: by + Math.sin(ang) * L1, wx: tx, wy: ty };
}

/* ======================================================================= */
/*  createLab — the whole simulator as one object                          */
/* ======================================================================= */

export function createLab(canvas, theme, opts = {}) {
  const ctx = canvas.getContext("2d", { alpha: true });
  const reduced = window.matchMedia("(prefers-reduced-motion: reduce)").matches;

  const S = {
    prot: opts.prot || "MS2",
    seq: WT[opts.prot || "MS2"].seq,
    db: WT[opts.prot || "MS2"].db,
    mfe: WT[opts.prot || "MS2"].mfe,
    dbSource: "published",   // published | browser | given
    mfeSource: "published",  // published | browser | given | override
    frame: "object",          // "object" | "world"
    form: opts.form || "bot", // "bot" | "arm"
    zoom: 0.667,              // starts at the grasp stop
    zoomTarget: 0.667,
    phase: 0.62,              // 0..1 on the grasp timeline; opens on the verdict
    playing: false,
    focusIdx: null,
    res: null,
    W: 0, H: 0, dpr: 1,
    t: 0, last: 0, running: false, visible: true,
  };

  const realScorer = opts.realScorer || null;   // (seq, db, key) -> {p, trainedOn, auc, outsideTraining}
  const listeners = new Set();
  const emit = () => listeners.forEach((f) => f(S));

  /* ---- sizing: real box, DPR capped at 2, redraw after resize ---- */
  function resize() {
    const r = canvas.getBoundingClientRect();
    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const w = Math.max(320, Math.round(r.width)), h = Math.max(260, Math.round(r.height));
    if (S.W === w && S.H === h && S.dpr === dpr) return;
    S.W = w; S.H = h; S.dpr = dpr;
    canvas.width = Math.round(w * dpr);
    canvas.height = Math.round(h * dpr);
    if (!S.running) draw(0);
  }
  const ro = new ResizeObserver(resize);
  ro.observe(canvas);

  /* draw one still frame whenever the loop is not running (reduced motion,
     offscreen, hidden tab) so the canvas never shows stale state */
  function repaint() { if (!S.running && !destroyed) draw(0); }

  /* ---- scoring ---- */
  function rescore() {
    S.res = scoreGrasp(S.seq, S.db, S.mfe, S.prot);
    S.real = realScorer ? realScorer(S.seq, S.db, S.prot) : null;

    /* If the fitted model is available it, not the demonstration weights,
       decides whether the grasp holds. Its output is calibrated to the
       screen's base rate, and AUC is a ranking metric, so an absolute 0.5
       would be meaningless: we compare the variant against this reference's
       OWN wild-type score instead. */
    const ref = WT[S.prot];
    S.outOfScope = null;
    if (S.real && S.real.p === null && S.real.reason === "length") {
      const d = S.real.delta;
      S.outOfScope = (d > 0 ? d + " base" + (d > 1 ? "s" : "") + " longer" : (-d) + " base" + (-d > 1 ? "s" : "") + " shorter")
        + " than this reference \u2014 the model indexes position by position, so it cannot score a length change";
    }
    if (S.real && S.real.p !== null && ref) {
      const base = realScorer(ref.seq, ref.db, S.prot);
      S.realBase = base && base.p !== null ? base.p : null;
      S.realRatio = S.realBase ? S.real.p / S.realBase : null;
      /* The verdict uses the operating point that bin/export_model.py chose on
         the TRAINING proteins only - never on the held-out one's labels. */
      S.threshold = S.real.threshold;
      S.res.grip = S.real.p >= S.real.threshold ? "lock" : "slip";
      S.res.prob = S.real.p;
      S.res.source = "fitted";
    } else {
      S.realBase = null; S.realRatio = null; S.res.source = "demo";
    }
    S.all = PROTS.map((p) => ({ p, s: scoreGrasp(S.seq, S.db, S.mfe, p).prob }));
    S.best = S.all.slice().sort((a, b) => b.s - a.s)[0].p;
  }
  rescore();

  /* ---- timeline: approach → contact → verdict → downstream ---- */
  function stage(ph) {
    if (ph < 0.3) return "approach";
    if (ph < 0.48) return "contact";
    if (ph < 0.72) return "verdict";
    return "downstream";
  }

  /* =================== drawing =================== */

  function worldToScreen(cam) {
    const k = cam.scale * S.dpr;
    ctx.setTransform(k, 0, 0, k, (S.W / 2 - cam.cx * cam.scale) * S.dpr, (S.H / 2 - cam.cy * cam.scale) * S.dpr);
  }

  function roleColor(role) {
    if (S.frame === "world") return theme.inert;
    return theme.role[role] || theme.inert;
  }

  /* --- the cell, far out --- */
  function drawCell(a, lit, time, undecided) {
    if (a <= 0.01) return;
    ctx.globalAlpha = a;
    const w = 17000, h = 5600, y = 500;
    ctx.lineWidth = 240;
    ctx.strokeStyle = theme.rule;
    ctx.fillStyle = undecided ? "rgba(140,140,140,0.05)" : lit ? theme.cellLit : theme.cellDim;
    ctx.beginPath();
    ctx.roundRect(-w, y - h, w * 2, h * 2, h);
    ctx.fill(); ctx.stroke();
    // ribosomes drifting inside
    for (let i = 0; i < 26; i++) {
      const px = Math.sin(i * 12.9898) * w * 0.86 + Math.sin(time * 0.3 + i) * 220;
      const py = y + Math.cos(i * 78.233) * h * 0.72 + Math.cos(time * 0.26 + i) * 180;
      ctx.fillStyle = theme.inert;
      ctx.globalAlpha = a * 0.5;
      ctx.beginPath(); ctx.arc(px, py, 230, 0, 6.2832); ctx.fill();
    }
    ctx.globalAlpha = a;
    ctx.fillStyle = theme.ink;
    ctx.font = "700 1500px " + theme.fontUI;
    ctx.textAlign = "center"; ctx.textBaseline = "middle";
    ctx.globalAlpha = a * 0.9;
    ctx.fillText(undecided ? "mCherry — no call" : lit ? "mCherry BRIGHT" : "mCherry DIM", 0, y + h + 2600);
    ctx.globalAlpha = a * 0.55;
    ctx.font = "500 1050px " + theme.fontUI;
    ctx.fillText(undecided ? "the gate abstained — nothing was attempted"
      : lit ? "gene translated — switch open" : "gene blocked — switch closed", 0, y + h + 4200);
    ctx.globalAlpha = 1;
  }

  /* --- the transcript, mid range --- */
  function drawTranscript(a, ph, locked, time, footY, abstain) {
    if (a <= 0.01) return;
    ctx.globalAlpha = a;
    const y = footY + 26;          // the strand runs through the foot of this hairpin
    ctx.lineCap = "butt";
    ctx.lineWidth = 26;
    ctx.strokeStyle = theme.rung;
    ctx.beginPath(); ctx.moveTo(-1900, y); ctx.lineTo(-62, y); ctx.moveTo(62, y); ctx.lineTo(1900, y); ctx.stroke();
    ctx.fillStyle = theme.ink2;
    ctx.font = "600 110px " + theme.fontUI;
    ctx.textAlign = "left"; ctx.textBaseline = "middle";
    ctx.fillText("5\u2032", -2010, y);
    ctx.textAlign = "right";
    ctx.fillText("3\u2032", 2010, y);

    // start codon, immediately UPSTREAM of the hairpin: in this assay the
    // operator sits two bases after the AUG, so the ribosome reaches the codon
    // first and meets the hairpin just after it.
    ctx.textAlign = "center";
    ctx.fillStyle = theme.accent;
    ctx.fillRect(-690, y - 52, 360, 104);
    ctx.fillStyle = theme.onAccent;
    ctx.font = "700 120px " + theme.fontUI;
    ctx.fillText("AUG", -510, y + 3);
    ctx.globalAlpha = a * 0.75;
    ctx.fillStyle = theme.ink2;
    ctx.font = "500 76px " + theme.fontUI;
    // the stalled ribosome covers the codon, so the label stands off with a leader
    ctx.strokeStyle = theme.ink2; ctx.lineWidth = 9;
    ctx.beginPath();
    ctx.moveTo(-620, y + 70); ctx.lineTo(-900, y + 290); ctx.lineTo(-1500, y + 290);
    ctx.stroke();
    ctx.textAlign = "right";
    ctx.fillText("AUG start codon", -1540, y + 290);
    ctx.textAlign = "center";
    ctx.fillText("5\u2032 UTR", -1560, y - 125);
    ctx.fillText("coding sequence", 1150, y - 125);
    ctx.globalAlpha = a;

    // the ribosome runs in, then stalls at the hairpin or rolls straight over it
    const travel = easeOut(clamp((ph - 0.12) / 0.5, 0, 1));
    // abstained: never engages. locked: stalls just short of the start codon.
    const endX = abstain ? -1620 : locked ? -420 : 1500;   // stalls on the AUG, blocked by the hairpin after it
    const rx = lerp(-2100, endX, travel) +
               (locked && ph > 0.66 ? Math.sin(time * 9) * 34 : 0);
    const blocked = locked && ph > 0.66;
    ctx.fillStyle = blocked ? theme.bad : theme.ink2;
    ctx.globalAlpha = a * 0.92;
    ctx.beginPath(); ctx.ellipse(rx, y - 112, 285, 205, 0, 0, 6.2832); ctx.fill();
    ctx.beginPath(); ctx.ellipse(rx, y + 125, 235, 150, 0, 0, 6.2832); ctx.fill();
    ctx.fillStyle = theme.bg;
    ctx.font = "700 92px " + theme.fontUI;
    ctx.fillText("50S", rx, y - 112);
    ctx.fillText("30S", rx, y + 125);
    ctx.fillStyle = blocked ? theme.bad : abstain ? theme.warn : theme.ink2;
    ctx.font = "700 86px " + theme.fontUI;
    ctx.fillText(abstain ? "no call" : blocked ? "STALLED" : "ribosome", rx - 170, y - 470);
    ctx.globalAlpha = 1;
  }

  /* --- the hairpin --- */
  function drawHairpin(L, a, scale) {
    ctx.globalAlpha = a;
    const { nodes, p } = L;
    const NR = L.nodeR || 13;
    // base-pair rungs — only for a structure we actually model
    ctx.lineWidth = 3.2;
    for (const k in (p.ok ? p.pair : {})) {
      const i = +k, j = p.pair[k];
      if (i < j && nodes[i] && nodes[j]) {
        ctx.strokeStyle = p.roles[i] === "ustem" ? theme.role.ustem : theme.rung;
        ctx.globalAlpha = a * (p.roles[i] === "ustem" ? 0.8 : 0.6);
        ctx.beginPath(); ctx.moveTo(nodes[i].x, nodes[i].y); ctx.lineTo(nodes[j].x, nodes[j].y); ctx.stroke();
      }
    }
    // backbone
    ctx.globalAlpha = a * 0.55;
    ctx.strokeStyle = theme.ink2; ctx.lineWidth = 4.5; ctx.lineJoin = "round";
    ctx.beginPath();
    nodes.forEach((n, i) => (i ? ctx.lineTo(n.x, n.y) : ctx.moveTo(n.x, n.y)));
    ctx.stroke();
    // 5' and 3' ends, so the workpiece is unmistakably a strand
    if (scale > 0.45 && nodes.length > 1) {
      ctx.globalAlpha = a * 0.8;
      ctx.fillStyle = theme.ink2;
      ctx.font = "600 13px " + theme.fontUI;
      ctx.textAlign = "center"; ctx.textBaseline = "middle";
      const f = nodes[0], l = nodes[nodes.length - 1];
      ctx.fillText("5\u2032", f.x - 26, f.y + 16);
      ctx.fillText("3\u2032", l.x + 26, l.y + 16);
    }
    // nucleotides
    const wtSeq = WT[S.prot].seq;
    const showLetters = scale > 0.42;
    ctx.textAlign = "center"; ctx.textBaseline = "middle";
    for (const n of nodes) {
      const mut = S.seq.length === wtSeq.length && n.base !== wtSeq[n.i];
      const col = mut ? theme.mut : roleColor(n.role);
      ctx.globalAlpha = a;
      if (S.frame === "object" && (n.role === "loop" || n.role === "bulge") && scale > 0.3) {
        const g = glowSprite(theme.glowOf(col), 64);
        ctx.globalAlpha = a * 0.55;
        ctx.drawImage(g, n.x - 30, n.y - 30, 60, 60);
        ctx.globalAlpha = a;
      }
      ctx.fillStyle = theme.nodeFill;
      ctx.strokeStyle = col;
      ctx.lineWidth = mut ? 3.6 : 2.6;
      ctx.beginPath(); ctx.arc(n.x, n.y, NR, 0, 6.2832); ctx.fill(); ctx.stroke();
      if (showLetters && NR > 8) {
        ctx.fillStyle = mut ? theme.mut : theme.ink;
        ctx.font = `700 ${Math.round(NR * 1.08)}px ` + theme.fontMono;
        ctx.fillText(n.base, n.x, n.y + 0.5);
      }
      if (S.frame === "world" && scale > 0.6) {
        ctx.fillStyle = theme.ink2;
        ctx.font = "600 10px " + theme.fontMono;
        ctx.fillText("#" + (n.i + 1), n.x + (n.x < 0 ? -26 : 26), n.y);
      }
    }
    ctx.globalAlpha = 1;
  }

  /* --- one base, close up --- */
  function drawBaseDetail(L, a, cam) {
    if (a <= 0.01) return;
    let n = S.focusIdx != null ? L.nodes[S.focusIdx] : null;
    if (!n) { const lp = L.nodes.filter((m) => m.role === "loop"); n = lp[Math.floor(lp.length / 2)] || L.nodes[0]; }
    if (!n) return;
    const col = roleColor(n.role);

    // ring and partner link, in world space
    ctx.globalAlpha = a;
    ctx.strokeStyle = col; ctx.lineWidth = 1.6 / cam.scale * 1.4;
    ctx.setLineDash([6 / cam.scale * 1.4, 6 / cam.scale * 1.4]);
    ctx.beginPath(); ctx.arc(n.x, n.y, 26, 0, 6.2832); ctx.stroke();
    ctx.setLineDash([]);
    const partner = L.p.pair[n.i];
    if (partner !== undefined && L.nodes[partner]) {
      const q = L.nodes[partner];
      ctx.strokeStyle = theme.accent; ctx.lineWidth = 2.4 / cam.scale * 1.4;
      ctx.beginPath(); ctx.moveTo(n.x, n.y); ctx.lineTo(q.x, q.y); ctx.stroke();
    }
    ctx.globalAlpha = 1;

    // the caption is screen space, so the type stays readable at any zoom
    const sx = S.W / 2 + (n.x - cam.cx) * cam.scale;
    const sy = S.H / 2 + (n.y - cam.cy) * cam.scale;
    ctx.setTransform(S.dpr, 0, 0, S.dpr, 0, 0);
    const GAP = 42;
    // keep out past the nucleotide as actually drawn on screen, not a fixed radius
    const R = Math.max(30, 13 * cam.scale + 10);
    const bw = Math.min(232, Math.max(150, S.W - 20));
    const compact = S.H < 320;             // a short stage gets the short card
    const bh = compact ? 68 : 104;
    // pick the side with room; fall back to above/below, then to the roomiest
    const roomR = S.W - (sx + R + GAP) - 10, roomL = sx - R - GAP - 10;
    const roomB = S.H - (sy + R + GAP) - 10, roomT = sy - R - GAP - 10;
    let bx, by, anchor;
    if (roomR >= bw)      { bx = sx + R + GAP;      by = clamp(sy - bh / 2, 8, S.H - bh - 8); anchor = [bx, by + bh / 2]; }
    else if (roomL >= bw) { bx = sx - R - GAP - bw; by = clamp(sy - bh / 2, 8, S.H - bh - 8); anchor = [bx + bw, by + bh / 2]; }
    else if (roomB >= bh) { bx = clamp(sx - bw / 2, 8, S.W - bw - 8); by = sy + R + GAP; anchor = [bx + bw / 2, by]; }
    else if (roomT >= bh) { bx = clamp(sx - bw / 2, 8, S.W - bw - 8); by = sy - R - GAP - bh; anchor = [bx + bw / 2, by + bh]; }
    else {
      // nothing fits cleanly: pin to the roomiest corner and keep the base clear
      const below = sy < S.H / 2;
      bx = clamp(sx - bw / 2, 8, Math.max(8, S.W - bw - 8));
      by = clamp(below ? sy + R + 12 : sy - R - 12 - bh, 8, Math.max(8, S.H - bh - 8));
      anchor = [bx + bw / 2, below ? by : by + bh];
    }
    ctx.globalAlpha = a;
    ctx.strokeStyle = col; ctx.lineWidth = 1.2;
    // the leader starts at the edge of the ring, never across the base
    const dx = anchor[0] - sx, dy = anchor[1] - sy, dd = Math.hypot(dx, dy) || 1;
    ctx.beginPath();
    ctx.moveTo(sx + (dx / dd) * R, sy + (dy / dd) * R);
    ctx.lineTo(anchor[0], anchor[1]);
    ctx.stroke();
    ctx.fillStyle = theme.bg; ctx.globalAlpha = a * 0.88;
    ctx.fillRect(bx, by, bw, bh);
    ctx.globalAlpha = a;
    ctx.strokeRect(bx + 0.5, by + 0.5, bw - 1, bh - 1);

    const fact = TACTILE.find((t) => t.role === n.role);
    const inObj = S.frame === "object" && L.p.ok;
    const sameRole = L.nodes.filter((m) => m.role === n.role);
    const ord = sameRole.findIndex((m) => m.i === n.i) + 1;
    ctx.textAlign = "left"; ctx.textBaseline = "top";
    ctx.fillStyle = col;
    ctx.font = "700 14px " + theme.fontUI;
    ctx.fillText(inObj ? ROLE_NAME[n.role] : "Index " + (n.i + 1), bx + 13, by + 12);
    ctx.fillStyle = theme.ink;
    ctx.font = "600 12px " + theme.fontUI;
    ctx.fillText(
      inObj ? `base ${n.base} \u00b7 ${ord} of ${sameRole.length} in this part`
            : `base ${n.base} \u00b7 ${n.i + 1} of ${L.nodes.length} along the strand`,
      bx + 13, by + 33
    );
    ctx.fillStyle = theme.ink2;
    ctx.font = "500 11.5px " + theme.fontUI;
    if (!compact) {
      const l3 = inObj
        ? (fact && fact.lo !== null ? `mutating here: ${fact.lo}% to ${fact.hi > 0 ? "+" : ""}${fact.hi}% binding` : fact ? fact.verdict : "")
        : "the same index is a different part on the next protein";
      wrapText(l3, bx + 13, by + 55, bw - 26, 15);
      if (partner !== undefined && L.nodes[partner]) {
        ctx.fillStyle = theme.accent;
        ctx.font = "600 11.5px " + theme.fontUI;
        ctx.fillText(`pairs with ${L.nodes[partner].base} at ${partner + 1}`, bx + 13, by + bh - 20);
      }
    }
    ctx.globalAlpha = 1;
    worldToScreen(cam);
  }

  function wrapText(text, x, y, maxW, lh) {
    const words = String(text).split(" ");
    let line = "", row = 0;
    for (const w of words) {
      const t = line ? line + " " + w : w;
      if (ctx.measureText(t).width > maxW && line) { ctx.fillText(line, x, y + row * lh); line = w; row++; }
      else line = t;
      if (row > 1) break;
    }
    if (line) ctx.fillText(line, x, y + row * lh);
  }

  /* --- the gripper: a bot, or an industrial arm --- */
  function drawGripper(bx, by, tx, ty, flip, col, close, tint, label, bob) {
    const L1 = 112, L2 = 98;
    const k = ik2(bx, by + (S.form === "bot" ? bob : 0), tx, ty, L1, L2, flip);
    if (S.form === "arm") {
      // plinth, so the arm is visibly bolted to something
      ctx.fillStyle = theme.chassis;
      ctx.beginPath();
      ctx.moveTo(bx - 20, by); ctx.lineTo(bx + 20, by);
      ctx.lineTo(bx + 34, by + 46); ctx.lineTo(bx - 34, by + 46); ctx.closePath();
      ctx.fill();
      ctx.strokeStyle = theme.rule; ctx.lineWidth = 1.4;
      for (let i = -2; i <= 2; i++) {
        ctx.beginPath(); ctx.moveTo(bx + i * 12 - 7, by + 46); ctx.lineTo(bx + i * 12 + 4, by + 10); ctx.stroke();
      }
      ctx.strokeStyle = theme.ink2; ctx.lineWidth = 2.4;
      ctx.beginPath(); ctx.moveTo(bx - 40, by + 46); ctx.lineTo(bx + 40, by + 46); ctx.stroke();
      // turret
      ctx.fillStyle = theme.chassis; ctx.strokeStyle = col; ctx.lineWidth = 2.4;
      ctx.beginPath(); ctx.arc(bx, by, 22, 0, 6.2832); ctx.fill(); ctx.stroke();
      ctx.fillStyle = col; ctx.beginPath(); ctx.arc(bx, by, 8, 0, 6.2832); ctx.fill();
      // links
      ctx.lineCap = "round";
      ctx.strokeStyle = theme.chassis; ctx.lineWidth = 20;
      ctx.beginPath(); ctx.moveTo(bx, by); ctx.lineTo(k.ex, k.ey); ctx.stroke();
      ctx.strokeStyle = col; ctx.lineWidth = 3;
      ctx.beginPath(); ctx.moveTo(bx, by); ctx.lineTo(k.ex, k.ey); ctx.stroke();
      ctx.fillStyle = theme.bg; ctx.strokeStyle = col; ctx.lineWidth = 2.6;
      ctx.beginPath(); ctx.arc(k.ex, k.ey, 12, 0, 6.2832); ctx.fill(); ctx.stroke();
      ctx.strokeStyle = theme.chassis; ctx.lineWidth = 15;
      ctx.beginPath(); ctx.moveTo(k.ex, k.ey); ctx.lineTo(k.wx, k.wy); ctx.stroke();
      ctx.strokeStyle = col; ctx.lineWidth = 2.6;
      ctx.beginPath(); ctx.moveTo(k.ex, k.ey); ctx.lineTo(k.wx, k.wy); ctx.stroke();
      drawClaw(k, col, close);
    } else {
      drawBot(bx, by, k, flip, col, close, tint, bob);
    }
    if (label) pendingLabels.push({ wx: bx, wy: by + (S.form === "bot" ? 78 : 50), label });
  }

  /* Subunit captions are drawn after the world pass, in screen space, so they
     can be clamped inside the canvas instead of sliding off the edge. */
  let pendingLabels = [];
  function flushLabels(cam, alpha) {
    if (!pendingLabels.length) return;
    ctx.setTransform(S.dpr, 0, 0, S.dpr, 0, 0);
    ctx.textBaseline = "top";
    for (const L of pendingLabels) {
      const sx = S.W / 2 + (L.wx - cam.cx) * cam.scale;
      const sy = S.H / 2 + (L.wy - cam.cy) * cam.scale;
      if (sy < -20 || sy > S.H + 20) continue;
      ctx.font = "600 12px " + theme.fontUI;
      const w = Math.max(ctx.measureText(L.label).width, 92);
      const x = clamp(sx, w / 2 + 8, S.W - w / 2 - 8);
      ctx.textAlign = "center";
      ctx.globalAlpha = alpha;
      ctx.fillStyle = theme.ink2;
      ctx.fillText(L.label, x, Math.min(sy, S.H - 30));
      ctx.font = "500 10px " + theme.fontUI;
      ctx.globalAlpha = alpha * 0.7;
      ctx.fillText(S.form === "bot" ? "coat-protein subunit" : "manipulator", x, Math.min(sy, S.H - 30) + 14);
      ctx.globalAlpha = 1;
    }
    pendingLabels = [];
  }

  function drawClaw(k, col, close) {
    const ang = Math.atan2(k.wy - k.ey, k.wx - k.ex);
    ctx.save();
    ctx.translate(k.wx, k.wy); ctx.rotate(ang);
    ctx.fillStyle = theme.bg; ctx.strokeStyle = col; ctx.lineWidth = 2;
    ctx.beginPath(); ctx.arc(0, 0, 8, 0, 6.2832); ctx.fill(); ctx.stroke();
    const spread = lerp(0.62, 0.1, close);
    for (const s of [-1, 1]) {
      ctx.save(); ctx.rotate(s * spread);
      ctx.strokeStyle = col; ctx.lineWidth = 4; ctx.lineCap = "round";
      ctx.beginPath(); ctx.moveTo(5, 0); ctx.lineTo(20, s * 6); ctx.lineTo(31, 0); ctx.stroke();
      ctx.restore();
    }
    ctx.restore();
  }

  /* A globular coat-protein dimer subunit: organic molecular surface,
     internal β-sheet binding-face ribbons, and an articulated manipulator
     extending from the recognition pocket toward the RNA handle. */
  function drawBot(bx, by, k, flip, col, close, tint, bob) {
    const y = by + bob;
    const side = Math.sign(k.wx - bx) || 1;
    const look = Math.atan2(k.wy - y, k.wx - bx);

    // soft ground shadow
    ctx.save();
    ctx.globalAlpha = 0.14;
    ctx.fillStyle = theme.ink;
    ctx.beginPath(); ctx.ellipse(bx, by + 54, 42 - bob * 0.6, 8, 0, 0, 6.2832); ctx.fill();
    ctx.globalAlpha = 1;

    // articulated binding arm extending from subunit pocket
    ctx.lineCap = "round";
    ctx.strokeStyle = theme.chassis; ctx.lineWidth = 14;
    ctx.beginPath(); ctx.moveTo(bx + side * 22, y + 2); ctx.lineTo(k.ex, k.ey); ctx.lineTo(k.wx, k.wy); ctx.stroke();
    ctx.strokeStyle = col; ctx.lineWidth = 3;
    ctx.beginPath(); ctx.moveTo(bx + side * 22, y + 2); ctx.lineTo(k.ex, k.ey); ctx.lineTo(k.wx, k.wy); ctx.stroke();
    ctx.fillStyle = theme.bg; ctx.strokeStyle = col; ctx.lineWidth = 2.4;
    ctx.beginPath(); ctx.arc(k.ex, k.ey, 9, 0, 6.2832); ctx.fill(); ctx.stroke();
    drawClaw(k, col, close);

    // globular protein subunit silhouette (three fused molecular lobes)
    ctx.save();
    ctx.translate(bx, y);
    ctx.fillStyle = tint;
    ctx.strokeStyle = col;
    ctx.lineWidth = 2.8;
    ctx.beginPath();
    ctx.moveTo(-side * 34, -18);
    ctx.bezierCurveTo(-side * 44, -44, side * 12, -48, side * 30, -24);
    ctx.bezierCurveTo(side * 44, -8, side * 42, 22, side * 24, 34);
    ctx.bezierCurveTo(side * 4, 46, -side * 34, 42, -side * 38, 16);
    ctx.bezierCurveTo(-side * 42, 2, -side * 38, -8, -side * 34, -18);
    ctx.closePath();
    ctx.fill();
    ctx.stroke();

    // subtle secondary lobe highlight (α-helix cap on back of subunit)
    ctx.globalAlpha = 0.22;
    ctx.fillStyle = col;
    ctx.beginPath();
    ctx.ellipse(-side * 14, -16, 18, 11, -side * 0.45, 0, 6.2832);
    ctx.fill();
    ctx.globalAlpha = 1;

    // 3 antiparallel β-sheet strands on the RNA-binding face
    ctx.strokeStyle = col;
    ctx.lineWidth = 2.2;
    ctx.lineCap = "round";
    for (let s = -1; s <= 1; s++) {
      const sy = s * 11;
      const sx1 = -side * 12, sx2 = side * 16;
      ctx.beginPath();
      ctx.moveTo(sx1, sy);
      ctx.lineTo(sx2, sy);
      // chevron arrowhead indicating β-strand direction
      const dir = (s % 2 === 0) ? side : -side;
      const tipX = dir === side ? sx2 : sx1;
      ctx.moveTo(tipX - dir * 5, sy - 3.5);
      ctx.lineTo(tipX, sy);
      ctx.lineTo(tipX - dir * 5, sy + 3.5);
      ctx.stroke();
    }

    // binding-pocket cleft glow facing the RNA target
    const px = Math.cos(look) * 26, py = Math.sin(look) * 18;
    const gl = glowSprite(theme.glowOf(col), 42);
    ctx.globalAlpha = 0.55 + close * 0.35;
    ctx.drawImage(gl, px - 18, py - 18, 36, 36);
    ctx.globalAlpha = 1;
    ctx.fillStyle = theme.bg;
    ctx.strokeStyle = col;
    ctx.lineWidth = 2.2;
    ctx.beginPath(); ctx.arc(px, py, 8.5, 0, 6.2832); ctx.fill(); ctx.stroke();
    ctx.fillStyle = col;
    ctx.beginPath(); ctx.arc(px, py, 3.8, 0, 6.2832); ctx.fill();

    ctx.restore();
    ctx.restore();
  }

  /* --- labels that name what grabs what --- */
  function drawCallouts(L, a, locked) {
    if (a <= 0.01) return;
    ctx.globalAlpha = a;
    ctx.font = "600 11px " + theme.fontUI;
    ctx.textBaseline = "middle";
    const bulge = L.nodes.find((n) => n.role === "bulge");
    const loopN = L.nodes.filter((n) => n.role === "loop");
    const apex = loopN[Math.floor(loopN.length / 2)];
    const tag = (x, y, dx, dy, text, col) => {
      ctx.strokeStyle = col; ctx.lineWidth = 1.2; ctx.globalAlpha = a * 0.85;
      ctx.beginPath(); ctx.moveTo(x, y); ctx.lineTo(x + dx, y + dy); ctx.lineTo(x + dx + Math.sign(dx) * 26, y + dy); ctx.stroke();
      ctx.globalAlpha = a;
      ctx.fillStyle = col;
      ctx.textAlign = dx < 0 ? "right" : "left";
      ctx.fillText(text, x + dx + Math.sign(dx) * 32, y + dy);
    };
    if (apex) tag(apex.x + 12, apex.y - 12, 54, -34, "contact patch — loop", theme.role.loop);
    if (bulge) tag(bulge.x - 14, bulge.y, -46, -4, "pinch point — bulge", theme.role.bulge);
    const low = L.nodes.filter((n) => n.role === "lstem").pop();
    if (low) tag(low.x + 14, low.y, 50, 24, "handle shaft — lower stem", theme.inert);
    ctx.globalAlpha = 1;
  }

  /* --- the whole frame --- */
  function draw(dt) {
    const time = S.t;
    const W = S.W, H = S.H;
    ctx.setTransform(S.dpr, 0, 0, S.dpr, 0, 0);
    ctx.clearRect(0, 0, W, H);

    // eased zoom
    S.zoom += (S.zoomTarget - S.zoom) * Math.min(1, dt * 6);
    const res = S.res;
    const L = layoutHairpin(S.seq, S.db, time, res.inBand ? (S.mfe > -5.5 ? 2.2 : 0.9) : S.mfe > -4 ? 7.5 : 0.5);
    let focusNode = S.focusIdx != null ? L.nodes[S.focusIdx] : null;
    if (!focusNode) { const lp = L.nodes.filter((n) => n.role === "loop"); focusNode = lp[Math.floor(lp.length / 2)] || L.nodes[0]; }
    const cam = cameraAt(S.zoom, W, H, 0, focusNode);

    /* LOD is judged relative to the grasp framing, so it behaves the same on
       a phone and on a projector. */
    const g = cam.scale / cam.graspScale;
    const aCell = 1 - smooth(0.022, 0.055, g);
    const aTx = smooth(0.022, 0.05, g) * (1 - smooth(0.34, 0.72, g));
    const aGrasp = smooth(0.035, 0.12, g);
    const aLabel = smooth(0.46, 0.82, g) * (1 - smooth(1.5, 2.4, g));
    const aBase = smooth(1.5, 2.4, g);

    pendingLabels = [];
    const ph = S.phase;
    const st = stage(ph);
    const abstain = !res.inBand || !!S.outOfScope;
    const locked = !abstain && res.grip === "lock" && ph >= 0.48;
    const slipped = !abstain && res.grip === "slip" && ph >= 0.48;

    worldToScreen(cam);

    drawCell(aCell, !locked, time, abstain);
    // locus bracket, visible only while zoomed out, so 350x of zoom reads as one space
    const aLocus = (1 - smooth(0.28, 0.6, g)) * smooth(0.012, 0.028, g);
    if (aLocus > 0.01) {
      const r = 260 + 0.045 * (300 / Math.max(g, 0.012));
      ctx.globalAlpha = aLocus * 0.9;
      ctx.strokeStyle = theme.accent;
      ctx.lineWidth = Math.max(2, r * 0.035);
      const arm = r * 0.42;
      for (const [sx, sy] of [[-1, -1], [1, -1], [-1, 1], [1, 1]]) {
        ctx.beginPath();
        ctx.moveTo(sx * r, sy * r - sy * arm); ctx.lineTo(sx * r, sy * r); ctx.lineTo(sx * r - sx * arm, sy * r);
        ctx.stroke();
      }
      ctx.fillStyle = theme.accent;
      ctx.font = `600 ${Math.round(r * 0.3)}px ` + theme.fontUI;
      ctx.textAlign = "center"; ctx.textBaseline = "bottom";
      ctx.fillText("one switch", 0, -r * 1.22);
      ctx.globalAlpha = 1;
    }
    drawTranscript(aTx, ph, locked, time, L.height / 2, abstain);

    if (aGrasp > 0.01) {
      drawHairpin(L, aGrasp, cam.scale);

      // where the two subunits reach
      const bulge = L.nodes.find((n) => n.role === "bulge") || L.nodes[Math.max(0, L.p.li - 2)];
      const loopN = L.nodes.filter((n) => n.role === "loop");
      const apex = loopN[Math.floor(loopN.length / 2)] || L.nodes[L.p.li];
      const reach = abstain ? clamp(ph * 1.2, 0, 0.34) : easeOut(clamp(ph / 0.46, 0, 1));
      const recoil = slipped ? Math.max(0, 1 - (ph - 0.48) / 0.2) * 0.45 : 0;
      const prog = clamp(reach - recoil, 0.3, 1);
      const restL = { x: -268, y: 92 }, restR = { x: 268, y: -34 };
      const txL = lerp(restL.x, bulge.x - 34, prog), tyL = lerp(restL.y, bulge.y, prog);
      const txR = lerp(restR.x, apex.x + 34, prog), tyR = lerp(restR.y, apex.y - 4, prog);
      const col = abstain ? theme.warn : locked ? theme.good : slipped ? theme.bad : theme.accent;
      const tint = abstain ? theme.chassisWarn : locked ? theme.chassisGood : theme.chassis;
      const close = locked ? 1 : abstain ? 0 : prog * 0.5;
      const bob = reduced ? 0 : Math.sin(time * 1.8) * 2.4;

      ctx.globalAlpha = aGrasp;
      drawGripper(restL.x, restL.y, txL, tyL, -1, col, close, tint, aLabel > 0.3 ? "subunit A" : "", bob);
      drawGripper(restR.x, restR.y, txR, tyR, 1, col, close, tint, aLabel > 0.3 ? "subunit B" : "", -bob);
      ctx.globalAlpha = 1;

      if (locked && aGrasp > 0.5) {
        const r = 24 + Math.sin(time * 3.2) * 4;
        ctx.strokeStyle = theme.good; ctx.lineWidth = 2.2; ctx.globalAlpha = aGrasp * 0.8;
        ctx.beginPath(); ctx.arc(apex.x, apex.y, r, 0, 6.2832); ctx.stroke();
        ctx.beginPath(); ctx.arc(bulge.x, bulge.y, r * 0.85, 0, 6.2832); ctx.stroke();
        ctx.globalAlpha = 1;
      }
      if (slipped && aGrasp > 0.5 && ph < 0.72) {
        ctx.globalAlpha = aGrasp * (1 - (ph - 0.48) / 0.24);
        ctx.strokeStyle = theme.bad; ctx.lineWidth = 2;
        for (let i = 0; i < 8; i++) {
          const a0 = (i / 8) * 6.2832 + time;
          const rr = 26 + ((time * 60 + i * 9) % 30);
          ctx.beginPath();
          ctx.moveTo(apex.x + Math.cos(a0) * rr, apex.y + Math.sin(a0) * rr);
          ctx.lineTo(apex.x + Math.cos(a0) * (rr + 9), apex.y + Math.sin(a0) * (rr + 9));
          ctx.stroke();
        }
        ctx.globalAlpha = 1;
      }
      if (abstain && aGrasp > 0.5) {
        ctx.strokeStyle = theme.warn; ctx.lineWidth = 2; ctx.setLineDash([7, 6]);
        ctx.beginPath(); ctx.arc(0, -20, 185, 0, 6.2832); ctx.stroke();
        ctx.setLineDash([]);
      }
      if (S.frame === "object" && L.p.ok) drawCallouts(L, aLabel, locked);
      drawBaseDetail(L, aBase, cam);
    }

    flushLabels(cam, aLabel);

    // scale bar + stage, in screen space
    ctx.setTransform(S.dpr, 0, 0, S.dpr, 0, 0);
    ctx.globalAlpha = 0.9;
    ctx.fillStyle = theme.ink2;
    ctx.font = "600 10.5px " + theme.fontUI;
    ctx.textAlign = "left"; ctx.textBaseline = "top";
    const names = ["CELL", "TRANSCRIPT", "GRASP", "BASE"];
    const zi = cam.idx + (cam.f > 0.5 ? 1 : 0);
    ctx.fillText(names[Math.min(3, zi)] + "  ·  " + stageLabel(st, abstain, locked, slipped), 14, 12);
    const warn = S.outOfScope ? "LENGTH-CHANGING VARIANT \u2014 OUTSIDE THE MODEL" : foldNote(L.p);
    if (warn) { ctx.fillStyle = theme.warn; ctx.fillText(warn, 14, 28); }
    ctx.globalAlpha = 1;
    S.view = names[Math.min(3, zi)].toLowerCase();
  }

  function foldNote(p) {
    if (!p.balanced) return "STRUCTURE NOT A SIMPLE HAIRPIN \u2014 NOT MODELLED";
    if (!p.ok) return "NO HAIRPIN IN THIS FOLD";
    if (p.nHairpins > 1) return p.nHairpins + " HAIRPINS \u00b7 ONLY THE FIRST IS MODELLED";
    return "";
  }

  function stageLabel(st, abstain, locked, slipped) {
    if (S.outOfScope) return "OUT OF SCOPE \u2014 NOT SCORED";
    if (st === "approach") return "APPROACH";
    if (st === "contact") return abstain ? "GATE: ABSTAIN" : "CONTACT";
    if (abstain) return "ABSTAINED — NOT ATTEMPTED";
    if (locked) return "LOCKED";
    if (slipped) return "SLIPPED";
    return "CONTACT";
  }

  /* =================== loop =================== */
  let rafId = 0;
  function frame(ts) {
    rafId = 0;
    if (!S.running) return;
    const dt = S.last ? Math.min(0.1, (ts - S.last) / 1000) : 0.016;
    S.last = ts;
    S.t += dt;
    if (S.playing) {
      S.phase += dt * 0.42;
      if (S.phase >= 1) { S.phase = 1; S.playing = false; emit(); }
    }
    draw(dt);
    if (S.running && !rafId) rafId = requestAnimationFrame(frame);
  }
  function start() {
    if (S.running || reduced || destroyed) return;
    S.running = true; S.last = 0;
    if (!rafId) rafId = requestAnimationFrame(frame);
  }
  function stop() {
    S.running = false;
    if (rafId) { cancelAnimationFrame(rafId); rafId = 0; }
    if (document.hidden) { clearTimeout(autoplayTimer); autoplayTimer = 0; }
  }

  let playedOnce = false, autoplayTimer = 0, destroyed = false, lastRatio = 0;
  const io = new IntersectionObserver(
    (es) => {
      const vis = es[0].isIntersecting;
      lastRatio = es[0].intersectionRatio;
      S.visible = vis;
      vis && !document.hidden ? start() : stop();
      // play the grasp once, the first time the stage is actually looked at
      if (vis && !playedOnce && !reduced && es[0].intersectionRatio > 0.4) {
        clearTimeout(autoplayTimer);
        autoplayTimer = setTimeout(() => {
          if (destroyed || !S.visible || document.hidden) return;  // try again next time
          playedOnce = true;
          api.run();
        }, 350);
      }
    },
    { rootMargin: "120px", threshold: [0, 0.45] }
  );
  io.observe(canvas);
  const onVis = () => {
    if (document.hidden) { stop(); return; }
    if (S.visible) {
      start();
      const r = canvas.getBoundingClientRect();
      const shown = r.height > 0
        ? Math.max(0, Math.min(r.bottom, innerHeight) - Math.max(r.top, 0)) / r.height
        : 0;
      if (!playedOnce && !reduced && !destroyed && shown > 0.4) {
        clearTimeout(autoplayTimer);
        autoplayTimer = setTimeout(() => {
          if (destroyed || !S.visible || document.hidden) return;
          playedOnce = true;
          api.run();
        }, 350);
      }
    }
  };
  document.addEventListener("visibilitychange", onVis);

  resize();
  draw(0);
  if (reduced) { S.phase = 0.85; draw(0); }

  /* =================== public API =================== */
  const api = {
    state: S,
    on(fn) { listeners.add(fn); return () => listeners.delete(fn); },
    setProtein(p) {
      S.prot = p; S.seq = WT[p].seq; S.db = WT[p].db; S.mfe = WT[p].mfe;
      S.dbSource = "published"; S.mfeSource = "published";
      S.focusIdx = null; rescore(); api.run(); emit(); repaint();
    },
    setSequence(seq, db, mfe) {
      S.seq = seq;
      if (db) { S.db = db; S.mfe = mfe; S.dbSource = "given"; S.mfeSource = "given"; }
      else {
        const f = foldRNA(seq);
        S.db = f.db; S.mfe = f.mfe;
        S.dbSource = f.exact ? "published" : "browser";
        S.mfeSource = f.exact ? "published" : "browser";
      }
      rescore(); api.run(); emit(); repaint();
    },
    mutate(i) {
      const a = S.seq.split("");
      a[i] = NEXT_BASE[a[i]] || "A";
      S.focusIdx = i;              // set the focus BEFORE the repaint
      api.setSequence(a.join(""));
    },
    resetWT() { api.setProtein(S.prot); },
    setMfe(v) { S.mfe = v; S.mfeSource = "override"; rescore(); emit(); repaint(); },
    setFrame(f) { S.frame = f; emit(); repaint(); },
    setForm(f) { S.form = f; emit(); repaint(); },
    setZoom(t) { S.zoomTarget = clamp(t, 0, 1); if (reduced) S.zoom = S.zoomTarget; emit(); repaint(); },
    zoomTo(key) { const i = ZOOM_STOPS.indexOf(key); if (i >= 0) api.setZoom(i / (ZOOM_STOPS.length - 1)); },
    setPhase(p) { S.phase = clamp(p, 0, 1); S.playing = false; emit(); repaint(); },
    focus(i) { S.focusIdx = i; emit(); repaint(); },
    run() {
      if (destroyed) return;
      S.phase = 0; S.playing = !reduced;
      if (reduced) { S.phase = 0.85; repaint(); }
      emit();
    },
    destroy() {
      destroyed = true; stop();
      clearTimeout(autoplayTimer);
      ro.disconnect(); io.disconnect();
      document.removeEventListener("visibilitychange", onVis);
      listeners.clear();
    },
  };
  return api;
}

export const ROLE_NAME = { loop: "Loop apex", bulge: "Bulge", ustem: "Upper stem", lstem: "Lower stem" };
export const ROLE_SUB = {
  loop: "primary contact patch",
  bulge: "pinch / force closure",
  ustem: "structural linkage",
  lstem: "handle shaft — inert",
};

/* --------------------------------------------------------------- figure -- */
/* The one picture the whole argument rests on: three real wild types, drawn
   as strands, with the SAME ordinal position marked on each. It lands on the
   loop of two of them and on the stem of the third. Returned as inline SVG so
   it is crisp at any size and takes its ink from the page. */
export function strandStrip(prot, mark, opts = {}) {
  const wt = WT[prot], p = WT_PARSED[prot];
  const n = wt.seq.length;
  const w = opts.width || 260, h = 46;
  const pitch = w / n, bw = Math.max(2.2, pitch - 1.6);
  const colOf = (r) => ({ loop: "var(--fg-loop)", bulge: "var(--fg-bulge)", ustem: "var(--fg-ustem)", lstem: "var(--fg-inert)" }[r]);
  let rects = "";
  for (let i = 0; i < n; i++) {
    const tall = p.roles[i] === "loop";
    const y = tall ? 8 : 11, hh = tall ? 18 : 12;
    rects += `<rect x="${(i * pitch).toFixed(2)}" y="${y}" width="${bw.toFixed(2)}" height="${hh}" rx="1.2" fill="${colOf(p.roles[i])}" opacity="${p.roles[i] === "lstem" ? 0.55 : 0.95}"/>`;
  }
  const mx = (mark * pitch + bw / 2).toFixed(2);
  const SHORT = { loop: "loop", bulge: "bulge", ustem: "stem", lstem: "stem" };
  const role = SHORT[p.roles[mark]] || "";
  return `<svg viewBox="0 0 ${w} ${h}" width="100%" height="${h}" role="img" preserveAspectRatio="xMidYMid meet"
     aria-label="${prot}, ${n} bases. Counting along the strand, base ${mark + 1} falls in the ${role}.">
  ${rects}
  <line x1="${mx}" y1="3" x2="${mx}" y2="31" stroke="var(--fg-mark)" stroke-width="1.6"/>
  <text x="${mx}" y="42" text-anchor="middle" font-size="9" font-weight="700" fill="var(--fg-mark)">${role}</text>
</svg>`;
}
