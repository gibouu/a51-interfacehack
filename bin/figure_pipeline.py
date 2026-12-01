#!/usr/bin/env python3
"""Emit the pipeline overlay as inline SVG, with counts read from the repo.

The claim the figure makes: judgement and computation are separate lanes.
A language model chooses which question to ask and reads the answer. Every
number comes from a script. bin/verify.py closes the loop by re-deriving
every published figure, so a number cannot drift without failing.

Run: python3 bin/figure_pipeline.py > figure.svg
"""
import os, re, sys, glob

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def counts():
    src = [f for f in glob.glob(os.path.join(ROOT, "src", "*.py"))
           if not f.endswith("__init__.py")]
    binp = sorted(glob.glob(os.path.join(ROOT, "bin", "*.py")))
    lines = 0
    for f in src + binp:
        with open(f, encoding="utf-8") as fh:
            lines += sum(1 for _ in fh)
    with open(os.path.join(ROOT, "bin", "verify.py"), encoding="utf-8") as fh:
        claims = len(re.findall(r"^claim\(", fh.read(), re.M))
    # third-party imports: anything not stdlib and not our own package
    STD = {"collections", "csv", "gzip", "hashlib", "math", "os", "random",
           "sys", "xml", "zipfile", "importlib", "itertools", "glob", "re", "json"}
    third = set()
    for f in src + binp:
        with open(f, encoding="utf-8") as fh:
            for m in re.finditer(r"^(?:import|from)\s+([a-zA-Z_][\w]*)", fh.read(), re.M):
                mod = m.group(1)
                if mod not in STD and mod not in {"src", "RNA"}:
                    third.add(mod)
    return len(src), len(binp), lines, claims, sorted(third)


NSRC, NBIN, LINES, CLAIMS, THIRD = counts()

W, H = 780, 486
P = []
A = P.append

A('<svg class="fig" viewBox="0 0 %d %d" role="img" aria-label="Two lanes. '
  'The upper lane is judgement: a model reads papers, picks the question and '
  'reads the answer, and produces no numbers. The lower lane is computation: '
  '%d modules and %d scripts, %d lines of standard-library Python, which produce '
  'every number. bin/verify.py re-derives all %d published figures and fails if '
  'any drifts.">' % (W, H, NSRC, NBIN, LINES, CLAIMS))

A('<defs><marker id="ar" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" '
  'markerHeight="6" orient="auto-start-reverse">'
  '<path d="M0 0 L10 5 L0 10 z" fill="currentColor"/></marker>'
  '<marker id="arg" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" '
  'markerHeight="6" orient="auto-start-reverse">'
  '<path d="M0 0 L10 5 L0 10 z" fill="var(--glow)"/></marker></defs>')

def box(x, y, w, h, title, sub=None, tone="currentColor", dash=False, fs=11.5):
    A('<rect x="%g" y="%g" width="%g" height="%g" rx="7" fill="none" stroke="%s" '
      'stroke-width="1.5"%s opacity="%s"/>'
      % (x, y, w, h, tone, ' stroke-dasharray="4 3"' if dash else '',
         "0.85" if tone == "currentColor" else "1"))
    ty = y + (h / 2 + 4) if not sub else y + h / 2 - 2
    A('<text x="%g" y="%g" text-anchor="middle" font-size="%g" fill="%s" '
      'font-weight="600">%s</text>' % (x + w / 2, ty, fs, tone, title))
    if sub:
        A('<text x="%g" y="%g" text-anchor="middle" font-size="9.5" fill="var(--muted)">'
          '%s</text>' % (x + w / 2, y + h / 2 + 12, sub))

def arrow(x1, y1, x2, y2, label=None, tone="currentColor", mk="ar", lx=None, ly=None):
    A('<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="%s" stroke-width="1.4" '
      'marker-end="url(#%s)" opacity="0.75"/>' % (x1, y1, x2, y2, tone, mk))
    if label:
        A('<text x="%g" y="%g" text-anchor="middle" font-size="9.5" fill="var(--muted)">'
          '%s</text>' % (lx if lx is not None else (x1 + x2) / 2,
                         ly if ly is not None else (y1 + y2) / 2 - 5, label))

def lane(y, h, title, note, tone):
    A('<rect x="12" y="%g" width="%g" height="%g" rx="10" fill="%s" opacity="0.05"/>'
      % (y, W - 24, h, tone))
    A('<text x="24" y="%g" font-size="9.5" letter-spacing="1.6" fill="%s" '
      'font-weight="700">%s</text>' % (y + 17, tone, title))
    A('<text x="24" y="%g" font-size="9.5" fill="var(--muted)">%s</text>' % (y + 31, note))

# ---------------------------------------------------------------- judgement
lane(10, 104, "JUDGEMENT", "chooses the question, reads the answer, writes no number", "var(--prot)")
jb = [(150, "read the paper", "Katz, refs"),
      (310, "find the data", "RNAcompete"),
      (470, "pick the test", "what would falsify"),
      (630, "read the result", "and say what it means")]
for x, t, s in jb:
    box(x - 68, 48, 136, 44, t, s, "var(--prot)")
for i in range(len(jb) - 1):
    arrow(jb[i][0] + 68, 70, jb[i + 1][0] - 68, 70)

# ------------------------------------------------------------- computation
lane(132, 196, "COMPUTATION", "%d modules, %d scripts, %d lines, standard library only"
     % (NSRC, NBIN, LINES), "var(--glow)")
A('<text x="24" y="%g" font-size="9.5" fill="var(--muted)">third-party numerical '
  'libraries: %s</text>' % (175, ", ".join(THIRD) if THIRD else "none"))

core = [(132, "data.py", "the contract"),
        (268, "anatomy.py", "role + offset"),
        (404, "model.py", "naive Bayes"),
        (540, "exact.py", "intervals"),
        (676, "metrics.py", "AUC, ICC")]
for x, t, s in core:
    box(x - 60, 188, 120, 42, t, s, "var(--glow)")
for i in range(len(core) - 1):
    arrow(core[i][0] + 60, 209, core[i + 1][0] - 60, 209)

exp = [(132, "transfer.py"), (268, "portability.py"), (404, "why_diagonal.py"),
       (540, "scaleup.py"), (676, "audit.py")]
for x, t in exp:
    box(x - 60, 262, 120, 32, t, None, "currentColor", fs=10.5)
    arrow(x, 230, x, 262)

# ------------------------------------------------------------------ the gate
lane(344, 128, "THE GATE", "every published number re-derived from the data on every run",
     "var(--warn)")
box(132, 392, 216, 46, "bin/verify.py", "%d claims, recomputed" % CLAIMS, "var(--warn)")
box(420, 392, 200, 46, "the page", "what gets published", "currentColor")
arrow(348, 415, 420, 415, "passes", lx=384, ly=409)
# the loop back
A('<path d="M 620 438 V 458 H 240 V 438" fill="none" stroke="var(--warn)" '
  'stroke-width="1.4" marker-end="url(#ar)" opacity="0.75"/>')
A('<text x="430" y="471" text-anchor="middle" font-size="9.5" fill="var(--warn)">'
  'any figure that drifts fails the run before it is published</text>')
# a collector under the experiment row, so the gate reads as fed by all of them
A('<path d="M 72 308 H 736" fill="none" stroke="var(--warn)" stroke-width="1.2" opacity="0.5"/>')
for x, _t in exp:
    A('<line x1="%g" y1="294" x2="%g" y2="308" stroke="var(--warn)" stroke-width="1.2" opacity="0.5"/>' % (x, x))
arrow(240, 308, 240, 392, None, "var(--warn)")

# judgement never touches numbers
A('<line x1="700" y1="92" x2="700" y2="188" stroke="var(--prot)" stroke-width="1.4" '
  'stroke-dasharray="4 3" marker-end="url(#ar)" opacity="0.6"/>')
A('<text x="712" y="140" font-size="9.5" fill="var(--prot)">which</text>')
A('<text x="712" y="152" font-size="9.5" fill="var(--prot)">script</text>')

A('</svg>')
sys.stdout.write("".join(P))
