#!/usr/bin/env python3
"""Emit the build timeline as inline SVG: what was made, when, and why.

Each row is one commit. The colour says what kind of event it was, which is
the point of the figure: a build log in which three claims were corrected and
one experiment failed outright is a different object from a list of features.

Run: python3 bin/figure_timeline.py > timeline.svg
"""
import sys

# time, what forced it, what came out, script, kind
# kind: build | confirm | correct | fail
E = [
 ("14:17", "Can a model trained on two proteins predict a third?",
  "It can. 0.649 mean, 0.712 on held-out MS2.", "transfer.py", "build"),
 ("14:21", "Could outside data add proteins?",
  "The one condition-matched source agrees at r2 0.00 to 0.03.", "crossassay.py", "fail"),
 ("15:26", "Is any headline number sampled?",
  "Randomness removed from both.", "exact.py", "build"),
 ("15:29", "Does the ranking survive a fair split?",
  "Hash folds, out-of-fold predictions, every row scored once.", "benchmark_exact.py", "confirm"),
 ("15:46", "Would a bigger model just fix this?",
  "No. 40x the features moves transfer 0.472 to 0.522.", "benchmark_exact.py", "confirm"),
 ("16:17", "What did the paper's own models score?",
  "Read from their Source Data: AUC 0.637 to 0.729.", "katz_baseline.py", "build"),
 ("16:23", "Why does one method win within and lose across?",
  "Our stated mechanism was WRONG. Measured the real one.", "why_diagonal.py", "correct"),
 ("16:26", "What is their 15,000, and do we have the same data?",
  "Per protein, and we hold 49% of what they measured.", "katz_baseline.py", "build"),
 ("16:37", "Where does the 0.8 benchmark come from?",
  "Promoters. 100M DNA sequences. NOT this task.", "ceiling_context.py", "correct"),
 ("16:47", "Does the result need their folding pipeline?",
  "No. Refolded everything: 0.649 becomes 0.652.", "portability.py", "confirm"),
 ("16:57", "Can the coordinates describe a 379-protein pool?",
  "Yes, 98% of probes parse. Caveat written down first.", "rnacompete_survey.py", "build"),
 ("17:04", "Does it hold at 379 proteins?",
  "Harness built. Protein and sequence both held out.", "scaleup.py", "build"),
 ("17:17", "Why did it report nothing?",
  "Our bug: read only SetA, so there was no test set.", "scaleup.py", "correct"),
 ("17:27", "Does it hold at 379 proteins?",
  "NO. Coordinates LOSE by 0.052. Trim re-test did not rescue it.", "scaleup.py", "fail"),
 ("17:40", "Is the below-chance result an artefact?",
  "No: p < 0.0005. But only PP7 is real; Qb was noise.", "negskill.py", "correct"),
 ("17:47", "Do other protein combinations work?",
  "All 9 directed transfers. Shape wins 8. Never below chance.", "pairwise.py", "confirm"),
 ("17:55", "How many proteins would settle it?",
  "32, paired. One array order of 102,000 oligos.", "power.py", "build"),
]

TONE = {"build": "currentColor", "confirm": "var(--glow)",
        "correct": "var(--warn)", "fail": "var(--warn)"}
LABEL = {"build": "built", "confirm": "held up", "correct": "corrected", "fail": "failed"}

ROW, TOP, W = 42, 92, 780
H = TOP + len(E) * ROW + 34
X_TIME, X_SPINE, X_TEXT = 22, 76, 96

p = []
a = p.append
a('<svg class="fig" viewBox="0 0 %d %d" role="img" aria-label="A build timeline of %d steps '
  'from 14:17 to 17:55. Each row gives the question that forced the work, what came out, and the '
  'script it produced. Three steps corrected an earlier claim and two recorded a failed '
  'experiment.">' % (W, H, len(E)))

a('<text x="%d" y="26" font-size="13" font-weight="700" fill="currentColor">'
  'What forced each piece of code into existence</text>' % X_TIME)
a('<text x="%d" y="44" font-size="10" fill="var(--muted)">One afternoon. Every row is a commit. '
  'Colour is the outcome, not the activity.</text>' % X_TIME)

# legend
lx = X_TIME
for k in ("build", "confirm", "correct", "fail"):
    a('<circle cx="%d" cy="59" r="4" fill="%s"/>' % (lx + 4, TONE[k]))
    a('<text x="%d" y="63" font-size="9.5" fill="var(--muted)">%s</text>' % (lx + 13, LABEL[k]))
    lx += 13 + len(LABEL[k]) * 5.6 + 18

a('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="var(--line)" stroke-width="2"/>'
  % (X_SPINE, TOP - 6, X_SPINE, TOP + len(E) * ROW - 16))

for i, (t, q, outcome, script, kind) in enumerate(E):
    y = TOP + i * ROW
    tone = TONE[kind]
    a('<text x="%d" y="%d" font-size="10" fill="var(--muted)" font-weight="600">%s</text>'
      % (X_TIME, y + 4, t))
    r = 6 if kind in ("correct", "fail") else 4.5
    a('<circle cx="%d" cy="%d" r="%g" fill="%s"/>' % (X_SPINE, y, r, tone))
    if kind == "fail":
        a('<circle cx="%d" cy="%d" r="10" fill="none" stroke="%s" stroke-width="1.2" '
          'opacity="0.5"/>' % (X_SPINE, y, tone))
    a('<text x="%d" y="%d" font-size="10" fill="var(--muted)">%s</text>'
      % (X_TEXT, y - 4, q))
    a('<text x="%d" y="%d" font-size="11.5" fill="%s" font-weight="600">%s</text>'
      % (X_TEXT, y + 11, tone, outcome))
    a('<text x="%d" y="%d" text-anchor="end" font-size="9.5" fill="var(--muted)" '
      'font-family="ui-monospace,monospace">%s</text>' % (W - 18, y + 11, script))

a('</svg>')
sys.stdout.write("".join(p))
