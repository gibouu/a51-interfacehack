#!/usr/bin/env python3
"""The grasping figure: why a gripper needs object coordinates, not world ones.

One claim: counting along the strand puts the same index on a different part
of each hairpin, so a rule learned at an index means something else on the
next one. Naming the part puts it on the same place every time.

This is a statement about the MOLECULES and about why a shared frame is needed
at all. It is NOT a claim about what made our models fail -- that mechanism was
measured separately in bin/why_diagonal.py and is a different thing.

Run: python3 bin/figure_grip.py > grip.svg
"""
import sys

# the three real wild types, with their real folds
H = [
    ("MS2", 19, "(((((.((....)))))))", "ACAUGAGGAUCACCCAUGU"),
    ("Qβ", 20, "((((.((((...))))))))", "AUGCAUGUCUAAGACAGCAU"),
    ("PP7", 25, "(((((.((((......)))))))))", "UAAGGAGUUUAUAUGGAAACCCUUA"),
]
PROBE = 9                       # the index the top panel follows
W = 760
COLW = 232
LEFT = 38
TOPY = 86
BOTY = 316


def roles(db):
    st, pair = [], {}
    for i, c in enumerate(db):
        if c == "(":
            st.append(i)
        elif c == ")" and st:
            j = st.pop(); pair[j] = i; pair[i] = j
    spans = [(j - i, i, j) for i, j in pair.items()
             if i < j and all(db[k] == "." for k in range(i + 1, j))]
    _, li, lj = min(spans)
    out = {}
    for k in range(li + 1, lj):
        out[k] = "loop"
    for k in range(len(db)):
        if k in out:
            continue
        out[k] = "stem" if db[k] in "()" else "bulge"
    return out


TONE = {"loop": "var(--glow)", "stem": "var(--prot)", "bulge": "var(--warn)"}

p = []
a = p.append
a('<svg class="fig" viewBox="0 0 %d 424" role="img" aria-label="Three RNA hairpins '
  'of 19, 20 and 25 bases. Counting along the strand, index 9 falls on the loop of one, '
  'the stem of another and the loop of the third, so a rule learned at an index does not '
  'mean the same thing twice. Naming the part instead puts every rule on the same place '
  'on every hairpin.">' % W)

a('<text x="%d" y="24" font-size="13" font-weight="700" fill="currentColor">'
  'A gripper needs the object’s coordinates, not the world’s</text>' % LEFT)
a('<text x="%d" y="42" font-size="10" fill="var(--muted)">Three hairpins, three real '
  'wild types, drawn to their real folds.</text>' % LEFT)

for panel, (y0, title, note) in enumerate((
        (TOPY, "COUNT ALONG THE STRAND", "index %d lands somewhere different on each" % PROBE),
        (BOTY, "NAME THE PART", "every rule lands on the same place, whatever the length"))):
    a('<text x="%d" y="%d" font-size="9.5" letter-spacing="1.4" font-weight="700" '
      'fill="%s">%s</text>' % (LEFT, y0 - 30, "var(--warn)" if panel == 0 else "var(--glow)", title))
    a('<text x="%d" y="%d" font-size="9.5" fill="var(--muted)">%s</text>' % (LEFT, y0 - 17, note))

    for c, (name, n, db, seq) in enumerate(H):
        x0 = LEFT + c * COLW
        rl = roles(db)
        step = min(8.4, (COLW - 54) / len(db))
        a('<text x="%g" y="%g" font-size="10.5" font-weight="600" fill="currentColor">%s'
          '<tspan fill="var(--muted)" font-weight="400"> · %d nt</tspan></text>'
          % (x0, y0 - 2, name, n))
        for i, ch in enumerate(db):
            cx = x0 + i * step
            tone = TONE[rl[i]] if panel == 1 else "var(--line)"
            h = 15 if rl[i] == "loop" else 11
            a('<rect x="%g" y="%g" width="%g" height="%g" rx="1.5" fill="%s" opacity="%s"/>'
              % (cx, y0 + 8 + (15 - h) / 2, step * 0.78, h, tone, "0.9" if panel else "0.55"))
        if panel == 0 and PROBE < len(db):
            cx = x0 + PROBE * step
            a('<line x1="%g" y1="%g" x2="%g" y2="%g" stroke="var(--warn)" stroke-width="2"/>'
              % (cx + step * 0.39, y0 + 2, cx + step * 0.39, y0 + 26))
            a('<text x="%g" y="%g" text-anchor="middle" font-size="9.5" fill="var(--warn)" '
              'font-weight="700">%s</text>' % (cx + step * 0.39, y0 + 40, rl[PROBE]))
            a('<text x="%g" y="%g" text-anchor="middle" font-size="8.5" fill="var(--muted)">'
              'index %d</text>' % (cx + step * 0.39, y0 + 51, PROBE))
        if panel == 1:
            seen, lx = [], x0
            for key in ("stem", "bulge", "loop"):
                if key in rl.values():
                    a('<rect x="%g" y="%g" width="8" height="8" rx="1.5" fill="%s"/>'
                      % (lx, y0 + 32, TONE[key]))
                    a('<text x="%g" y="%g" font-size="8.5" fill="var(--muted)">%s</text>'
                      % (lx + 11, y0 + 39, key))
                    lx += 11 + len(key) * 4.9 + 10

a('<text x="%d" y="258" font-size="10.5" fill="var(--warn)">Index %d is a loop base here, '
  'a stem base there. The same number is not the same place.</text>' % (LEFT, PROBE))
a('<text x="%d" y="410" font-size="10.5" fill="var(--glow)">&#8220;The second base of the '
  'loop&#8221; is one place on all three, whatever the length.</text>' % LEFT)
a('</svg>')
sys.stdout.write("".join(p))
