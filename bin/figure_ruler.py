"""Emit the AUC ruler figure as inline SVG, with label rows assigned so that
no two labels can overlap. Positions are computed from the values, never placed
by eye. Run: python3 bin/figure_ruler.py > /tmp/ruler.svg
"""
LO, HI = 0.40, 1.00
X0, X1 = 62, 618
CHAR = 5.55          # measured advance width at font-size 11.5, semibold
PAD = 10             # minimum gap between two labels in the same row
ROW_H = 17

MARKS = [
    (0.472, "sequence features, protein never seen", "warn"),
    (0.500, "a coin flip", "muted"),
    (0.649, "our coordinates, protein never seen", "glow"),
    (0.683, "Katz 2021, trained on 15,000 of that protein", "muted"),
    (0.820, "what the experiment itself can resolve", "warn"),
]

def x(v):
    return X0 + (v - LO) / (HI - LO) * (X1 - X0)

def layout(marks):
    """Greedy row assignment: lowest row where the label clears every label
    already in it. Deterministic given the input order (sorted by value)."""
    rows = []
    out = []
    for v, text, tone in sorted(marks):
        w = len(text) * CHAR
        a, b = x(v) - w / 2, x(v) + w / 2
        # keep the label inside the frame
        if a < 4: a, b = 4, 4 + w
        if b > 656: a, b = 656 - w, 656
        for r, spans in enumerate(rows):
            if all(b + PAD < s or a - PAD > e for s, e in spans):
                spans.append((a, b)); out.append((v, text, tone, r, (a + b) / 2)); break
        else:
            rows.append([(a, b)]); out.append((v, text, tone, len(rows) - 1, (a + b) / 2))
    return out, len(rows)

placed, nrows = layout(MARKS)
axis_y = 34
h = axis_y + 16 + nrows * ROW_H + 24

p = []
p.append('<svg class="fig" viewBox="0 0 660 %d" role="img" aria-label="AUC scale from 0.40 to 1.00. '
         'Sequence features on an unseen protein fall below the coin flip at 0.50; our coordinates reach '
         '0.649; the published model trained on 15,000 examples of that protein reaches 0.683; the '
         'experiment itself resolves to about 0.82.">' % h)
p.append('<line x1="%d" y1="%d" x2="%d" y2="%d" stroke="var(--line)" stroke-width="3"/>'
         % (X0, axis_y, X1, axis_y))
for v in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
    p.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="var(--line)" stroke-width="1"/>'
             % (x(v), axis_y - 4, x(v), axis_y + 4))
    p.append('<text x="%.1f" y="%d" text-anchor="middle" font-size="9.5" fill="var(--muted)" '
             'opacity="0.65">%.1f</text>' % (x(v), axis_y - 10, v))

for v, text, tone, row, cx in placed:
    ty = axis_y + 16 + row * ROW_H + 11
    p.append('<line x1="%.1f" y1="%d" x2="%.1f" y2="%d" stroke="var(--%s)" stroke-width="3"/>'
             % (x(v), axis_y - 7, x(v), axis_y + 7, tone))
    # leader from the tick down to its label row
    p.append('<path d="M %.1f %d V %d H %.1f" fill="none" stroke="var(--%s)" stroke-width="1" '
             'opacity="0.45"/>' % (x(v), axis_y + 7, ty - 8, cx, tone))
    p.append('<text x="%.1f" y="%d" text-anchor="middle" font-size="11.5" fill="var(--%s)" '
             'font-weight="600">%s</text>' % (cx, ty, tone, text))
    p.append('<text x="%.1f" y="%d" text-anchor="middle" font-size="10" fill="var(--%s)" '
             'opacity="0.8">%.3f</text>' % (cx, ty + 12, tone, v))
p.append('</svg>')
print("".join(p))
