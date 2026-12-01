"""The shared coordinate system.

Position 9 in a 19 nt hairpin and position 9 in a 25 nt hairpin are different
parts of different shapes. Indexing a base by its ROLE in the fold instead of
its offset makes sites of any length commensurable. This is the one idea in
this repo that turned a chance-level result into a usable one.

parse(dot_bracket) -> (roles, geometry)
    roles    {index: (region, offset_within_region)}
             regions: loop, ustem5, ustem3, bulge, lstem5, lstem3, flank
    geometry {loop, up, bulge, low, li, lj}  -- the four integers plus loop bounds

Deterministic: a stack parse. Same string in, same answer out, always.
"""

REGIONS = ("loop", "ustem5", "ustem3", "bulge", "lstem5", "lstem3", "flank")


def parse(db):
    stack, pair = [], {}
    for i, c in enumerate(db):
        if c == "(":
            stack.append(i)
        elif c == ")":
            if not stack:
                return None, None
            j = stack.pop()
            pair[j] = i
            pair[i] = j
    if stack or not pair:
        return None, None

    # the hairpin loop is the shortest span whose interior is all unpaired
    spans = [(j - i, i, j) for i, j in pair.items()
             if i < j and all(db[k] == "." for k in range(i + 1, j))]
    if not spans:
        return None, None
    _, i, j = min(spans)

    roles = {k: ("loop", o) for o, k in enumerate(range(i + 1, j))}
    up, a, b = 1, i, j
    roles[i], roles[j] = ("ustem5", 0), ("ustem3", 0)
    while a - 1 >= 0 and b + 1 < len(db) and pair.get(a - 1) == b + 1:
        a, b = a - 1, b + 1
        roles[a], roles[b] = ("ustem5", up), ("ustem3", up)
        up += 1

    x, y, bulge = a - 1, b + 1, 0
    while x >= 0 and y < len(db):
        if pair.get(x) == y:
            break
        moved = False
        if db[x] == ".":
            roles[x] = ("bulge", bulge); x -= 1; bulge += 1; moved = True
        if y < len(db) and db[y] == ".":
            roles[y] = ("bulge", bulge); y += 1; bulge += 1; moved = True
        if not moved:
            break

    low = 0
    while x >= 0 and y < len(db) and pair.get(x) == y:
        roles[x], roles[y] = ("lstem5", low), ("lstem3", low)
        low += 1; x -= 1; y += 1

    for k in range(len(db)):
        roles.setdefault(k, ("flank", 0))
    return roles, dict(loop=j - i - 1, up=up, bulge=bulge, low=low, li=i, lj=j)


def mutation_profile(seq, wt, roles):
    """How many mutations land in each structural role. Length-independent,
    so it means the same thing for a 19 nt and a 25 nt site."""
    if len(seq) != len(wt):
        return None
    mut = [i for i in range(len(wt)) if seq[i] != wt[i]]
    prof = {r: 0 for r in REGIONS}
    for i in mut:
        prof[roles[i][0]] += 1
    loop_hits = [roles[i][1] for i in mut if roles[i][0] == "loop"]
    return prof, len(mut), (min(loop_hits) if loop_hits else None)
