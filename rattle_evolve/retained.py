"""One-step switch ceilings from nested event bounds and sampling assumptions."""
from fractions import Fraction


def _positive(n):
    if type(n) is not int or n < 1:
        raise ValueError('Expected a positive integer')


def _experiment(rows, D):
    """Integer increments of the upper envelope in (Q, P) axes."""
    _positive(D)
    hull = []
    for p, q in rows:
        if type(p) is not int or type(q) is not int or not 0 <= min(p,q) <= max(p,q) <= D:
            raise ValueError('Bad mass')
        if hull and (p < hull[-1][0] or q < hull[-1][1]):
            raise ValueError('Inconsistent nesting')
        if hull and (p,q) == hull[-1]:
            continue
        while len(hull) >= 2:
            (a,b), (c,d) = hull[-2:]
            if (c-a)*(q-d) > (d-b)*(p-c):
                break
            hull.pop()
        hull.append((p,q))
    if not hull or hull[0] != (0,0) or hull[-1] != (D,D):
        raise ValueError('Both endpoints required')
    return [(c-a,d-b) for (a,b),(c,d) in zip(hull,hull[1:])]


def _combine(atoms, cells):
    """Pool similar posteriors. Bound the loss against any independent continuation."""
    buckets = {}
    for p,q in atoms:
        buckets.setdefault(cells*p//(p+q),[]).append((p,q))
    output, error = [], 0
    for block in buckets.values():
        a = sum(p for p,_ in block)
        b = sum(q for _,q in block)
        output.append((a,b))
        if len(block)>1:
            spread = sum(abs(p*b-q*a) for p,q in block)
            error = max(error,(spread+a+b-1)//(a+b))
    return output,error


def _bracket(first, second, k, D, cells=256):
    """Enclose the sharp stationary switch ceiling. Not a bound on mixing time."""
    _positive(k)
    _positive(cells)
    laws = [_experiment(first,D),_experiment(second,D)]
    states, err, denominator = [(1,1)], 0, 1
    for step, law in enumerate(laws*k,1):
        atoms = [(a*p,b*q) for a,b in states for p,q in law if a*p and b*q]
        # Atoms with one zero mass cannot contribute now or later.
        if not atoms:
            return Fraction(0), Fraction(0)
        err *= D
        denominator *= D
        if step < 2*k and len(atoms) > cells:
            states, gap = _combine(atoms,cells)
            err += gap
        else:
            states = atoms
    value = sum(min(a,b) for a,b in states)
    return Fraction(max(0,value-err),denominator), Fraction(value,denominator)


def regimes(first, second, k: int, D: int, *, cells: int = 256) -> dict[str, tuple[Fraction, Fraction]]:
    """Sharp ceilings for four design contracts, enclosed by exact fractions.

    For each of two observation types, supply nested events as integer
    (lower numerator for P, upper numerator for Q) pairs with denominator D.
    Include (0,0) and (D,D). The two stationary signs are equiprobable.
    All k observations of each type are retained whenever the sign changes.
    See research/retained.md for independence requirements.
    Use the weakest contract justified by the generator. Only upper < cutoff
    excludes the transition. A low lower endpoint is not evidence for rejection.
    """
    a, b = list(first), list(second)
    direct = _bracket(a,b,k,D,cells)
    # Merge both testing regions by keeping the highest guaranteed P at
    # each Q, dropping points dominated by earlier ones. Keep both endpoints.
    levels = {}
    for p,q in a+b:
        levels[q] = max(levels.get(q,0),p)
    curve = [(0,0)]
    for q,p in sorted(levels.items()):
        if p > curve[-1][0]:
            curve.append((p,q))
    if curve[-1] != (D,D):
        curve.append((D,D))
    null = [(0,0),(D,D)]
    pair, x, y = (_bracket(c, null, k, D, cells) for c in (curve,a,b))
    column = (min(x[0],y[0]),min(x[1],y[1]))
    one = Fraction(D-max(p-q for p,q in a+b),D)
    raw = (direct,pair,column,(one,one))
    return {name: (max(r[0] for r in raw[:i+1]),min(r[1] for r in raw[i:]))
            for i,name in enumerate(('independent','iid_pairs','columns','marginals'))}
