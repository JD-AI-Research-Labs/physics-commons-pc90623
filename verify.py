"""Two exact velocity inequalities for ordinary two-sided ballistic deposition."""

from fractions import Fraction as Q
from itertools import product


def lower():
    # Normalized nine-column profile, reflection identified, -4 means inactive.
    words = [(-4,)*4 + (0,) + (-4,)*4]
    idx = {words[0]: 0}
    transitions = []
    for w in words:
        row = []
        for i, a in enumerate(w):
            y = list(w)
            if a != -4:
                y[i] += 1
                if i:
                    y[i-1] = max(y[i-1], a)
                if i < 8:
                    y[i+1] = max(y[i+1], a)
                if i == 0 and a > y[-1]:
                    y = [a]+y[:-1]
                if i == 8 and a > y[0]:
                    y = y[1:]+[a]
            gain = max(y)
            assert gain == int(a == 0)
            z = tuple(max(-4, u-gain) for u in y)
            z = min(z, z[::-1])
            if z not in idx:
                idx[z] = len(words)
                words.append(z)
            row.append(idx[z])
        transitions.append(row)
    scale = 10**8
    c = [scale*w.count(0) for w in words]
    u = [0]*len(words)
    for _ in range(120):
        u = [(r+sum(u[j] for j in row))//9 for r, row in zip(c, transitions)]
    slack = min(r+sum(u[j] for j in row)-9*ui-1937*scale//1000
                for ui, r, row in zip(u, c, transitions))
    assert slack > 0
    print(f"Lower: {len(words)} states, minimum scaled slack {slack}")


def exp_upper(x):
    # Taylor polynomial through degree 12 and a geometric absolute remainder.
    term = total = Q(1)
    for n in range(1, 13):
        term *= x/n
        total += term
    return total + abs(term*x/13)/(1-abs(x)/14)


def upper():
    alpha, beta = Q(36, 100), Q(41, 100)
    coeff = (69768, 150682, 143334)
    for x, u in zip((-alpha, beta, alpha), coeff):
        assert exp_upper(x)*100000 < u
    assert 100000*(7+alpha+beta*Q(193, 100)) == 815130
    # Competitors at offsets -3,-2,-1,1,2,3. -4 means absent.
    offsets = (0, 1, 2, 4, 5, 6)
    rows = []
    dead = 8**6

    def encode(y):
        a = 0
        for j in offsets:
            a = 8*a+(4+y[j])
        return a

    for w in product(range(-4, 4), repeat=6):
        x = list(w[:3])+[0]+list(w[3:])
        assert encode(x) == len(rows)
        row = []
        for step in (-1, 0, 1):
            if step and x[3+step] >= 0:
                row.append(dead)
                continue
            y = x[:]
            y[3] = 1
            y[2] = max(y[2], 0)
            y[4] = max(y[4], 0)
            if step == 1:
                y = y[1:]+[-4]
            elif step == -1:
                y = [-4]+y[:-1]
            else:
                y = [max(-4, d-1) for d in y]
            row.append(encode(y))
        for j in offsets:
            if abs(j-3) == 1 and x[j] > 0:
                row.append(dead)
                continue
            y = x[:]
            if x[j] != -4:
                y[j] = min(3, x[j]+1)
                if j:
                    y[j-1] = max(y[j-1], x[j])
                if j < 6:
                    y[j+1] = max(y[j+1], x[j])
            row.append(encode(y))
        rows.append(tuple(row))

    def apply(u, row):
        a, b, c, d, e, f, g, h, i = row
        return (coeff[0]*u[a]+coeff[1]*u[b]+coeff[2]*u[c]
                +100000*(u[d]+u[e]+u[f]+u[g]+u[h]+u[i]))

    u = [10**9]*dead+[0]
    for _ in range(70):
        u = [apply(u, row)//815130 for row in rows]+[0]
    assert len(rows) == dead and min(u[:-1]) > 0
    slack = min(815130*u[k]-apply(u, row) for k, row in enumerate(rows))
    assert slack > 0
    print(f"Upper: {len(rows)} states, minimum scaled slack {slack}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    lower()
    upper()
