"""Finite calculations for the modulus-nine indicator Stern series. Python 3.8+."""
from itertools import combinations
from math import prod

P = 101
states = [(1, j) for j in range(9)] + [(3, 1), (6, 1)]
keep = [i for i in range(24) if i not in (19, 21)]
caps = [2 if i in (8, 14) else 1 for i in keep]
samples = [*range(20), *range(21, 28), *range(29, 37), 38, 46, 47, 48,
           51, 64, 68, 69, 71, 72, 92]


def block(u, v):
    if u % 9 == 0:
        return 23
    scale = pow(u if u % 3 else v, -1, 9)
    return 1 + 2 * states.index((u * scale % 9, v * scale % 9))


def route(w, bit):
    z = [0] * 24
    if bit:
        z[3] = z[4] = w[0]
    else:
        z[0] = w[0]
    z[23] = (1 + bit) * w[23]
    for k, (a, b) in enumerate(states):
        u, v = w[2*k+1:2*k+3]
        if bit:
            a, u = a+b, u+v
        else:
            b, v = a+b, u+v
        i = block(a, b)
        z[i] += u
        if i != 23:
            z[i+1] += v
    return z


def lift(w, x):
    z = [0] * 24
    for i, t in zip(keep, w):
        z[i] = t
    z[19], z[21] = x*z[14], x*z[8]
    return z


def system(x):
    cols, c = [], []
    for j in range(22):
        w = [int(i == j) for i in range(22)]
        c.append(sum(lift(w, x)[1::2]) % P)
        z = lift(w, x*x)
        a, b = route(z, 0), route(z, 1)
        cols.append([(a[i]+x*b[i]) % P for i in keep])
    return list(zip(*cols)), c


def det(rows):
    a = [[v % P for v in r] for r in rows]
    d = 1
    for j in range(len(a)):
        k = next((i for i in range(j, len(a)) if a[i][j]), None)
        if k is None:
            return 0
        if k != j:
            a[k], a[j] = a[j], a[k]
            d = -d
        d = d*a[j][j] % P
        inv = pow(a[j][j], -1, P)
        for i in range(j+1, len(a)):
            t = a[i][j]*inv % P
            a[i] = [(v-t*u) % P for v, u in zip(a[i], a[j])]
    return d


def verify():
    # Compare binary transitions with the defining scalar recursion.
    a = [0, 1]
    for m in range(2, 4097):
        n = m // 2
        a.append(a[n] if m % 2 == 0 else a[n] + a[n + int(a[n] % 9 != 0)])
    raw = [[1] + [0]*23]
    for m in range(1, 4096):
        z = route(raw[m//2], m % 2)
        i = block(a[m], a[m+1])
        expected = [0]*24
        expected[i] = a[m]
        if i < 23:
            expected[i+1] = a[m+1]
        if z != expected or (z[19], z[21]) != (raw[-1][14], raw[-1][8]):
            raise ArithmeticError(m)
        raw.append(z)
    # Each raw basis vector contributes a single degree per digit.
    for k in range(24):
        j = keep.index({19: 14, 21: 8}.get(k, k))
        for bit in (0, 1):
            z = route([int(t == k) for t in range(24)], bit)
            for i, r in enumerate(keep):
                if z[r] and bit + 2*(k not in keep) > 2*caps[j]-caps[i]:
                    raise ArithmeticError((i, j, bit))
    cols = [(i, d) for i, b in zip(keep, caps) for d in range(b+1)]
    minor = [[raw[n-d][i] if n >= d else 0 for i, d in cols] for n in samples]
    level, last, obs, p = observation(2)
    if any(sum(u*v for u, v in zip(p, col)) % P for col in zip(*obs)):
        raise ArithmeticError("signed minors")
    values = (det(minor), det(system(0)[0]), level, *last, p[22])
    if values != (62, 1, 15, 97, 51, 58):
        raise ArithmeticError(values)
    print("States and shifts through index 4095 agree. Degree bounds hold.")
    print("Modulo 101, det H, det N(0), det O_21(2), t_21, det N(t_21), p_22(2)")
    print(*values)


    _, _, obs6, _ = observation(6)
    rows = obs6 + [[1]+[0]*21]
    minors = [det([row for i, row in enumerate(rows) if i not in pair])
              for pair in combinations(range(24), 2)]
    product = prod(minors) % P
    print("At x = 6, number of minors and product modulo 101", len(minors), product)
    if len(minors) != 276 or product == 0:
        raise ArithmeticError("augmented minors")

    # Active states occupy raw slots 1 through 22.
    columns = []
    for j in range(1, 23):
        w = [int(i == j) for i in range(24)]
        columns.append([u+v for u,v in zip(route(w,0),route(w,1))][1:23])
    basis = [[int(i == j) for i in range(22)] for j in range(22)]
    for _ in range(6):
        basis = [[sum(v*t for v,t in zip(col,row)) for row in zip(*columns)]
                 for col in basis]
    bounds = (min(map(min,basis)), min(map(sum,basis)), max(map(sum,basis)))
    print("Minimum entry and extreme column sums of B^6", *bounds)
    if bounds != (1,243,701):
        raise ArithmeticError(bounds)


def observation(x):
    mat, c = system(x)
    obs = [c]
    for s in range(22):
        if s == 21:
            last = x, det(mat)
            level = det(obs)
        obs = [[sum(u*v for u, v in zip(row, col)) % P
                for col in zip(*mat)] for row in obs]
        x = x*x % P
        mat, c = system(x)
        obs.append(c)
    p = [(-1)**i * det(obs[:i]+obs[i+1:]) % P for i in range(23)]
    return level, last, obs, p


if __name__ == "__main__":
    verify()
