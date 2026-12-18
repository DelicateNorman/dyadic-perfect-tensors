"""Coefficient-by-coefficient check in the truncated shift basis."""

from itertools import product
from collections import defaultdict
from random import Random
from rank import ident, valid, field_pair, equations, rank, check, mul, add


def eliminate(rows):
    # Sparse symmetric differences, lowest variable first.
    piv = {}
    for row in rows:
        v = set(row)
        while v:
            i = min(v)
            if i in piv:
                v.symmetric_difference_update(piv[i])
            else:
                piv[i] = v
                break
    return len(piv)


def hilbert(n, A, B):
    k = len(A)
    coords = defaultdict(list)
    for z in product(range(n), repeat=4):
        coords[sum(z)].append(z)
    ans = []
    for t in range(4 * n - 3):

        def relations():
            for z in coords[t - 1]:
                for j, T in enumerate((ident(k), A, B), 1):
                    for i in range(k):

                        def more(h):
                            v = list(z)
                            v[h] += 1
                            return tuple(v)

                        r = []
                        if z[j] + 1 < n:
                            r.append((more(j), i))
                        for h in (0, j):
                            if z[h] + 1 < n:
                                r.extend(
                                    (more(h), k + b)
                                    for b, y in enumerate(T)
                                    if y >> i & 1
                                )
                        yield r

        ans.append(2 * k * len(coords[t]) - eliminate(relations()))
    return ans


def run():
    for n in [2, 4, 8]:
        h = hilbert(n, *field_pair(2))
        expect = [
            2 * ((3 * t + 2) if t < n else 3 * max(n - 2 - 3 * (t - n), 0))
            for t in range(4 * n - 3)
        ]
        check(h == expect)
        print("dyadic n", n, "graded binary nullities", h, flush=True)
    R = Random(1983)
    hist = defaultdict(int)
    for k in [2, 3, 4, 5, 6]:
        cases = [field_pair(k)] if k <= 4 else []
        if k == 3:
            cases.append(((3, 5, 2), (6, 4, 1)))
        while len(cases) < (2 if k == 2 else 12):
            a, b = [tuple(R.sample(range(1, 1 << k), k)) for _ in range(2)]
            if valid(a, b) and (a, b) not in cases:
                cases.append((a, b))
        for A, B in cases:
            r = rank(add(mul(A, B), mul(B, A)))
            h = hilbert(4, A, B)
            check(h == [2 * k, 5 * k, 8 * k, 11 * k - r, 6 * k - 4 * r] + [0] * 8)
            check(rank(equations(4, A, B)) == 480 * k + 5 * r)
            hist[k, r] += 1
    print(
        "direct/graded/commutator matched",
        sum(hist.values()),
        "pairs",
        sorted(hist.items()),
    )


if __name__ == "__main__":
    run()
