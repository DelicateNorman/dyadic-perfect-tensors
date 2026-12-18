"""Independent edge scan and tensor-support checks; no search required."""

from itertools import product, combinations
from rank import field_pair, apply, check, rank, equations
from orders import certify, read, validate, analytic


def check_order(n, p):
    N = n**4
    live = set()
    # vertices in coordinate order; mark half edges from both ends using
    # (site on the second layer, colour), not linear integer neighbor indices.
    coords = list(product(range(n), repeat=4))
    twice = 0
    boundary = 0
    counts = [0] * 6
    for j in p:
        site = coords[j % N]
        inward = 0
        for c in range(5):
            point = (
                site
                if j >= N
                else tuple((x + (a == c)) % n for a, x in enumerate(site))
            )
            e = (point, c)
            if e in live:
                live.remove(e)
                inward += 1
            else:
                live.add(e)
        counts[inward] += 1
        twice += min(inward, 5 - inward)
        boundary += inward
    check(not live and boundary == 5 * N)
    check((counts, twice) == validate(n, p))
    print("edge scan", n, counts, twice)
    for bad in (p[:-1], p + [0], [p[1]] + p[1:], [2 * N] + p[1:]):
        try:
            validate(n, bad)
        except ValueError:
            continue
        raise ValueError("invalid order accepted")
    try:
        certify(n, p, twice + 1)
    except ValueError:
        pass
    else:
        raise ValueError("overclaim accepted")


def partitions():
    for p in product(range(5), repeat=5):
        if (
            p[0] == 0
            and all(p[j] <= 1 + max(p[:j]) for j in range(1, 5))
            and max(p) >= 1
        ):
            yield p


def support(A, B):
    d = 1 << len(A)
    # Matrix in the algebraic note acts on field rows. Use transposes
    # if needed; the computed entropy is independent of basis.
    return [
        (x, y, x ^ y, x ^ apply(A, y), x ^ apply(B, y))
        for x in range(d)
        for y in range(d)
    ]


def graph_rank(A, B, p):
    # Fourier transform the last three parties, then sum the left fields.
    # Here the summation imposes constraints on right fields.
    k = len(A)
    T = [tuple(1 << j for j in range(k)), A, B]
    n = 4
    sites = list(product(range(n), repeat=max(p)))
    index = {s: j for j, s in enumerate(sites)}

    def rows():
        for side in (0, 1):
            for i in range(k):
                for s in sites:
                    bits = 0
                    for j, t in enumerate(T):
                        coeff = t[i] if side else 1 << i
                        b = tuple(
                            (v + (h == p[2 + j]) - (h == p[side])) % 4
                            for h, v in enumerate(s)
                        )
                        for y in (s, b):
                            bits ^= coeff << (k * (3 * index[y] + j))
                    yield bits

    return rank(rows())


def examples():
    X = field_pair(3)
    Y = ((3, 5, 2), (6, 4, 1))
    table = []
    for A, B in [field_pair(2), X, Y]:
        words = support(A, B)
        for i, j in combinations(range(5), 2):
            check(len({(w[i], w[j]) for w in words}) == len(words))
        print("verified pair projections", A, B, len(words))
    for p in partitions():
        tab = []
        for A, B in [X, Y]:
            t = rank(equations(4, A, B, p))
            check(t == graph_rank(A, B, p))
            tab.append(t)
        if max(p) < 4:
            check(tab[0] == tab[1])
        else:
            check(tab == [1440, 1450])
        table.append(tab)
    check(len(table) == 51)
    print(
        "Both methods agree on 51 partitions per state; 50 proper, full ranks 1440 and 1450"
    )


if __name__ == "__main__":
    check_order(2, analytic(2))
    for n in (4, 8):
        check_order(n, read(f"order{n}.txt"))
    print("15 invalid order certificates rejected")
    examples()
