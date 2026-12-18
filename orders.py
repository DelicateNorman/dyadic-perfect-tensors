"""Verify contraction orders for normalized five-leg perfect tensors."""

from itertools import product
from pathlib import Path
import sys


def validate(n, order):
    if type(n) is not int or n < 2:
        raise ValueError("expected integer n>=2")
    K = n**4
    if (
        len(order) != 2 * K
        or not all(type(x) is int for x in order)
        or sorted(order) != list(range(2 * K))
    ):
        raise ValueError("not a permutation of all replicas and their conjugates")
    pos = {v: i for i, v in enumerate(order)}
    deg = [0] * (2 * K)
    for v in range(K):
        for w in [v] + [
            v + s * (1 - n * ((v // s) % n == n - 1)) for s in [1, n, n * n, n**3]
        ]:
            u = w + K
            deg[v if pos[v] > pos[u] else u] += 1
    return [deg.count(j) for j in range(6)], sum(min(j, 5 - j) for j in deg)


def analytic(n):
    L = []
    for i, pt in enumerate(product(range(n), repeat=4)):
        val = sum(pt[:2]) - sum(pt[2:])
        k = sum(x == n - 1 for x in pt[:2]) + sum(x != 0 for x in pt[2:])
        other = sum(x != 0 for x in pt[:2]) + sum(x == n - 1 for x in pt[2:])
        L.extend([(val, k < other, i), (val, k >= other, i + n**4)])
    return [i for _, _, i in sorted(L)]


def read(f):
    return list(map(int, Path(f).read_text().split()))


def certify(n, order, required):
    c, score = validate(n, order)
    if score < required:
        raise ValueError("valid permutation but score below requirement")
    print(
        "n",
        n,
        "indegrees",
        c,
        "twice exponent",
        score,
        "dyadic target",
        4 * n**4 - 4 * n * n + 2 * (n % 3 == 2) if n & (n - 1) == 0 else "n/a",
    )
    return score


if __name__ == "__main__":
    if len(sys.argv) == 4:
        certify(int(sys.argv[1]), read(sys.argv[2]), int(sys.argv[3]))
    elif len(sys.argv) == 1:
        for n in range(2, 10):
            T = 4 * n**4 - 2 * (6 * n * n - 16 * n + 15)
            if certify(n, analytic(n), T) != T:
                raise ValueError("analytic count mismatch")
        for n in (4, 8):
            certify(n, read(f"order{n}.txt"), {4: 960, 8: 16008}[n])
    else:
        sys.exit("usage: python3 orders.py [n order.txt minimum_twice_exponent]")
