"""Direct binary translation constraints; no polynomial-ring reductions."""


def rank(vectors):
    basis = {}
    for v in vectors:
        while v:
            j = v.bit_length()
            if j in basis:
                v ^= basis[j]
            else:
                basis[j] = v
                break
    return len(basis)


def check(ok, message="check failed"):
    if not ok:
        raise ValueError(message)


def ident(k):
    return tuple(1 << j for j in range(k))


def add(a, b):
    return tuple(x ^ y for x, y in zip(a, b, strict=True))


def apply(cols, x):
    y = 0
    for j, c in enumerate(cols):
        if x >> j & 1:
            y ^= c
    return y


def mul(a, b):
    return tuple(apply(a, j) for j in b)


def valid(A, B):
    k = len(A)
    return (
        k >= 2
        and k == len(B)
        and all(type(x) is int and 0 < x < 1 << k for x in (*A, *B))
        and all(
            rank(C) == k for C in (A, B, add(A, B), add(A, ident(k)), add(B, ident(k)))
        )
    )


def equations(n, A, B, party=(0, 1, 2, 3, 4)):
    # Coordinates based at the block containing party 0.
    check(valid(A, B))
    labels = list(dict.fromkeys(party))
    sites = n ** (len(labels) - 1)
    k = len(A)

    def go(r, c):
        t = labels.index(c)
        if not t:
            return r
        z = n ** (t - 1)
        return r + z if r // z % n != n - 1 else r - (n - 1) * z

    for i, T in enumerate((ident(k), A, B), 2):
        rows = [sum(1 << j for j, v in enumerate(T) if v >> b & 1) for b in range(k)]
        for r in range(sites):
            s = go(r, party[1])
            t = go(r, party[i])
            for b, y in enumerate(rows):
                yield (
                    (1 << (r * k + b))
                    ^ (1 << (t * k + b))
                    ^ (y << ((sites + s) * k))
                    ^ (y << ((sites + t) * k))
                )


def field_pair(k):
    # z^2=z+1, z^3=z+1 or z^4=z+1, in the power basis.
    check(k in (2, 3, 4))
    A = tuple([1 << j for j in range(1, k)] + [3])
    return A, mul(A, A)


def predicted(n, k):
    return k * (2 * n**4 - 2 * n * n + (n % 3 == 2))


if __name__ == "__main__":
    for k, n in ((2, 2), (2, 4), (3, 4), (4, 4), (2, 8)):
        A, B = field_pair(k)
        r = rank(equations(n, A, B))
        print(
            f"k={k} n={n} rank={r} nullity={2 * k * n**4 - r} d-exponent={r // k}",
            flush=True,
        )
        check(r == predicted(n, k))
