"""Finite arithmetic controls for log/quantum-wave-symbolic.md (CPython 3, stdlib).
The reference DFT uses only modular powers, not a period. Expected: all low-bit
marginals and phase-product laws agree; shifted peaks meet the stated degree
bounds, including mixed and pure dyadic orders; a wrong period changes the law.
"""
from cmath import exp
from math import cos, gcd, isqrt, lcm, pi, sqrt, tau
from sys import version


def first_return(a, N, cap):
    """Least positive t <= cap with a**t = 1 (mod N), if it exists."""
    stride = 1
    while cap:
        baby, x = {}, 1
        for j in range(stride):
            baby[x] = j  # the largest j minimizes i*stride-j
            x = x * a % N
        giant = x
        for i in range(1, stride + 1):
            if giant in baby:
                t = i * stride - baby[giant]
                return t if t <= cap else None
            giant = giant * x % N
        if stride * stride >= cap:
            break
        stride *= 2
    return None


def arithmetic_law(N, a, Q):
    fibers = {}
    for x in range(Q):
        fibers.setdefault(pow(a, x, N), []).append(x)
    root = [exp(1j * tau * j / Q) for j in range(Q)]
    return [sum(abs(sum(root[x*j % Q] for x in xs))**2 for xs in fibers.values()) / Q**2
            for j in range(Q)]


def phase_law(Q, r):
    """Tree of the known-phase bit sampler, enumerated only for comparison."""
    out = [0.] * Q
    for h in range(r):
        masses = [1.]
        while len(masses) < Q:
            L = 2 * len(masses)
            children = [0.] * L
            for j, mass in enumerate(masses):
                z = (Q*h - r*j) % (r*L)
                p = cos(pi * z / (r*L))**2
                children[j], children[j + L//2] = mass*p, mass*(1-p)
            masses = children
        for j, p in enumerate(masses):
            out[j] += p/r
    return out


def denominator_candidates(N, Q, T, S, high, low):
    ans = set()
    for middle in range(Q//(T*S)):
        a, b = high*(Q//T) + middle*S + low, Q
        prev, den = 1, 0
        while b:
            q, rem = divmod(a, b)
            prev, den = den, q*den + prev
            if den >= N:
                break
            ans.add(den)
            a, b = b, rem
    return ans


def tv(a, b):
    return sum(abs(x-y) for x, y in zip(a, b, strict=True))/2


def nearest(Q, h, r):
    return ((2*Q*h + r)//(2*r)) % Q


def case(N, a, expected_r):
    n = (N-1).bit_length()
    Q = 1 << (N*N-1).bit_length()
    A, B = 1 << n, Q >> n
    u = first_return(pow(a, A, N), N, N-1)
    d, x = 1, pow(a, u, N)
    while x != 1:
        d, x = 2*d, x*x % N
    r = d*u
    assert r == expected_r
    data = arithmetic_law(N, a, Q)
    assert tv(data, phase_law(Q, r)) < 1e-11
    reduced = phase_law(Q//d, u)
    assert tv(data, [reduced[j % (Q//d)]/d for j in range(Q)]) < 1e-11

    for k in range(Q.bit_length()):
        L = 1 << k
        t = first_return(pow(a, Q//L, N), N, L-1)
        low = [sum(data[y::L]) for y in range(L)]
        expected = [1/L]*L if t is None else phase_law(L, t)
        assert tv(low, expected) < 1e-11
        if L <= u:
            assert t is None

    centers = [nearest(Q, h, r) for h in range(r)]
    for offset in range(B):  # another B just rotates the row indices
        labels = [(j + offset) % Q for j in centers]
        assert len({j//B for j in labels}) == r
        columns = [j % B for j in labels]
        assert len(set(columns)) == u and all(columns.count(v) == d for v in set(columns))
    assert min(data[j] for j in centers) >= 4/(pi*pi*r) - 1e-13
    matching_rank_witness = sum(sqrt(reduced[nearest(Q//d, h, u)]) for h in range(u))**2

    T, S = A//2, B//2  # erase two middle bits, try all four completions per shot
    lists = [denominator_candidates(N, Q, T, S, j//(Q//T), j % S) for j in centers]
    for h in range(r):
        assert r//gcd(h, r) in lists[h]
        for k in range(r):
            if gcd(h, k, r) == 1:
                verified = [z for v in lists[h] for w in lists[k]
                            if pow(a, z := lcm(v, w), N) == 1]
                assert min(verified) == r

    wrong = r + 1
    overlap = 1 - tv(data, phase_law(Q, wrong))
    K = max(1, isqrt(Q//r))
    common = gcd(r, wrong)/wrong
    assert common-1e-12 <= overlap <= common + (4*K+2)*r/Q + 2/K + 1e-12
    assert overlap < 0.8
    print(f'N={N:2} a={a} Q={Q:4} r={r:2} odd={u:2} '
          f'matching-rank witness={matching_rank_witness:.3f} TV(r,r+1)={1-overlap:.6f}')


if __name__ == '__main__':
    print('CPython', version.split()[0], '(standard library, fixed inputs)')
    for args in ((15, 1, 1), (15, 2, 4), (21, 2, 6), (27, 4, 9), (35, 2, 12)):
        case(*args)
