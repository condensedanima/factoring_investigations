"""Run python3 checks/small_degree_targets.py (stdlib). Fixed finite controls only.

At x=65536 and R=17 compare the marked-prime filter against direct trial
factorization, check the cofactor cap and reconstruct an 80-bit integer by CRT.
At small character-degree caps exhaustively compare divisor and prime-power
criteria. Expected: all assertions pass; the fixture has both kept and rejected
r^2 pairs. This is not a finite test of Bombieri--Vinogradov.
"""
from math import gcd, isqrt, lcm
from platform import python_version


def sieve(n):
    prime = bytearray(b'\x01') * (n + 1)
    prime[:2] = b'\x00\x00'
    for p in range(2, isqrt(n) + 1):
        if prime[p]:
            prime[p*p:n+1:p] = b'\x00' * ((n-p*p)//p+1)
    return prime


def prime_powers(n):
    out = []
    p = 2
    while p*p <= n:
        v = 1
        while n % p == 0:
            n //= p
            v *= p
        if v > 1:
            out.append(v)
        p = 3 if p == 2 else p + 2
    if n > 1:
        out.append(n)
    return out


def unrestricted_targets(prime, x):
    cap = 23
    modulus = lcm(*range(1, cap+1))
    counted = rejected = 0
    for ell in range(x+1, 2*x+1, 2):
        if not prime[ell]:
            continue
        val = ell-1
        supported = 1
        for r in range(2, cap+1):
            if prime[r]:
                while val % r == 0:
                    val //= r
                    supported *= r
        full = max(prime_powers(ell-1)) <= cap
        assert full == (modulus % (ell-1) == 0)
        counted += full and ell % 4 == 1
        rejected += supported == ell-1 and not full
    assert counted and rejected
    # A power-of-two conductor row must lift *all* the parity characters:
    # find full rank using the actual d-th powers, checking publicly known totals.
    hidden = (5,7,11)
    for d in (4,8,16):
        span = {0}
        for t in range(1+d, len(prime), d):
            if not prime[t] or t in hidden:
                continue
            xi = next(y for a in range(2,t) if pow(y := pow(a,(t-1)//d,t),d//2,t) != 1)
            table = {pow(xi,j,t): j for j in range(d)}
            row = [table[pow(p,(t-1)//d,t)] for p in hidden]
            assert all((j % 2 == 0) == (pow(p,(t-1)//2,t) == 1) for p,j in zip(hidden,row))
            assert table[pow(5**2 * 7**4 * 11,(t-1)//d,t)] == (2*row[0]+4*row[1]+row[2]) % d
            mask = sum((j % 2) << i for i,j in enumerate(row))
            span |= {k ^ mask for k in span}
            if len(span) == 8:
                break
        assert len(span) == 8
    print(f'Unrestricted octave: {counted} accepted 1 mod 4; {rejected} prime-smooth '
          'but not prime-power-smooth; full parity rank at d=4,8,16')


def main():
    x, r0 = 1 << 16, 17
    prime = sieve(2*x)
    unrestricted_targets(prime, x)
    markers = [r for r in range(r0, 2*r0+1) if prime[r]]
    marked = {ell: [r for r in markers if (ell-1) % r == 0]
              for ell in range(x+3, 2*x+1, 4) if prime[ell]}
    good = {ell for ell, rs in marked.items() if any((ell-1) % (r*r) for r in rs)}
    excluded_pairs = sum((ell-1) % (r*r) == 0 for ell, rs in marked.items() for r in rs)
    assert excluded_pairs and good
    for ell, rs in marked.items():
        ds = prime_powers(ell-1)
        assert (ell in good) == any(r in ds for r in rs)
        if ell in good:
            assert max(ds) <= max(2*r0, 2*x//r0)
    secret = (1 << 79) + 74567
    acc, modulus = 0, 1
    for ell in sorted(good):
        # Recover the exponent from its full prime-power projections, then
        # recover the actual integer across targets. Reference uses a known input.
        if gcd(secret, ell) != 1:
            continue
        ds = prime_powers(ell-1)
        divisors = [r for r in range(2,ell) if prime[r] and (ell-1) % r == 0]
        g = next(g for g in range(2,ell)
                 if all(pow(g,(ell-1)//r,ell) != 1 for r in divisors))
        step = 1
        for h in range(ell-1):
            if step == secret % ell:
                break
            step = step*g % ell
        else:
            raise AssertionError('not a primitive root')
        e = sum((h%d)*((ell-1)//d)*pow((ell-1)//d,-1,d) for d in ds) % (ell-1)
        residue = pow(g,e,ell)
        acc += modulus * ((residue-acc)*pow(modulus,-1,ell) % ell)
        modulus *= ell
        if modulus > secret:
            break
    assert modulus > secret and acc == secret
    for degree in range(2,21):
        cap = lcm(*range(1,degree+1))
        small = [ell for ell in range(3,501) if prime[ell]]
        from_exponents = [ell for ell in small if max(prime_powers(ell-1)) <= degree]
        from_divisors = [ell for ell in small if cap % (ell-1) == 0]
        assert from_exponents == from_divisors
        if degree == 8:
            assert 17 not in from_divisors and 13 in from_divisors
    print(f'Python {python_version()}; x={x}, R={r0}: {len(good)} targets, '
          f'{excluded_pairs} square-divisor pairs excluded; {acc.bit_length()}-bit CRT; 19 caps agree')


if __name__ == '__main__':
    main()
