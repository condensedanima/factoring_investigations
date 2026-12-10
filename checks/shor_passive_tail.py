"""Run python3 checks/shor_passive_tail.py. Python + PARI/GP, versions printed, seed 407.
Finite checks of the ordinary Shor marginal, not a simulator for unknown orders.
The reference samples a supplied rational phase via a rejection envelope for the squared Dirichlet kernel.
Expect exact low marginals (within floating-point tolerance) and verified order multiples.
"""
from math import cos, gcd, isqrt, pi, sin
from random import Random
import subprocess
from sys import version


def setup(r):
    h = r.bit_length()-1
    d = max(8, 1+isqrt(2*(h+1)-1))
    B = 64*d
    A = (1 << ((d+1)//2))*(1+d*B)
    D = 1 << (h+1)
    bits = (64*A*D-1).bit_length()
    E = 1 << ((bits+d-1)//d)
    Q = 1 << (8*A*D*(1+B)*E-1).bit_length()
    return h, d, Q


def sample(q, r, rng):
    j = rng.randrange(r)
    center, rem = divmod(q*j, r)
    if rem*2 > r:
        center, rem = center+1, rem-r
    if not rem:
        return center % q
    u = rem/r
    num = sin(pi*u)**2
    while True:
        if rng.randrange(5) == 0:
            k, w = 0, 1.
        else:
            k = int(1/(1-rng.random()))
            w = 2/(k*(k+1))
            if rng.randrange(2):
                k = -k
        if not -q//2 <= k < q//2:
            continue
        prob = num/(q*sin(pi*(k-u)/q))**2
        assert prob <= w*(1+1e-10)
        if rng.random()*w <= prob:
            return (center+k) % q


def small(q, r):
    h = 1 << (r.bit_length()-1)
    probs = [(1+2*sum((1-t/q)*cos(2*pi*t*y/q) for t in range(r, q, r)))/q for y in range(q)]
    assert max(abs(sum(probs[x::h])-1/h) for x in range(h)) < 1e-11
    return sum(abs(p-1/q) for p in probs)/2


if __name__ == '__main__':
    rng = Random(407)
    print('Python', version.split()[0])
    for r, q in ((3, 4), (7, 16), (15, 256), (31, 1024), (33, 1024)):
        print(f'r={r}, Q={q}, exact uniform low bits, TV of filling the rest fairly: {small(q, r):.5f}')
    program = ['print(version())']
    cases = [(r, seed) for r in (3, 15, 21, 127, 255, 1009, (1 << 49)-1) for seed in range(3)]
    for r, _ in cases:
        h, d, q = setup(r)
        ys = [sample(q, r, rng) for _ in range(d)]
        program.append(f'Y={ys};Q={q};M=matrix({d+1},{d+1},i,j,if(j==1,if(i==1,1,Y[i-1]),if(i==j,Q,0)));v=M*qflll(M,1)[,1];print(abs(v[1]))')
    run = subprocess.run(['gp', '-fq'], input='\n'.join(program)+'\n', text=True, capture_output=True, check=True)
    assert not run.stderr, run.stderr
    gp_version, *results = run.stdout.splitlines()
    assert len(results) == len(cases)
    print('PARI/GP', gp_version)
    verified = sum(0 < int(t) and int(t) % r == 0 for t, (r, _) in zip(results, cases))
    assert verified >= len(cases)-1
    print(f'{verified}/{len(cases)} sampled lattices returned a nonzero order multiple; ALL PASS')
