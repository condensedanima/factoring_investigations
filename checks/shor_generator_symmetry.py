"""python3 checks/shor_generator_symmetry.py; fixed periods, group words and seeds below.
Expect the Fourier-orbit identities, hostile shifted words and rational candidate tests to pass.
This tests a theorem's finite identities, not the existence of a factoring-useful predictor.
"""
from math import gcd
from fractions import Fraction
from random import Random
from sys import version
import numpy as np


def controls(r, s, H, D=7, W=2):
    Q = 2*H
    assert H < s*r <= 3*H/2
    rng = Random(1701+r)
    indices = np.arange(r)
    # Even a word depending on the reference generator is allowed if the same
    # lookup table is used for all subsequently sampled generators.
    F = np.array([[rng.choice((-1,1)) for _ in indices] for _ in range(s)])
    energy = np.zeros((s,r))
    base = np.abs(np.fft.fft(F, axis=1)/r)**2
    units = [u for u in range(1,r) if gcd(u,r)==1]
    beta = Fraction(s*s*r,Q)
    for u in units:
        test = 0j
        freq = 0j
        for c in range(s):
            shift = (u*u+3*c) % r
            word = F[c,(u*(indices+shift))%r]
            ft = np.fft.fft(word)/r
            energy[c] += np.abs(ft)**2/len(units)
            j = np.arange((H+s-1-c)//s)
            osc = np.exp(2j*np.pi*(float(beta)*j+s*r*c/Q))
            test += np.dot(word[:len(j)],osc)/H
            kernel = np.fft.ifft(np.pad(osc,(0,r-len(j))))*r
            freq += np.dot(ft,kernel)/H
        assert abs(test-freq) < 1e-11
    for k in range(r):
        orbit = sorted({(k*u)%r for u in units})
        assert np.max(np.abs(energy[:,k]-np.mean(base[:,orbit],axis=1))) < 1e-12
        assert all(energy[:,k] <= 1/len(orbit)+1e-12)
    small = [k for k in range(r) if r//gcd(k,r)<=D]
    def circ(k):
        rem = (r*beta-k)%r
        return min(rem, r-rem)
    distance = min(map(circ,small))
    hits = [Fraction(t*Q,s*s*d) for d in range(1,D+1) for t in range(-d,4*d+1)
            if abs(r-Fraction(t*Q,s*s*d))<=2*W+1]
    if distance<=W:
        assert hits or r<=4*W
    print(f'r={r} s={s} H={H}: all {len(units)} generators; low-order distance {float(distance):.4f}, near={distance<=W}')
    return distance<=W


if __name__=='__main__':
    print('Python',version.split()[0],'NumPy',np.__version__)
    outcomes = [controls(*case) for case in [(3,1,2), (7,3,16), (81,1,64), (245,3,512), (383,1,256)]]
    assert any(outcomes) and not all(outcomes)
    print('ALL PASS')
