#!/usr/bin/env python3
"""Finite global Hilbert-symbol controls for scalar-square-to-conic decisions.

Run: python3 checks/local_square_conic.py

This accompanies claims/etale-square-to-conic-decision.md and the isolation
note log/2026-12-09-general-pzk-isolation.md.  Every conic decision below is a
PARI/GP nfhilbert call: without a prime argument it is the global
Hasse--Minkowski decision for X^2 - aY^2 - bZ^2 over the stated number field;
with a prime ideal it is the actual local Hilbert symbol.  The direct square
tests in Z/N and in O_K/N are exhaustive and use only the small fixture moduli.
The Hilbert computations never use the factorization of N except that the
fixtures themselves were chosen with known small factors.

Fixtures:
  * odd valuations, K=Q, including the repeated odd power 5^3;
  * the even-valuation baseline miss at N=5^2 and the tower Y^2=cN cure,
    including both a missed local root and a detected local root that is not
    a global root;
  * mixed multiplicities N=3*5^2 and N=3^4 with the exact 2-adic scale
    m=2^{v_2(e)};
  * nuisance primes dividing 2a (the prime 2 and odd q|a) checked over Q and
    over the quadratic extension Q(sqrt S);
  * K=Q(sqrt 5), split at 11 and inert at 3, where a rational nonsquare at
    the inert prime is a square in O_K/33;
  * the semiprime corollary with fixed (a,N)=(3,35): the cyclic cubic field
    Q[y]/(y^3-y^2-4y-1), V=2 selecting 7 and V=6 selecting 5, h lifted with
    h=3w mod 35 and h=35 mod 24; the full degree-12 fields are built and
    nfhilbert is called globally.
"""
from math import gcd, isqrt
import subprocess
import sys

GP = "gp"
SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53)


# ------------------------------------------------------------------ integers

def is_square_int(n):
    if n < 0:
        return False
    r = isqrt(n)
    return r * r == n


def is_square_mod_p(a, p):
    a %= p
    if a == 0:
        return True
    return pow(a, (p - 1) // 2, p) == 1


def is_mth_power_mod_p(x, m, p):
    x %= p
    if x == 0:
        return True
    return pow(x, (p - 1) // gcd(m, p - 1), p) == 1


def prime_factors(n):
    n = abs(n)
    out = set()
    d = 2
    while d * d <= n:
        while n % d == 0:
            out.add(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out.add(n)
    return out


def factor_trial(n):
    out = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            out.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def v2(n):
    e = 0
    while n % 2 == 0:
        n //= 2
        e += 1
    return e


def square_in_Z(N, a):
    a %= N
    return any((x * x - a) % N == 0 for x in range(N))


def square_in_OK5(N, a):
    """Exhaustive square test in O_K/N, K=Q(sqrt 5), O_K=Z[phi], phi^2=phi+1."""
    a %= N
    for x in range(N):
        for y in range(N):
            if (x * x + y * y - a) % N == 0 and (y * y + 2 * x * y) % N == 0:
                return True
    return False


# ---------------------------------------------------------------------- CRT

def crt_pair(r1, m1, r2, m2):
    if gcd(m1, m2) != 1:
        raise ValueError("CRT moduli are not coprime")
    k = ((r2 - r1) % m2) * pow(m1, -1, m2) % m2
    return r1 + m1 * k, m1 * m2


def solve_crt(residues):
    r, m = residues[0]
    for r2, m2 in residues[1:]:
        r, m = crt_pair(r % m, m, r2 % m2, m2)
    return r % m, m


def base_params(N, a):
    """Smallest positive S with S=1 mod N, S=N mod 8a, and S nonsquare."""
    s, M = solve_crt([(1, N), (N, 8 * a)])
    if s == 0:
        s = M
    while is_square_int(s):
        s += M
    assert s > 0 and s % N == 1 and s % (8 * a) == N % (8 * a)
    assert not is_square_int(s)
    return s


def tower_params(N, a, c):
    """a0=a mod N, a0=1 mod 8c; u=1 mod N, u=0 mod a0."""
    a0, _ = solve_crt([(a, N), (1, 8 * c)])
    if a0 == 0:
        a0 = 8 * c * N
    u, _ = solve_crt([(1, N), (0, a0)])
    if u == 0:
        u = N * a0
    assert a0 > 0 and a0 % N == a % N and a0 % (8 * c) == 1 % (8 * c)
    assert u > 1 and u % N == 1 % N and u % a0 == 0
    assert gcd(a0, N) == 1 and gcd(c, N) == 1
    return a0, u


def gpvec(xs):
    return "[" + ",".join(str(x) for x in xs) + "]"


def plist_for(*values):
    ps = set(SMALL_PRIMES)
    for v in values:
        ps |= prime_factors(v)
    return sorted(ps)


# -------------------------------------------------------- theory predictions

def baseline_decision(N, a, fvec):
    """Predicted baseline global symbol from the local tame symbols.

    fvec maps p|N to the residue degrees of the primes above p in the
    quadratic extension actually queried.  The local symbol at P is
    (a/p)^(e_P f_P); all other places are harmless by the S congruences.
    """
    for p, e in factor_trial(N):
        for f in fvec[p]:
            if e % 2 == 1 and f % 2 == 1 and not is_square_mod_p(a, p):
                return -1
    return 1


def tower_has_witness(N, a, c, m):
    """True iff a nonsquare at p survives the m-exact local root at p|N."""
    for p, e in factor_trial(N):
        if is_square_mod_p(a, p):
            continue
        if m != 2 ** v2(e):
            continue
        x = c * (N // p ** e)
        if is_mth_power_mod_p(x, m, p):
            return True
    return False


def tower_predicted_decision(N, a, c, m, direct_square):
    if direct_square:
        return 1
    return 0 if tower_has_witness(N, a, c, m) else 1


# ------------------------------------------------------------------ GP code

GP_PRELUDE = r"""
tower_fields(m,c,N,a0,u)={
  my(F=subst(x^m-c*N,x,y), fa=factor(F), res=[]);
  for(i=1,matsize(fa)[1],
    my(f=fa[i,1], nf=nfinit(f), S=Mod(u+(1-u)*y,f));
    my(roots=nfroots(nf, x^2-S));
    if(#roots,
      res=concat(res,[[nf,Mod(y,f)]])
    ,
      my(R=polresultant(f, z^2-(u+(1-u)*y), y));
      my(faR=factor(R));
      for(j=1,matsize(faR)[1],
        my(h=faR[j,1], nf2=nfinit(h), beta=Mod((z^2-u)/(1-u),h));
        res=concat(res,[[nf2,beta]])
      )
    )
  );
  res
};
tower_report(name,m,c,N,a,a0,u,plist)={
  my(fs=tower_fields(m,c,N,a0,u), dec=1, harmless=1, nonzero=1);
  print(name,".a0 ",a0);
  print(name,".u ",u);
  print(name,".ncomp ",#fs);
  for(k=1,#fs,
    my(nf=fs[k][1], beta=fs[k][2], g=nfhilbert(nf,a0,beta));
    if(u+(1-u)*beta==0, nonzero=0);
    print(name,".comp.",k," ",g);
    if(g!=1, dec=0);
    for(i=1,#plist,
      my(p=plist[i], pr=idealprimedec(nf,p), loc=[]);
      for(j=1,#pr, loc=concat(loc,[nfhilbert(nf,a0,beta,pr[j])]));
      print(name,".local.",k,".",p," ",loc);
      if(N%p==0,
        print(name,".Sres.",k,".",p," ",vector(#pr,j,nfmodpr(nf,lift(u+(1-u)*beta),pr[j])))
      );
      if(a0%p==0 && N%p!=0,
        print(name,".SBres.",k,".",p," ",vector(#pr,j,nfmodpr(nf,lift((u+(1-u)*beta)/beta),pr[j])))
      );
      if(N%p!=0, for(j=1,#loc, if(loc[j]!=1, harmless=0)))
    )
  );
  print(name,".decision ",dec);
  print(name,".harmless ",harmless);
  print(name,".nonzero ",nonzero);
};
base_report(name,S,a,N,plist)={
  my(L=nfinit(x^2-S), g=nfhilbert(L,a,N), harmless=1);
  print(name,".S ",S);
  print(name,".global ",g);
  for(i=1,#plist,
    my(p=plist[i], pr=idealprimedec(L,p), loc=[], fs=[]);
    for(j=1,#pr, loc=concat(loc,[nfhilbert(L,a,N,pr[j])]); fs=concat(fs,[pr[j].f]));
    print(name,".local.",p," ",loc);
    print(name,".f.",p," ",fs);
    print(name,".q.",p," ",hilbert(a,N,p));
    if(N%p!=0, for(j=1,#loc, if(loc[j]!=1, harmless=0)))
  );
  print(name,".harmless ",harmless);
};
mixed_report(name,d,S,a,N,plist)={
  my(P=polcompositum(x^2-d,x^2-S)[1], L=nfinit(P), g=nfhilbert(L,a,N), harmless=1);
  print(name,".S ",S);
  print(name,".global ",g);
  print(name,".qglobal ",nfhilbert(nfinit(x),a,N));
  for(i=1,#plist,
    my(p=plist[i], pr=idealprimedec(L,p), loc=[], fs=[]);
    for(j=1,#pr, loc=concat(loc,[nfhilbert(L,a,N,pr[j])]); fs=concat(fs,[pr[j].f]));
    print(name,".local.",p," ",loc);
    print(name,".f.",p," ",fs);
    if(N%p!=0, for(j=1,#loc, if(loc[j]!=1, harmless=0)))
  );
  print(name,".harmless ",harmless);
};
cubic_report(name,V,plist)={
  my(f=x^3-x^2-4*x-1);
  my(h=563+216*x+312*x^2);
  my(w=1+2*x-x^2);
  my(s=x^2-2*x-2, s2=subst(s,x,s), s3=subst(s2,x,s));
  my(K=nfinit(f));
  my(pr5=idealprimedec(K,5), pr7=idealprimedec(K,7));
  print(name,".V ",V);
  print(name,".discK ",K.disc);
  print(name,".K5f ",vector(#pr5,i,pr5[i].f));
  print(name,".K7f ",vector(#pr7,i,pr7[i].f));
  print(name,".sigma3 ",if(lift(Mod(s3-x,f))==0,1,0));
  print(name,".wrel ",if(lift(Mod(x*s,f)-Mod(w,f))==0,1,0));
  print(name,".w5 ",vector(#pr5,i,issquare(nfmodpr(K,w,pr5[i]))));
  print(name,".w7 ",vector(#pr7,i,issquare(nfmodpr(K,w,pr7[i]))));
  my(P=polcompositum(f, x^2-V)[1]);
  my(Py=subst(P,x,y));
  my(nf1=nfinit(Py));
  my(r=nfroots(nf1, f)[1]);
  my(h1=Mod(subst(h,x,lift(r)), Py));
  my(Rt=polresultant(Py, (t-y)^2-lift(h1), y));
  print(name,".degL ",poldegree(Rt));
  print(name,".irredL ",polisirreducible(Rt));
  my(nf2=nfinit(Rt), g=nfhilbert(nf2,3,35), harmless=1);
  print(name,".global ",g);
  for(i=1,#plist,
    my(p=plist[i], pr=idealprimedec(nf2,p), loc=[]);
    for(j=1,#pr, loc=concat(loc,[nfhilbert(nf2,3,35,pr[j])]));
    print(name,".local.",p," ",loc);
    if(p!=5 && p!=7, for(j=1,#loc, if(loc[j]!=1, harmless=0)))
  );
  print(name,".harmless ",harmless);
};
"""


def build_program():
    calls = []
    meta = {}

    # ---- base odd-valuation queries, K=Q
    base_fixtures = [
        ("base_35_2", 35, 2),
        ("base_35_11", 35, 11),
        ("base_25_2", 25, 2),
        ("base_125_2", 125, 2),
        ("base_125_6", 125, 6),
        ("base_5_3", 5, 3),
        ("base_15_7", 15, 7),
        ("base_15_13", 15, 13),
    ]
    for name, N, a in base_fixtures:
        S = base_params(N, a)
        plist = plist_for(N, a, S)
        direct = square_in_Z(N, a)
        meta[name] = dict(kind="base", N=N, a=a, S=S, direct=direct, plist=plist)
        calls.append(f'base_report("{name}",{S},{a},{N},{gpvec(plist)});')

    # ---- tower queries, K=Q
    tower_fixtures = [
        ("tower_25_c1", 2, 1, 25, 2),
        ("tower_25_c2", 2, 2, 25, 2),
        ("tower_25_c6", 2, 6, 25, 2),
        ("tower_25_a4_c2", 2, 2, 25, 4),
        ("tower_35_a11_c4", 2, 4, 35, 11),
        ("tower_75_m1", 1, 1, 75, 7),
        ("tower_75_m2_c1", 2, 1, 75, 7),
        ("tower_75_m2_c2", 2, 2, 75, 7),
        ("tower_81_m2", 2, 1, 81, 2),
        ("tower_81_m4", 4, 1, 81, 2),
    ]
    for name, m, c, N, a in tower_fixtures:
        a0, u = tower_params(N, a, c)
        plist = plist_for(N, a, c, a0)
        direct = square_in_Z(N, a)
        meta[name] = dict(kind="tower", N=N, a=a, m=m, c=c, a0=a0, u=u,
                          direct=direct, plist=plist)
        calls.append(f'tower_report("{name}",{m},{c},{N},{a},{a0},{u},{gpvec(plist)});')

    # ---- deterministic sweep of c for N=25
    for a in (2, 4):
        for c in range(1, 25):
            if gcd(c, 25) != 1:
                continue
            name = f"sweep_a{a}_c{c}"
            a0, u = tower_params(25, a, c)
            plist = plist_for(25, a, c, a0)
            direct = square_in_Z(25, a)
            meta[name] = dict(kind="sweep", N=25, a=a, m=2, c=c, a0=a0, u=u,
                              direct=direct, plist=plist)
            calls.append(f'tower_report("{name}",2,{c},25,{a},{a0},{u},{gpvec(plist)});')

    # ---- mixed splitting K=Q(sqrt 5), N=3*11
    mixed_fixtures = [
        ("mixed_33_5", 33, 5),
        ("mixed_33_2", 33, 2),
    ]
    for name, N, a in mixed_fixtures:
        S = base_params(N, a)
        plist = plist_for(N, a, S, 5)
        direct = square_in_OK5(N, a)
        meta[name] = dict(kind="mixed", N=N, a=a, S=S, direct=direct, plist=plist)
        calls.append(f'mixed_report("{name}",5,{S},{a},{N},{gpvec(plist)});')

    # ---- semiprime corollary: fixed (a,N)=(3,35), varying V
    for name, V in (("cubic_V2", 2), ("cubic_V6", 6)):
        plist = list(SMALL_PRIMES)
        meta[name] = dict(kind="cubic", V=V, plist=plist, direct=square_in_Z(35, 3))
        calls.append(f'cubic_report("{name}",{V},{gpvec(plist)});')

    program = GP_PRELUDE + "\n{\n" + "\n".join(calls) + "\n}\n"
    return program, meta


def run_gp(program, timeout=300):
    proc = subprocess.run([GP, "-fq"], input=program, text=True,
                          capture_output=True, timeout=timeout)
    if proc.returncode != 0:
        raise RuntimeError(f"gp failed ({proc.returncode})\nSTDERR:\n{proc.stderr}\nSTDOUT:\n{proc.stdout}")
    if "***" in proc.stderr or "***" in proc.stdout:
        raise RuntimeError(f"gp reported an error\nSTDERR:\n{proc.stderr}\nSTDOUT:\n{proc.stdout}")
    return proc.stdout


def parse_gp(text):
    out = {}
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if " " not in line:
            raise ValueError(f"unparsed gp line: {line!r}")
        key, value = line.split(" ", 1)
        value = value.strip()
        if value.startswith("["):
            xs = value.strip("[]").strip()
            out[key] = tuple(int(x) for x in xs.split(",")) if xs else ()
        else:
            out[key] = int(value)
    return out


# ------------------------------------------------------------------ checking

def main():
    program, meta = build_program()
    try:
        out = parse_gp(run_gp(program))
    except Exception as exc:  # noqa: BLE001 - report a clean finite-check failure
        print(f"FAIL: {exc}")
        return 1

    checks = []

    def want(key, expected):
        actual = out.get(key, "<missing>")
        checks.append((key, actual == expected, actual, expected))

    # ---- base queries: global decisions, local symbols, clean-up
    for name, data in meta.items():
        if data["kind"] != "base":
            continue
        N, a, S = data["N"], data["a"], data["S"]
        want(f"{name}.S", S)
        want(f"{name}.harmless", 1)
        checks.append((f"{name}.S_mod_N", S % N == 1, S % N, 1))
        S_over_N = S * pow(N, -1, 8 * a) % (8 * a)
        checks.append((f"{name}.S_over_N_mod_8a",
                       S_over_N == 1 % (8 * a), S_over_N, 1 % (8 * a)))
        fvec = {p: out[f"{name}.f.{p}"] for p in data["plist"]}
        predicted = baseline_decision(N, a, fvec)
        want(f"{name}.global", predicted)
        if data["direct"]:
            want(f"{name}.global", 1)
            # On a true square no local symbol may fail.
            for p in data["plist"]:
                want(f"{name}.local.{p}", tuple(1 for _ in out[f"{name}.local.{p}"]))
        # Hasse consistency: the global nfhilbert is the conjunction of the
        # computed local symbols at every prime that can contribute.
        local_one = all(x == 1 for p in data["plist"]
                        for x in out[f"{name}.local.{p}"])
        checks.append((f"{name}.global_matches_locals",
                       (out[f"{name}.global"] == 1) == local_one,
                       out[f"{name}.global"], local_one))

    # Specific odd-evaluation truth table.
    want("base_35_2.global", -1)
    want("base_35_11.global", 1)
    want("base_125_2.global", -1)
    want("base_125_6.global", 1)
    want("base_25_2.global", 1)          # even exponent: baseline miss
    want("base_5_3.global", -1)
    want("base_15_7.global", -1)
    want("base_15_13.global", -1)

    # Nonunit local vectors used in the text.
    want("base_35_2.local.5", (-1, -1))
    want("base_35_2.local.7", (1, 1))
    want("base_25_2.local.5", (1, 1))
    want("base_125_2.local.5", (-1, -1))
    want("base_5_3.local.5", (-1, -1))
    want("base_15_7.local.5", (-1, -1))
    want("base_15_13.local.5", (-1, -1))

    # Nuisance primes: nontrivial over Q, harmless over Q(sqrt S).
    want("base_5_3.q.3", -1)
    want("base_5_3.local.3", (1,))
    want("base_15_7.q.2", -1)
    want("base_15_7.local.2", (1,))
    want("base_15_13.q.13", -1)
    want("base_15_13.local.13", (1,))

    # ---- tower queries
    expected_ncomp = {
        "tower_25_c1": 2, "tower_25_c2": 1, "tower_25_c6": 1,
        "tower_25_a4_c2": 1, "tower_35_a11_c4": 1,
        "tower_75_m1": 1, "tower_75_m2_c1": 1, "tower_75_m2_c2": 1,
        "tower_81_m2": 2, "tower_81_m4": 3,
    }
    for name, data in meta.items():
        if data["kind"] != "tower":
            continue
        N, a, m, c = data["N"], data["a"], data["m"], data["c"]
        want(f"{name}.a0", data["a0"])
        want(f"{name}.u", data["u"])
        want(f"{name}.ncomp", expected_ncomp[name])
        want(f"{name}.harmless", 1)
        want(f"{name}.nonzero", 1)
        checks.append((f"{name}.a0_mod_N",
                       data["a0"] % N == a % N, data["a0"] % N, a % N))
        checks.append((f"{name}.a0_mod_8c",
                       data["a0"] % (8 * c) == 1, data["a0"] % (8 * c), 1))
        checks.append((f"{name}.u_mod_N",
                       data["u"] % N == 1, data["u"] % N, 1))
        checks.append((f"{name}.u_mod_a0",
                       data["u"] % data["a0"] == 0, data["u"] % data["a0"], 0))
        checks.append((f"{name}.a0_positive", data["a0"] > 0, data["a0"], ">0"))
        checks.append((f"{name}.u_gt_1", data["u"] > 1, data["u"], ">1"))
        checks.append((f"{name}.c_unit", gcd(c, N) == 1, gcd(c, N), 1))
        for p in prime_factors(N):
            for k in range(1, out[f"{name}.ncomp"] + 1):
                vals = out[f"{name}.Sres.{k}.{p}"]
                checks.append((f"{name}.S_mod_p.{k}.{p}",
                               all(x == 1 for x in vals), vals, "all 1"))
        for p in prime_factors(data["a0"]):
            if N % p == 0:
                continue
            for k in range(1, out[f"{name}.ncomp"] + 1):
                vals = out[f"{name}.SBres.{k}.{p}"]
                checks.append((f"{name}.S_over_beta_mod_p.{k}.{p}",
                               all(x == 1 for x in vals), vals, "all 1"))
        predicted = tower_predicted_decision(N, a, c, m, data["direct"])
        want(f"{name}.decision", predicted)
        if data["direct"]:
            # No query on a true square may report a nonsquare.
            for k in range(1, out[f"{name}.ncomp"] + 1):
                want(f"{name}.comp.{k}", 1)
        all_local_one = all(
            x == 1
            for k in range(1, out[f"{name}.ncomp"] + 1)
            for p in data["plist"]
            for x in out[f"{name}.local.{k}.{p}"]
        )
        checks.append((f"{name}.decision_matches_locals",
                       (out[f"{name}.decision"] == 1) == all_local_one,
                       out[f"{name}.decision"], all_local_one))

    # Even-prime baseline and exact-scale tower.
    want("tower_25_c1.comp.1", -1)
    want("tower_25_c1.comp.2", -1)
    want("tower_25_c1.decision", 0)
    want("tower_25_c1.local.1.5", (-1, -1))
    want("tower_25_c1.local.2.5", (-1, -1))

    want("tower_25_c2.comp.1", 1)        # c non-square mod 5: root missed
    want("tower_25_c2.decision", 1)
    want("tower_25_c2.local.1.5", (1, 1))
    checks.append(("tower_25_c2.c_bad_at_5",
                   not is_square_mod_p(2, 5), is_square_mod_p(2, 5), False))

    want("tower_25_c6.comp.1", -1)       # a square in Q_5: detected root
    checks.append(("tower_25_c6.c_good_at_5",
                   is_square_mod_p(6, 5), is_square_mod_p(6, 5), True))
    want("tower_25_c6.decision", 0)

    want("tower_25_c1.local.1.3", (1,))      # a0=3*59: second slot squared
    want("tower_25_c1.local.1.59", (1, 1))
    want("tower_25_c6.local.1.577", (1, 1))   # a0=577
    want("tower_25_a4_c2.decision", 1)        # true square through the tower
    want("tower_35_a11_c4.decision", 1)

    # Mixed multiplicities: m=1 misses the even prime, m=2 at the exact scale
    # detects it; the wrong c at the right scale misses.
    want("tower_75_m1.decision", 1)
    want("tower_75_m2_c1.decision", 1)
    want("tower_75_m2_c2.decision", 0)
    want("tower_75_m2_c2.local.1.5", (-1, -1, -1, -1))
    want("tower_75_m2_c2.local.1.7", (1, 1))
    want("tower_75_m2_c2.harmless", 1)

    want("tower_81_m2.decision", 1)
    want("tower_81_m2.comp.1", 1)
    want("tower_81_m2.comp.2", 1)
    want("tower_81_m4.decision", 0)
    want("tower_81_m4.comp.1", -1)
    want("tower_81_m4.comp.2", -1)
    want("tower_81_m4.comp.3", 1)        # one factor misses; all are tested
    want("tower_81_m4.local.3.3", (1, 1))
    want("tower_81_m4.local.2.3", (-1, -1))
    want("tower_81_m4.local.1.3", (-1, -1))

    # ---- sweep over c for N=25: compare each decision with the local criterion
    sweep_counts = {2: 0, 4: 0}
    for name, data in meta.items():
        if data["kind"] != "sweep":
            continue
        N, a, m, c = data["N"], data["a"], data["m"], data["c"]
        predicted = tower_predicted_decision(N, a, c, m, data["direct"])
        want(f"{name}.a0", data["a0"])
        want(f"{name}.u", data["u"])
        want(f"{name}.harmless", 1)
        want(f"{name}.nonzero", 1)
        want(f"{name}.decision", predicted)
        checks.append((f"{name}.a0_mod_N",
                       data["a0"] % N == a % N, data["a0"] % N, a % N))
        checks.append((f"{name}.a0_mod_8c",
                       data["a0"] % (8 * c) == 1, data["a0"] % (8 * c), 1))
        checks.append((f"{name}.u_mod_N",
                       data["u"] % N == 1, data["u"] % N, 1))
        checks.append((f"{name}.u_mod_a0",
                       data["u"] % data["a0"] == 0, data["u"] % data["a0"], 0))
        checks.append((f"{name}.a0_positive", data["a0"] > 0, data["a0"], ">0"))
        checks.append((f"{name}.u_gt_1", data["u"] > 1, data["u"], ">1"))
        checks.append((f"{name}.c_unit", gcd(c, N) == 1, gcd(c, N), 1))
        for p in prime_factors(N):
            for k in range(1, out[f"{name}.ncomp"] + 1):
                vals = out[f"{name}.Sres.{k}.{p}"]
                checks.append((f"{name}.S_mod_p.{k}.{p}",
                               all(x == 1 for x in vals), vals, "all 1"))
        for p in prime_factors(data["a0"]):
            if N % p == 0:
                continue
            for k in range(1, out[f"{name}.ncomp"] + 1):
                vals = out[f"{name}.SBres.{k}.{p}"]
                checks.append((f"{name}.S_over_beta_mod_p.{k}.{p}",
                               all(x == 1 for x in vals), vals, "all 1"))
        if predicted == 0:
            sweep_counts[a] += 1
    checks.append(("sweep_a2_detected", sweep_counts[2] == 10,
                   sweep_counts[2], 10))
    checks.append(("sweep_a4_detected", sweep_counts[4] == 0,
                   sweep_counts[4], 0))

    # ---- mixed K=Q(sqrt 5), N=33
    for name, data in meta.items():
        if data["kind"] != "mixed":
            continue
        N, a, S = data["N"], data["a"], data["S"]
        want(f"{name}.S", S)
        want(f"{name}.harmless", 1)
        fvec = {p: out[f"{name}.f.{p}"] for p in data["plist"]}
        predicted = baseline_decision(N, a, fvec)
        want(f"{name}.global", predicted)
        if data["direct"]:
            want(f"{name}.global", 1)
            for p in data["plist"]:
                want(f"{name}.local.{p}", tuple(1 for _ in out[f"{name}.local.{p}"]))
        local_one = all(x == 1 for p in data["plist"]
                        for x in out[f"{name}.local.{p}"])
        checks.append((f"{name}.global_matches_locals",
                       (out[f"{name}.global"] == 1) == local_one,
                       out[f"{name}.global"], local_one))

    want("mixed_33_5.global", 1)
    want("mixed_33_5.qglobal", -1)       # rational conic fails at 3
    want("mixed_33_5.local.3", (1, 1))
    want("mixed_33_5.local.11", (1, 1, 1, 1))
    want("mixed_33_2.global", -1)
    want("mixed_33_2.local.3", (1, 1))
    want("mixed_33_2.local.11", (-1, -1, -1, -1))

    # ---- semiprime corollary: fixed (a,N)=(3,35), degree 12 fields
    # h - 3w = 35*(16 + 6x + 9x^2), h - 35 = 24*(22 + 9x + 13x^2).
    h_coeff = (563, 216, 312)
    w_coeff = (1, 2, -1)
    for i, (hc, wc) in enumerate(zip(h_coeff, w_coeff)):
        checks.append((f"cubic.h_minus_3w.coeff{i}",
                       (hc - 3 * wc) % 35 == 0,
                       (hc - 3 * wc) % 35, 0))
        checks.append((f"cubic.h_minus_35.coeff{i}",
                       (hc - (35 if i == 0 else 0)) % 24 == 0,
                       (hc - (35 if i == 0 else 0)) % 24, 0))
    for V, p in ((2, 7), (2, 5), (6, 5), (6, 7)):
        checks.append((f"cubic.kronecker.V{V}.p{p}",
                       (is_square_mod_p(V, p) == (p == (7 if V == 2 else 5))),
                       is_square_mod_p(V, p), p == (7 if V == 2 else 5)))

    for name, V in (("cubic_V2", 2), ("cubic_V6", 6)):
        want(f"{name}.V", V)
        want(f"{name}.discK", 169)
        want(f"{name}.K5f", (1, 1, 1))
        want(f"{name}.K7f", (3,))
        want(f"{name}.sigma3", 1)
        want(f"{name}.wrel", 1)
        w5 = out[f"{name}.w5"]
        checks.append((f"{name}.w5_squares",
                       len(w5) == 3 and sorted(w5) == [0, 0, 1],
                       w5, (0, 0, 1)))
        want(f"{name}.w7", (1,))
        want(f"{name}.degL", 12)
        want(f"{name}.irredL", 1)
        want(f"{name}.harmless", 1)
        want(f"{name}.local.2", (1,))
        want(f"{name}.local.3", (1, 1) if V == 2 else (1,))
        # 2 and 3 are the nuisance primes 2a; both must be killed.
        for p in (2, 3):
            vals = out[f"{name}.local.{p}"]
            checks.append((f"{name}.local.{p}.all_one",
                           all(x == 1 for x in vals), vals, "all +1"))
        local_one = all(x == 1 for p in meta[name]["plist"]
                        for x in out[f"{name}.local.{p}"])
        checks.append((f"{name}.global_matches_locals",
                       (out[f"{name}.global"] == 1) == local_one,
                       out[f"{name}.global"], local_one))

    want("cubic_V2.global", 1)           # V=2 selects 7, w square at 7
    want("cubic_V2.local.7", (1, 1))
    want("cubic_V2.local.5", (1, 1, 1, 1, 1, 1))

    want("cubic_V6.global", -1)          # V=6 selects 5, w nonsquare there
    want("cubic_V6.local.7", (1, 1))
    v6_5 = out["cubic_V6.local.5"]
    checks.append(("cubic_V6.local.5.length", len(v6_5) == 10, len(v6_5), 10))
    checks.append(("cubic_V6.local.5.neg", sum(1 for x in v6_5 if x == -1) == 8,
                   sum(1 for x in v6_5 if x == -1), 8))
    checks.append(("cubic_V6.local.5.pos", sum(1 for x in v6_5 if x == 1) == 2,
                   sum(1 for x in v6_5 if x == 1), 2))

    # ---- explicit ground truth for the headline fixtures
    direct_truth = {
        "base_35_2": False, "base_35_11": True,
        "base_25_2": False, "base_125_6": True,
        "tower_81_m4": False, "tower_25_a4_c2": True,
        "mixed_33_5": True, "mixed_33_2": False,
    }
    for name, expected in direct_truth.items():
        checks.append((f"{name}.direct_square",
                       meta[name]["direct"] == expected,
                       meta[name]["direct"], expected))

    # ---- soundness: every NO is backed by a direct non-square
    for name, data in meta.items():
        if data["kind"] in ("base", "mixed", "cubic"):
            no = out[f"{name}.global"] == -1
        else:
            no = out[f"{name}.decision"] == 0
        if no:
            checks.append((f"{name}.no_false_nonsquare",
                           not data["direct"], data["direct"], False))

    # ------------------------------------------------------------- reporting
    failures = [c for c in checks if not c[1]]
    for key, ok, actual, expected in checks:
        if not ok:
            print(f"FAIL {key}: actual={actual!r} expected={expected!r}")
    print(f"{len(checks) - len(failures)}/{len(checks)} finite Hilbert-symbol checks passed"
          f" (PARI/GP {gp_version()})")
    if failures:
        return 1
    print("key global decisions (all from nfhilbert, not a local oracle):")
    for key in ("base_35_2.global", "base_35_11.global", "base_25_2.global",
                "tower_25_c1.decision", "tower_25_c2.decision",
                "tower_25_c6.decision", "tower_75_m2_c2.decision",
                "tower_81_m4.decision", "base_5_3.global",
                "mixed_33_5.global", "mixed_33_2.global",
                "cubic_V2.global", "cubic_V6.global"):
        print(f"  {key} = {out[key]}")
    print("every query agrees with the direct scalar-square reference when"
          " the local test is predicted to decide it; the documented baseline"
          " misses follow the tame-symbol formula and the exact m-scale tower.")
    return 0


def gp_version():
    try:
        return subprocess.check_output([GP, "--version-short"], text=True).strip()
    except Exception:  # noqa: BLE001
        return "unknown"


if __name__ == "__main__":
    sys.exit(main())
