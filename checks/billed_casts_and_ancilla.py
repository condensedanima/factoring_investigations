#!/usr/bin/env python3
"""Standalone finite checks for the billed-cast and qubit-ancilla note."""
from math import ceil, gcd, log2, pi, sqrt
from platform import python_version

import numpy as np


PAIRS = ((3, 5), (3, 7), (5, 7), (5, 11), (7, 11), (11, 13))
TOL = 2e-10


def close(a, b):
    err = float(np.max(np.abs(np.asarray(a) - np.asarray(b))))
    assert err < TOL, err
    return err


def root(n, a):
    return np.exp((2j * pi / n) * (np.asarray(a) % n))


def dft(a, axis, s=1):
    b = np.fft.ifft(a, axis=axis, norm="ortho")
    if s != 1:
        b = np.take(b, s * np.arange(a.shape[axis]) % a.shape[axis], axis=axis)
    return b


def reflect(n, u, v):
    x = np.arange(n)
    a = np.zeros((n, n), complex)
    a[(u - x) % n, x] = root(n, -v * x)
    return a


def cast(a, forward):
    q, n = a.shape
    x, y = np.ogrid[:q, :n]
    return a[x, (y - x) % n] if forward else a[(x - y) % q, y]


def reflection_checks():
    worst = mass = 0.
    for m, l in ((4, 3), (3, 4), (5, 8), (8, 5), (8, 4), (4, 8), (6, 9), (9, 6)):
        x, j = np.ogrid[:m, :l]
        f = root(l, x*j)
        vector = root(m*l+1, (x*l+j)**2) / sqrt(m*l)
        lhs = cast(vector, True)
        worst = max(worst, close(np.fft.fft(dft(vector, 1)*f, axis=1, norm="ortho"), lhs))
        for u in range(m):
            for s in range(l):
                for sig in (-1, 1):
                    phase = root(l, sig*(((u-x) % m)*((s-j) % l)-x*j))
                    rec = np.zeros((m, l), complex)
                    weight = 0.
                    for c, interval in ((u, x[:, 0] <= u), (u+m, x[:, 0] > u)):
                        a = interval * root(l, -sig*s*np.arange(m))
                        h = np.fft.fft(a)/m
                        rec += (np.fft.ifft(h)*m)[:, None] * root(l, sig*c*(s-j))
                        dist = np.abs((np.arange(m) + sig*m*s/l + m/2) % m - m/2)
                        envelope = np.minimum(1., .5 / np.maximum(dist, .001))
                        assert np.all(np.abs(h) <= envelope + TOL)
                        weight += np.sum(np.abs(h))
                    mass = max(mass, weight)
                    worst = max(worst, close(phase, rec))
                    # Ordinary Weyl (no reflection): the same two-interval bound.
                    ordinary = root(l, sig*(((x+u) % m)*((j+s) % l)-x*j))
                    rec.fill(0)
                    for c, interval in ((u, x[:, 0] < m-u), (u-m, x[:, 0] >= m-u)):
                        hs = np.fft.fft(interval*root(l,sig*s*np.arange(m)))/m
                        rec += (np.fft.ifft(hs)*m)[:,None]*root(l,sig*c*(j+s))
                    worst = max(worst,close(ordinary,rec))
        phases = sum(reflect(m, 0, v) for v in range(m))/m
        worst = max(worst, close(phases, np.diag([1]+[0]*(m-1))))
        # Even quadratic refinements e_(2m)(x^2) also preserve the basis.
        matrices = [reflect(m, u, v) for u in range(m) for v in range(m)]
        flat = np.array(matrices).reshape(m*m, -1)
        worst = max(worst, close(flat.conj() @ flat.T, m*np.eye(m*m)))
        z = np.arange(m)
        chirp = root(2*m if m % 2 == 0 else m, z*z)
        F = root(m, z[:, None]*z)/sqrt(m)
        for G in (F, np.diag(chirp)):
            for P in matrices:
                coeffs = flat.conj() @ (G@P@G.conj().T).ravel()/m
                worst = max(worst, close(np.max(abs(coeffs)), 1))
    print(f"reflection: 8 directed modulus pairs, both signs, max l1 {mass:.6f}, error {worst:.2e}")
    norms = []
    for m in (16,64,256,1024,4096):
        half = np.arange(m) < m//2
        coeff = abs(np.fft.fft(half)/m)
        h = np.arange(1,m,2)
        close(coeff[h],1/(m*np.sin(pi*h/m)))
        norms.append(2*sum(coeff))
    print("half-interval channel l1 (two distinct target frequencies): " +
          " ".join(f"{v:.6f}" for v in norms))


def readout_checks():
    worst = 0.
    max_mass = 0.
    for m in (4, 5, 6, 8):
        a = np.arange(m)
        for t in (0, 1, 2, 3):
            g = gcd(t, m)
            # Passive |0>: copy t*a to it, then Fourier-measure active a.
            j, z = np.ogrid[:m, :m]
            V = ((z[:, :, None] == (t*a) % m) * root(m, j[:, :, None]*a)/sqrt(m)).reshape(m*m, m)
            for u in range(m):
                for v in range(m):
                    P = reflect(m, u, v)
                    diag = np.sum((V@P)*V.conj(), axis=1).reshape(m, m)
                    expected = np.zeros_like(diag)
                    fixed = 0
                    for zz in sorted(set((t*a) % m)):
                        if (2*zz-t*u) % m:
                            continue
                        a0 = int(np.flatnonzero((t*a) % m == zz)[0])
                        for jj in range(g):
                            if (2*jj+v) % g:
                                continue
                            fixed += 1
                            nu = root(m, -(v+jj)*u+(v+2*jj)*a0)
                            expected[jj::g, zz] = g*nu/m
                    assert fixed <= gcd(m, 2)**2
                    worst = max(worst, close(diag, expected), close(abs(diag).sum(), fixed))
                    max_mass = max(max_mass, fixed)
    assert max_mass == 4  # nonfree commuting subgroup at M=4, t=2
    print(f"active/passive readout: sharp one-mode fixed-label mass {max_mass}, error {worst:.2e}")


def stabilizer_code_checks():
    worst = 0.
    for m,step in ((4,2),(6,2),(8,2),(8,4),(9,3)):
        x = np.arange(m)
        b0, v0 = 1, 2
        psi = ((x-b0) % step == 0)*root(m,v0*x)/sqrt(m//step)
        target = np.outer(psi,psi.conj())
        P0 = root(m,2*v0*b0)*reflect(m,2*b0,2*v0)
        F = root(m,x[:,None]*x)/sqrt(m)
        S = [(a,b,root(m,v0*a-b*b0)*np.roll(np.diag(root(m,b*x)),a,axis=0))
             for a in range(0,m,step) for b in range(0,m,m//step)]
        for ports in ((),((1,0),),((1,1),),((1,0),(0,1))):
            K = [D for a,b,D in S if all((a*z-b*y) % m == 0 for y,z in ports)]
            proj = sum(K)/len(K)
            worst = max(worst,close(sum(D@P0@proj for _,_,D in S)/len(S),target))
            Kp = [F@D@F.conj().T for D in K]
            T = [int(abs(D[:,0]).argmax()) for D in Kp]
            nT = len(set(T))
            for u in range(m):
                for v in range(m):
                    P = reflect(m,u,v)
                    direct = np.diag(P@(sum(Kp)/len(Kp)))
                    expect = np.zeros(m,complex)
                    for i in range(m):
                        t = (u-2*i) % m
                        if t in T and all(abs(D[i,i]-1)<TOL for j,D in zip(T,Kp) if j==0):
                            y = (i+t) % m
                            expect[i] = P[i,y]*Kp[T.index(t)][y,i]/nT
                    worst = max(worst,close(direct,expect))
                    assert sum(abs(expect)) <= 2+TOL  # B/T is cyclic here
    print(f"supplied nonfree stabilizers: coset expansion and terminal signed lifts, error {worst:.2e}")


def diag_cast_weights(a, l, sig, m):
    """Propagate reflection coefficients indexed by u,s,v,z for D=exp(sig*x*j/l)."""
    out = np.zeros_like(a)
    i = np.arange(m)
    for u in range(m):
        for s in range(l):
            for c, interval in ((u, i <= u), (u+m, i > u)):
                hs = np.fft.fft(interval*root(l, -sig*s*i))/m
                for h, coeff in enumerate(hs):
                    out[u, s] += (root(l, sig*c*s)*coeff *
                                  np.roll(a[u, s], (-h, sig*c), axis=(0, 1)))
    return out


def port_checks():
    # Full density reconstructed from the coefficient expansion. Alternate diagonal
    # casts with noncommuting native Fourier/chirp layers at even and odd moduli.
    m, l = 8, 5
    i, j = np.arange(m), np.arange(l)
    a = np.zeros((m,l,m,l), complex)
    a[0, 0] = 1/(m*l)
    psi = np.zeros((m,l), complex)
    psi[0, 0] = 1
    B = [np.array([reflect(n,u,v) for u in range(n) for v in range(n)]) for n in (m,l)]
    transforms = []
    for n, b in zip((m,l), B):
        z = np.arange(n)
        G = root(n, z[:, None]*z)/sqrt(n) * root(2*n if n%2 == 0 else n, z*z)
        f = b.reshape(n*n,-1)
        coeff = (G@b@G.conj().T).reshape(n*n,-1)@f.conj().T/n
        dest = abs(coeff).argmax(axis=1)
        transforms.append((G, dest, coeff[np.arange(n*n),dest]))
    worst = 0.
    for step in range(3):
        (G,d,w),(K,e,z) = transforms
        v = a.transpose(0,2,1,3).reshape(m*m,l*l)
        b = np.empty_like(v)
        b[np.ix_(d,e)] = v*w[:,None]*z
        a = b.reshape(m,m,l,l).transpose(0,2,1,3)
        psi = G@psi@K.T
        if step % 2 == 0:
            a = diag_cast_weights(a,l,1,m)
            psi *= root(l,i[:,None]*j)
        else:
            a = diag_cast_weights(a.transpose(1,0,3,2),m,-1,l).transpose(1,0,3,2)
            psi *= root(m,-i[:,None]*j)
        v = a.transpose(0,2,1,3).reshape(m*m,l*l)
        rho = (B[0].reshape(m*m,-1).T@v@B[1].reshape(l*l,-1)).reshape(m,m,l,l).transpose(0,2,1,3).reshape(m*l,m*l)
        worst = max(worst, close(rho, np.outer(psi.ravel(),psi.conj().ravel())))
    print(f"three interleaved directed cast channels: full density error {worst:.2e}")


def classes(p,q):
    return [[v for v in range(1,p*q) if pow(v,(p-1)//2,p)==s%p and pow(v,(q-1)//2,q)==s%q] for s in (1,-1)]


def mixed_experiments():
    print("alternating casts: N Q | mean native gcd(k=1,2,3) | class gap of half-XOR | full-word TV")
    for p,q in PAIRS:
        n = p*q
        Q = 1 << n.bit_length()
        x,y = np.ogrid[:Q,:n]
        gcd_flag = np.array([1 < gcd(i,n) < n for i in range(n)])
        means = []
        for mus in classes(p,q):
            laws = np.zeros((3,Q,n))
            for mu in mus:
                psi = np.zeros((Q,n),complex)
                psi[:,0] = 1/sqrt(Q)
                chirp = root(Q,3*x*x+x)*root(n,mu*(y*y+y))
                for k in range(3):
                    psi = dft(dft(chirp*cast(psi,k%2 == 0),0),1)
                    laws[k] += abs(psi)**2/len(mus)
            close(laws.sum(axis=(1,2)),np.ones(3))
            means.append(laws)
        av = (means[0]+means[1])/2
        diff = means[0]-means[1]
        flag = (x < Q//2) ^ (2*y < n)
        triples = [av[:,:,gcd_flag].sum(axis=(1,2)), abs(diff[:,flag].sum(axis=1)), abs(diff).sum(axis=(1,2))/2]
        print(f"{n:3} {Q:3} | " + " | ".join(" ".join(f"{v:.6f}" for v in s) for s in triples))
        counts = np.bincount(np.arange(Q)%n,minlength=n)
        schmidt = np.sqrt(counts/Q)
        close(np.sum(schmidt**2),1)
        assert 1/max(schmidt) >= sqrt(n/2)-TOL
    print("wrapped low bits and clean power graphs: N d billed-casts gcd(frequency) gcd(power tag) max fiber")
    for p,q in PAIRS:
        n = p*q
        Q = 1 << n.bit_length()
        m = Q.bit_length()-1
        d = ceil(log2(m))
        D = 1 << d
        x = np.arange(Q)
        tag = np.zeros(Q,int)
        for i in range(d):
            w = ((1 << (m-1-i))*x) % Q
            tag += (1<<i)*(((w%n+Q//2-((w+Q//2)%Q)%n)*pow(Q,-1,n))%n)
        close(tag,x % D)
        state = np.zeros((Q,n),complex)
        state[x,tag] = 1/sqrt(Q)
        law = abs(dft(state,0))**2
        comb = np.zeros((Q,n))
        comb[::Q//D,:D] = 1/(D*D)
        close(law,comb)
        powtag = np.array([pow(i,D,n) for i in range(n)])
        maxfiber = max(np.bincount(powtag,minlength=n))
        assert maxfiber <= D*D
        state.fill(0)
        state[x,powtag[x%n]] = root(n,2*x*x)/sqrt(Q)
        law2 = abs(dft(state,0))**2
        b = np.array([1 < gcd(i,n) < n for i in range(n)])
        g = law2[:,b].sum()
        close(g,np.mean(b[x%n]))
        freq = sum(law[i].sum() for i in range(Q) if 1 < gcd(i,n) < n)
        print(f"{n:3} {d} {2*d:5} {freq:.6f} {g:.6f} {maxfiber:3}")


def histories(m,s,mu):
    x,y = np.ogrid[:m,:m]
    base = root(m,s*(x*x+x*y+y*y))/m
    D = root(m,s*mu*x*x*y)
    D2 = root(m,s*x*y*y)
    def second(a):
        return D2*dft(a,0,s)
    return np.array([base,D*base,second(base),second(D*base)])


def gram(v, mask=None):
    v = v if mask is None else v[:,mask,:]
    v = v.reshape(4,-1)
    return v.conj()@v.T


def history_checks():
    print("qubit histories: N one-bus Pr(+,proper gcd), two-bus Pr(++), max CRT/Gram error")
    signs = np.array([[1,1,1,-1],[1,1,-1,1]])/sqrt(8)
    two = np.array([[1,(-1)**i,(-1)**j,(-1)**(i+j)] for i in range(2) for j in range(2)])/4
    for p,q in PAIRS:
        n = p*q
        worst = 0.
        for mu in (classes(p,q)[0][-1],classes(p,q)[1][0]):
            vn = histories(n,1,mu)
            vp = histories(p,pow(q,-1,p),mu)
            vq = histories(q,pow(p,-1,q),mu)
            Ap,Aq = gram(vp),gram(vq)
            Zp,Zq = gram(vp,[0]),gram(vq,[0])
            g = np.array([1<gcd(i,n)<n for i in range(n)])
            crt = Zp*Aq+Ap*Zq-2*Zp*Zq
            worst = max(worst,close(gram(vn),Ap*Aq),close(gram(vn,g),crt))
            for c in (signs,two):
                direct = (c@vn.reshape(4,-1)).reshape(-1,n,n)
                prob = (abs(direct)**2).sum(axis=(1,2))
                proper = (abs(direct[:,g,:])**2).sum(axis=(1,2))
                worst = max(worst,close(prob,np.diag(c@(Ap*Aq)@c.T)),close(proper,np.diag(c@crt@c.T)),close(sum(prob),1))
                if c is signs:
                    one_gcd = proper[0]
                else:
                    both_plus = prob[0]
            # Single square-add phase on a flat input has overlap 1/r at each prime.
            close(root(n,mu*np.arange(n)[:,None]**2*np.arange(n)).mean(),1/n)
        print(f"{n:3} {one_gcd:.7f} {both_plus:.7f} {worst:.2e}")


def field_checks():
    worst = 0.
    for r in (3,5,7,11):
        nonsq = next(i for i in range(1,r) if pow(i,(r-1)//2,r)==r-1)
        for m in (1,2):
            R = r**m
            v = np.arange(R)
            a,b = v%r,v//r
            def pack(x,y):
                return x%r+r*(y%r)
            def add(x,y):
                return pack(x%r+y%r,x//r+y//r)
            def neg(x):
                return pack(-(x%r),-(x//r))
            def scale(x,c):
                return pack(c*(x%r),c*(x//r))
            def sq(x):
                a,b = x%r,x//r
                return pack(a*a+nonsq*b*b,2*a*b)
            # All additive characters of F_r^m (s indexes the linear dual).
            chars = root(r,(a[:,None]*a+b[:,None]*b))
            for mu in (1,nonsq):
                sig = 1 if mu == 1 or m==2 else -1
                shift = (2+r if m==2 else 2) % R
                values = add(shift,add(scale(sq(v),mu)[:,None],neg(sq(v))))
                counts = np.bincount(values.ravel(),minlength=R)
                H = counts/R-1
                predicted = sig*((v==shift).astype(float)-1/R)
                worst = max(worst,close(H,predicted),close((chars@counts/R)[1:],sig*chars[1:,shift]),close(np.sum(H**2),1-1/R))
                # For every nontrivial character: the two normalized Gauss factors remove the half-power.
                gp = chars[:,scale(sq(v),mu)].sum(axis=1)/sqrt(R)
                gm = chars[:,sq(v)].sum(axis=1)/sqrt(R)
                worst = max(worst,close(gp[1:]*gm[1:].conj(),sig))
            # Cubic no-top example: for x != 0, x^2*y runs over the field.
            cubic = np.full(R,R-1,int); cubic[0] += R
            assert cubic.sum()==R*R
            worst = max(worst,close((chars@cubic/R**2)[1:],1/R))
    print(f"ordinary singleton fiber, squared-norm bound, Gauss dephasing: 8 fields, error {worst:.2e}")


def bus_checks():
    h = np.array([[1,1],[1,-1]],complex)/sqrt(2)
    ident = np.eye(2)
    X = np.fliplr(ident)
    def gate(a,g,axes):
        axes = tuple(axes)
        z = np.moveaxis(a,axes,range(len(axes)))
        z = (g@z.reshape(1<<len(axes),-1)).reshape(z.shape)
        return np.moveaxis(z,range(len(axes)),axes)
    def C(g):
        out = np.eye(4,dtype=complex)
        out[2:,2:] = g
        return out
    swap = np.eye(4)[[0,2,1,3]]
    print("one reused bus, t=0: M reverse-CNOT error | encoded order-4 comb mass | state error")
    for n in (15,35,77,143,1023):
        c = C(X)  # bus-controlled x -> 1-x
        phase = root(n,(n-1)//2)
        back = np.kron(h,ident)@np.diag([1,1,1,phase])@np.kron(h,ident)
        idealback = swap@c@swap
        eta = 2*np.sin(pi/(2*n))
        close(np.linalg.norm(back-idealback,2),eta)
        S = c@back@c
        close(np.linalg.norm(S-swap,2),eta)
        T = root(n,(n+4)//8)
        assert abs(T-np.exp(1j*pi/4)) <= pi/n+TOL
        assert abs(phase+1) <= pi/n+TOL
        def experiment(ideal):
            st = np.zeros((2,)*6,complex); st[(0,)*6]=1
            def H(s,i):
                if ideal:
                    return gate(s,h,[i])
                s = gate(s,S,[0,i]); s = gate(s,h,[0]); return gate(s,S.conj().T,[0,i])
            def cx(s,i,j):
                if ideal:
                    return gate(s,c,[i,j])
                s = gate(s,S,[0,i]); s = gate(s,c,[0,j]); return gate(s,S.conj().T,[0,i])
            for i in (1,2,3):
                st = H(st,i)
            # For 2 mod 15 the four orthogonal orbit tags are indexed by x mod 4.
            st = cx(cx(st,2,4),3,5)
            for i in range(1,4):
                st = H(st,i)
                for j in range(i+1,4):
                    angle = -1/(1<<(j-i+1))
                    ph = np.exp(2j*pi*angle) if ideal else root(n,round(n*angle))
                    st = gate(st,np.diag([1,1,1,ph]),[i,j])
            return st.swapaxes(1,3)
        a,b = experiment(False),experiment(True)
        mass = (abs(a)**2).sum(axis=(0,4,5)).ravel()
        bm = (abs(b)**2).sum(axis=(0,4,5)).ravel()
        close(bm,np.tile([.25,0],4))
        err = np.linalg.norm(a-b)
        assert err < 19*pi/n
        print(f"{n:4} {eta:.7f} {sum(mass[::2]):.7f} {err:.7f}")


def arithmetic_witnesses():
    print("arithmetic witnesses: N square derivative count | Shor base,order | graph expectation, max Pauli")
    for p,q in PAIRS:
        n = p*q
        Q = 1 << n.bit_length()
        for e in (2,4,8):
            f = np.array([pow(i,e,n) for i in range(n)])
            derivative = (np.roll(f,-1)-f) % n
            assert len(set(derivative))*(e-1)**2 >= n
            units = [i for i in range(n) if gcd(i,n) == 1]
            for h in units:
                fibers = np.bincount((np.roll(f,-h)-f)%n,minlength=n)
                assert max(fibers) <= (e-1)**2
                if e == 2:
                    close(fibers,np.ones(n))
            if e == 2:
                # The graph-restricted witness is a circulant adjacency divided by n.
                row = np.zeros(n); row[units] = 1/n
                close(max(abs(np.fft.fft(row))),len(units)/n)
                # For the conjugated input shift, each output-translation block
                # is an indicator of one x; its normalized Fourier l1 is one.
                close(sum(sum(abs(np.fft.fft(derivative == b)/n)) for b in range(n)),n)
        def order(a,m):
            b = a % m; o = 1
            while b != 1:
                b = b*a % m; o += 1
            return o
        base = max((a for a in range(2,n) if gcd(a*(a-1),n)==1),key=lambda a: order(a,n))
        o = order(base,n)
        tag = np.array([pow(base,i,n) for i in range(Q)])
        orders = (order(base,p),order(base,q))
        good = [h for h in range(1,Q//4+1) if all(h % d for d in orders)]
        expct = 2*sum(Q-h for h in good)/Q**2
        maxpauli = max(max(np.bincount((tag[h:]-tag[:-h])%n)) for h in good)/Q
        assert expct >= 1/32 and maxpauli <= ceil(Q/o)/Q
        assert len(set((tag[1:]-tag[:-1])%n)) == min(Q-1,o)
        print(f"{n:3} {n:3} | {base:3} {o:3} | {expct:.6f} {maxpauli:.6f}")


def main():
    print(f"CPython {python_version()}, NumPy {np.__version__}, deterministic tolerance {TOL:g}")
    reflection_checks()
    readout_checks()
    stabilizer_code_checks()
    port_checks()
    mixed_experiments()
    arithmetic_witnesses()
    history_checks()
    field_checks()
    bus_checks()
    print("PASS")


if __name__ == "__main__":
    main()
