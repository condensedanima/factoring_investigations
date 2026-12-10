"""Exact finite transcript controls for claims/mixed-square-prechallenge-pzk.md.

Run: python3 checks/mixed_square_prechallenge.py
Python >= 3.9, standard library only.  No randomness, no third-party packages,
no asymptotic inference: every count below is an exact integer over all coins
of the displayed finite instances.

Instance.  G=(Z/15Z)^* is non-cyclic of order 8 with square subgroup {1,4}.
The precommitment is C(e)=m^e g^s w^2.  With g=2, m=2 and m=4 both give the
same hiding image H=G^2<g>={1,2,4,8}, while m=7 and m=11 give disjoint H and
mH.  With g=4 the binding image H={1,4} has index four, so a binding
commitment can also have no opening at all; that case exercises the explicit
"uses zero if c has no opening" rule.  The response encoding is
D(b)=m_D^b u^2 with m_D=4 exactly hiding and m_D=7 binding.  All transcript
keys contain actual group elements, so real and simulated counters compare
values, never witness-dependent relabelings.

Checks
  * K=2 perfect witness indistinguishability for every pair of distinct
    representations of the same commitment, both jointly and at fixed
    challenge vectors; a same-coin control shows the responses themselves do
    move even though the transcript counters agree.
  * Special soundness from every accepting response pair at differing
    per-coordinate challenges; the extracted bit-vector opening is checked
    against c.  For binding commitments the extracted bit is unique; for
    hiding commitments both bit orientations occur.
  * Honest real views versus exact simulated conditional views for every
    allowed yes setup, every valid extracted opening e0, every honest
    first-stage prefix, and every map from D commitments to verifier messages
    (valid openings, invalid openings, abort, halt).  Counters are compared
    as exact integers and then aggregated with the prefix multiplicities.
  * Malformed precommitments with no C opening, false verifier knowledge
    proofs, non-unit precommitments, and proof rejection have explicit fixed
    or fallback behavior.  The no-mode setup C hides and D binds is checked
    separately as a soundness boundary, including a concrete failure of the
    yes-simulator equality, so the perfect-WI assertion is not extended to it.

Expected output after the interpreter version:
  MOD=15 units=8 squares=(1, 4)
  C m=2 g=2 hides H=(1, 2, 4, 8) openings=8 malformed=4
  C m=4 g=2 hides H=(1, 2, 4, 8) openings=8 malformed=4
  C m=7 g=2 binds H=(1, 2, 4, 8) openings=4 malformed=0
  C m=11 g=2 binds H=(1, 2, 4, 8) openings=4 malformed=0
  C m=7 g=4 binds H=(1, 4) openings=8 malformed=4
  C and D commitment laws: uniform images, exact hiding, disjoint binding, D bijection
  WI K=2: pairs=432 tables=160 transcript_trials=655360 per-challenge and joint counters exact; same-coin response movement=432 ({'distinct-exponent': 192, 'same-exponent': 240})
  special soundness: accepted (0,1) pairs=81920 (non-bit response pairs=76800), all extracted openings valid; malformed={(2, 2): 4, (4, 2): 4, (7, 4): 4}
  views: exact real=simulated comparisons=13576 aggregate_trials=34308096 cases=56 prefix-dependent-e0=36/147456 setups={('C-binds', 'D-binds'): 20, ('C-binds', 'D-hides'): 20, ('C-hides', 'D-hides'): 16}
  no-mode: no D commitment opens both bits; fixed-commitment best success=1/2; yes-simulator mismatches e0=0:671 e0=1:1295; forced invalid e0 mismatches=624
  soundness bound: gamma=1/2, t=3, (1-gamma/2)^t=27/64
  malformed treatment: malformed={(2, 2): 4, (4, 2): 4, (7, 4): 4} fallback=12 nonunits=(0, 3, 5, 6, 9, 10, 12) rejection=('reject-proof',)
  all checks passed
"""
from collections import Counter
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from platform import python_version


MOD = 15
UNITS = tuple(w for w in range(MOD) if gcd(w, MOD) == 1)
SQUARES = tuple(sorted({u * u % MOD for u in UNITS}))
BITS = tuple(product((0, 1), repeat=2))  # exponents of (m, g)
GENERATOR = 2
K_WI = 2
# (m, g): g=2 gives a binding image that covers G for m outside H, while
# g=4 is square, so a binding C can also have commitments with no opening.
C_CONFIGS = ((2, 2), (4, 2), (7, 2), (11, 2), (7, 4))


def inv(x):
    return pow(x, -1, MOD)


def order(u):
    x = 1
    for k in range(1, MOD + 1):
        x = x * u % MOD
        if x == 1:
            return k
    raise AssertionError('non-unit order')


EXPONENT = lcm(*(order(u) for u in UNITS))


def base_pow(bases, exps):
    result = 1
    for base, e in zip(bases, exps):
        result = result * pow(base, e, MOD) % MOD
    return result


def subgroup(gens):
    H = {1}
    frontier = [1]
    while frontier:
        new = []
        for x in frontier:
            for g in gens:
                y = x * g % MOD
                if y not in H:
                    H.add(y)
                    new.append(y)
        frontier = new
    return frozenset(H)


def c_openings(c, bases):
    """All bit-exponent openings (x,w) with a^x w^2 = c."""
    out = []
    for x in BITS:
        base = base_pow(bases, x)
        for w in UNITS:
            if base * w * w % MOD == c:
                out.append((x, w))
    return out


def d_commit(m_D, b, u):
    return pow(m_D, b, MOD) * u * u % MOD


def d_openings(m_D, d):
    return [(b, u) for b in (0, 1) for u in UNITS if d_commit(m_D, b, u) == d]


def proof_response(r, v, x, w, z, bases):
    if z == 0:
        return (r, v)
    rx = tuple((ri + xi) % 2 for ri, xi in zip(r, x))
    u = v * w % MOD
    for i, (ri, xi) in enumerate(zip(r, x)):
        if ri == 1 and xi == 1:
            u = u * bases[i] % MOD
    return (rx, u)


def proof_accepts(c, h, z, resp, bases):
    x, u = resp
    target = h * (c if z else 1) % MOD
    return base_pow(bases, x) * u * u % MOD == target


def first_stage_gate(c, h, z, resp, bases):
    """Fixed public terminal on a rejected verifier knowledge proof."""
    return ('proceed',) if proof_accepts(c, h, z, resp, bases) else ('reject-proof',)


def preimage_table(bases):
    """All exponent vectors modulo the group exponent, by represented element."""
    table = {}
    for rho in product(range(EXPONENT), repeat=len(bases)):
        table.setdefault(base_pow(bases, rho), []).append(rho)
    return table


def accepting_responses(h, c, z, pre, bases):
    """Every (exponent vector, unit) accepted for this first message and bit."""
    target = h * (c if z else 1) % MOD
    out = []
    for u in UNITS:
        y = target * inv(u * u % MOD) % MOD
        out.extend((rho, u) for rho in pre.get(y, ()))
    return out


def extract_c_opening(resp0, resp1, bases):
    """Extract from accepted responses for challenge zero and one."""
    (r, v), (rho, u) = resp0, resp1
    diff = tuple(b - a for a, b in zip(r, rho))
    x = tuple(d % 2 for d in diff)
    half = tuple((d - e) // 2 for d, e in zip(diff, x))
    unit = u * inv(v) % MOD
    for base, k in zip(bases, half):
        unit = unit * pow(base, k, MOD) % MOD
    return x, unit


def fallback_marker(c, bases):
    """The explicit boundary used when no C opening can be extracted."""
    return ('fallback-no-opening',) if not c_openings(c, bases) else ('direct',)


def honest_prefixes(c, bases):
    """Honest verifier first-stage transcripts with their exact multiplicities."""
    counter = Counter()
    for x, w in c_openings(c, bases):
        for r in BITS:
            for v in UNITS:
                h = base_pow(bases, r) * v * v % MOD
                for z in (0, 1):
                    counter[(h, z, proof_response(r, v, x, w, z, bases))] += 1
    return counter


def c_opening_bit(c, o, bases):
    """Public C-opening check; returns the opened bit or None."""
    if o is None or o[0] != 'open':
        return None
    _, x, u = o
    if any(bit not in (0, 1) for bit in x):
        return None
    if base_pow(bases, x) * u * u % MOD == c:
        return x[0]
    return None


def verifier_outcomes(c, bases):
    """All verifier messages a fixed-state branch can emit after seeing D."""
    ops = c_openings(c, bases)
    valid_bits = sorted({x[0] for x, _ in ops})
    outcomes = []
    for bit in valid_bits:
        x, u = min((x, w) for x, w in ops if x[0] == bit)
        outcomes.append(('open', x, u))
    for bit in (0, 1):
        chosen = None
        for x in BITS:
            if x[0] != bit:
                continue
            for u in UNITS:
                if base_pow(bases, x) * u * u % MOD != c:
                    chosen = ('open', x, u)
                    break
            if chosen is not None:
                break
        assert chosen is not None, 'invalid opening gadget'
        outcomes.append(chosen)
    outcomes.extend([('abort',), ('halt',)])
    return outcomes, valid_bits


def real_core_views(c, bases, m_D, b_real, f):
    """Honest real continuation counted over the prover's D unit."""
    views = Counter()
    d_hides = m_D in SQUARES
    root = next((s for s in UNITS if s * s % MOD == m_D), None) if d_hides else None
    for u in UNITS:
        d = d_commit(m_D, b_real, u)
        o = f[d]
        e = c_opening_bit(c, o, bases)
        if e is None:
            final = ('terminal',)
        else:
            if d_hides:
                u_open = u * pow(root, b_real - e, MOD) % MOD
            elif e == b_real:
                u_open = u
            else:
                final = ('terminal',)
                views[(d, o, final)] += 1
                continue
            assert d_commit(m_D, e, u_open) == d
            final = ('respond', u_open)
        views[(d, o, final)] += 1
    return views


def simulated_core_views(c, bases, m_D, e0, f):
    """Exact continuation after extracting e0, retained when the label is b."""
    views = Counter()
    for b in (0, 1):
        for u in UNITS:
            d = d_commit(m_D, b, u)
            o = f[d]
            e = c_opening_bit(c, o, bases)
            label = e if e is not None else e0
            if label != b:
                continue
            if e is not None:
                assert d_commit(m_D, b, u) == d
                final = ('respond', u)
            else:
                final = ('terminal',)
            views[(d, o, final)] += 1
    return views


def compare_all_behaviors(label, c, bases, m_D, b_real, e0, prefix_counter):
    """Compare real and retained-simulated counters for every branch function.

    With c and the first-stage prefix fixed, an arbitrary verifier branch is a
    map from the observed D commitment to one verifier message (valid opening,
    invalid opening, abort, or halt).  The product below enumerates all such
    maps; a randomized branch is a distribution over these maps, so equality
    for every map gives equality for every branch law.  The prefix is common to
    both sides and is retained in the aggregated view keys.
    """
    outcomes, valid_bits = verifier_outcomes(c, bases)
    assert e0 in valid_bits
    support = sorted({d_commit(m_D, b, u) for b in (0, 1) for u in UNITS})
    functions = len(outcomes) ** len(support)
    aggregate_real = Counter()
    aggregate_sim = Counter()
    comparisons = 0
    for choice in product(range(len(outcomes)), repeat=len(support)):
        f = dict(zip(support, [outcomes[i] for i in choice]))
        real = real_core_views(c, bases, m_D, b_real, f)
        sim = simulated_core_views(c, bases, m_D, e0, f)
        assert sum(real.values()) == len(UNITS)
        assert sum(sim.values()) == len(UNITS)
        assert real == sim, (label, c, m_D, b_real, e0, f, real, sim)
        comparisons += 1
        for prefix, weight in prefix_counter.items():
            for view, count in real.items():
                aggregate_real[(c, prefix) + view] += weight * count
            for view, count in sim.items():
                aggregate_sim[(c, prefix) + view] += weight * count
    assert aggregate_real == aggregate_sim, label
    return comparisons, sum(aggregate_real.values()), len(aggregate_real), functions


def wi_tables(c, x, w, bases, K):
    """Joint and per-fixed-challenge transcript counters for one witness."""
    coins = [(r, v) for r in BITS for v in UNITS]
    joint = Counter()
    by_z = {z: Counter() for z in product((0, 1), repeat=K)}
    for combo in product(coins, repeat=K):
        hs = tuple(base_pow(bases, r) * v * v % MOD for r, v in combo)
        for z in product((0, 1), repeat=K):
            resp = tuple(
                proof_response(r, v, x, w, zz, bases)
                for (r, v), zz in zip(combo, z)
            )
            joint[(hs, z, resp)] += 1
            by_z[z][(hs, resp)] += 1
    return joint, by_z


def wi_check(K):
    """Exhaustive perfect-WI counters for all distinct representations."""
    pairs = 0
    table_count = 0
    table_trials = 0
    moved = 0
    by_mode = Counter()
    for m, g in C_CONFIGS:
        bases = (m, g)
        for c in UNITS:
            ops = c_openings(c, bases)
            if not ops:
                continue
            tables = {}
            for x, w in ops:
                table = wi_tables(c, x, w, bases, K)
                assert len(table[0]) == sum(table[0].values())  # bijective coins
                tables[(x, w)] = table
                table_count += 1
                table_trials += sum(table[0].values())
            reps = list(ops)
            for i in range(len(reps)):
                for j in range(i + 1, len(reps)):
                    (xi, wi), (xj, wj) = reps[i], reps[j]
                    joint_i, byz_i = tables[(xi, wi)]
                    joint_j, byz_j = tables[(xj, wj)]
                    assert joint_i == joint_j, (m, c, xi, wi, xj, wj)
                    for z in byz_i:
                        assert byz_i[z] == byz_j[z], (m, c, xi, wi, xj, wj, z)
                    pairs += 1
                    by_mode['distinct-exponent' if xi != xj else 'same-exponent'] += 1
                    # Same coin, same challenge, different response values:
                    # the counters agree despite this local movement.
                    coin = (BITS[0], UNITS[0])
                    z = tuple(1 for _ in range(K))
                    resp_i = tuple(proof_response(r, v, xi, wi, zz, bases)
                                   for (r, v), zz in zip((coin,) * K, z))
                    resp_j = tuple(proof_response(r, v, xj, wj, zz, bases)
                                   for (r, v), zz in zip((coin,) * K, z))
                    if resp_i != resp_j:
                        moved += 1
    return pairs, table_count, table_trials, moved, by_mode


def special_soundness():
    """Exhaust all accepted response pairs at differing per-coordinate challenges.

    Two K=2 transcripts with different challenge vectors differ in at least one
    coordinate, and extraction uses one such coordinate.  Therefore enumerating
    every accepting (z=0,z=1) response pair for every first message is
    exhaustive for the extraction statement, including integer responses.
    """
    total_pairs = 0
    nonbit_pairs = 0
    malformed = Counter()
    for m, g in C_CONFIGS:
        bases = (m, g)
        pre = preimage_table(bases)
        h_support = sorted({base_pow(bases, r) * v * v % MOD
                            for r in BITS for v in UNITS})
        split = (m not in subgroup((*SQUARES, g)))
        for c in UNITS:
            ops = c_openings(c, bases)
            valid_bits = sorted({x[0] for x, _ in ops})
            pairs = 0
            extracted = set()
            for h in h_support:
                r0 = accepting_responses(h, c, 0, pre, bases)
                r1 = accepting_responses(h, c, 1, pre, bases)
                for resp1 in r1:
                    assert h == (base_pow(bases, resp1[0]) * resp1[1] * resp1[1]
                                 % MOD) * inv(c) % MOD
                for resp0 in r0:
                    for resp1 in r1:
                        if (any(e not in (0, 1) for e in resp0[0])
                                or any(e not in (0, 1) for e in resp1[0])):
                            nonbit_pairs += 1
                        x, unit = extract_c_opening(resp0, resp1, bases)
                        assert base_pow(bases, x) * unit * unit % MOD == c
                        assert all(bit in (0, 1) for bit in x)
                        extracted.add(x[0])
                        pairs += 1
            total_pairs += pairs
            if ops:
                assert extracted == set(valid_bits), (m, c, extracted, valid_bits)
                if split:
                    assert len(valid_bits) == 1
                else:
                    assert valid_bits == [0, 1]
            else:
                assert pairs == 0
                malformed[(m, g)] += 1
                for h1 in h_support:
                    for h2 in h_support:
                        hs = (h1, h2)
                        assert accepting_responses(h1, c, 1, pre, bases) == []
                        assert accepting_responses(h2, c, 1, pre, bases) == []
                        # Only the all-zero challenge vector can be accepted,
                        # and its z=0 responses really do pass the public check.
                        accepting_vectors = []
                        for z in product((0, 1), repeat=2):
                            lists = [accepting_responses(hj, c, z[j], pre, bases)
                                     for j, hj in enumerate(hs)]
                            if all(lists):
                                accepting_vectors.append(z)
                        assert accepting_vectors == [(0, 0)]
                        firsts = [accepting_responses(hj, c, 0, pre, bases)[0]
                                  for hj in hs]
                        for hj, zz, resp in zip(hs, (0, 0), firsts):
                            assert proof_accepts(c, hj, zz, resp, bases)
    assert nonbit_pairs > 0
    return total_pairs, nonbit_pairs, malformed


def allowed_view_checks():
    """Exhaustive honest-real versus retained-simulated view counters."""
    checks = 0
    aggregate_trials = 0
    cases = []
    for m, g in C_CONFIGS:
        bases = (m, g)
        H = subgroup((*SQUARES, g))
        c_binds = m not in H
        for c in UNITS:
            ops = c_openings(c, bases)
            if not ops:
                continue
            valid_bits = sorted({x[0] for x, _ in ops})
            prefix = honest_prefixes(c, bases)
            for h, z, resp in prefix:
                assert proof_accepts(c, h, z, resp, bases)
            b_real = valid_bits[0] if c_binds else 0
            for m_D in (4, 7):
                d_binds = m_D not in SQUARES
                if c_binds or not d_binds:  # allowed yes setups
                    for e0 in valid_bits:
                        nfun, ntrials, nviews, functions = compare_all_behaviors(
                            'C-%s D-%s' % ('binds' if c_binds else 'hides',
                                           'binds' if d_binds else 'hides'),
                            c, bases, m_D, b_real, e0, prefix)
                        checks += nfun
                        aggregate_trials += ntrials
                        cases.append((m, c, c_binds, m_D, d_binds, e0,
                                      len(prefix), functions, nviews))
    return checks, aggregate_trials, cases


def prefix_dependent_e0_check():
    """Let e0 depend on the first-stage prefix, not just on c."""
    m, g = 2, GENERATOR
    bases = (m, g)
    c = 1
    prefix = honest_prefixes(c, bases)
    valid_bits = sorted({x[0] for x, _ in c_openings(c, bases)})
    assert valid_bits == [0, 1]
    # h in H={1,2,4,8}; parity selects both orientations across the prefixes.
    rule = lambda prefix_key: prefix_key[0] % 2
    assert {rule(p) for p in prefix} == {0, 1}
    outcomes, _ = verifier_outcomes(c, bases)
    support = sorted({d_commit(4, b, u) for b in (0, 1) for u in UNITS})
    aggregate_real = Counter()
    aggregate_sim = Counter()
    comparisons = 0
    for choice in product(range(len(outcomes)), repeat=len(support)):
        f = dict(zip(support, [outcomes[i] for i in choice]))
        real = real_core_views(c, bases, 4, 0, f)
        assert sum(real.values()) == len(UNITS)
        by_e0 = {e0: simulated_core_views(c, bases, 4, e0, f)
                 for e0 in valid_bits}
        for e0, sim in by_e0.items():
            assert sum(sim.values()) == len(UNITS)
        for prefix_key, weight in prefix.items():
            for view, count in real.items():
                aggregate_real[(c, prefix_key) + view] += weight * count
            sim = by_e0[rule(prefix_key)]
            for view, count in sim.items():
                aggregate_sim[(c, prefix_key) + view] += weight * count
        comparisons += 1
    assert aggregate_real == aggregate_sim
    return comparisons, sum(aggregate_real.values())


def no_mode_and_boundary():
    """Exact no-mode count, a concrete mismatch, and the stated soundness bound."""
    # C hides and D binds: no D commitment has openings to both bits.
    m_D = 7
    both = 0
    bits_per_d = {}
    for d in UNITS:
        bits = {b for b, _ in d_openings(m_D, d)}
        bits_per_d[d] = bits
        if len(bits) == 2:
            both += 1
    assert both == 0
    max_bits = max(len(bits) for bits in bits_per_d.values())
    assert max_bits == 1
    success_pairs = sum(len(bits) for bits in bits_per_d.values())
    assert success_pairs == 4  # four image commitments, each answers one bit
    assert Fraction(max_bits, 2) == Fraction(1, 2)
    # D=4 hides: both bits open over a square commitment.
    for d in SQUARES:
        assert {b for b, _ in d_openings(4, d)} == {0, 1}
    # Concrete mismatch of the yes-simulator on the disallowed setup.
    bases = (2, GENERATOR)
    c = 1
    outcomes, valid_bits = verifier_outcomes(c, bases)
    support = sorted({d_commit(m_D, b, u) for b in (0, 1) for u in UNITS})
    mismatches = Counter()
    for e0 in valid_bits:
        for choice in product(range(len(outcomes)), repeat=len(support)):
            f = dict(zip(support, [outcomes[i] for i in choice]))
            real = real_core_views(c, bases, m_D, 0, f)
            sim = simulated_core_views(c, bases, m_D, e0, f)
            if real != sim:
                mismatches[e0] += 1
    assert mismatches[0] > 0 and mismatches[1] > 0
    # Forced invalid extracted bit on a binding C must not be accepted as a
    # valid simulation label.
    bases_bind = (7, GENERATOR)
    c_bind = 1  # valid C opening has bit zero
    assert c_opening_bit(c_bind, ('open', (0, 0), 1), bases_bind) == 0
    forced_bad = 0
    outcomes_bind, _ = verifier_outcomes(c_bind, bases_bind)
    support_bind = sorted({d_commit(m_D, b, u) for b in (0, 1) for u in UNITS})
    for choice in product(range(len(outcomes_bind)), repeat=len(support_bind)):
        f = dict(zip(support_bind, [outcomes_bind[i] for i in choice]))
        real = real_core_views(c_bind, bases_bind, m_D, 0, f)
        sim = simulated_core_views(c_bind, bases_bind, m_D, 1, f)
        if real != sim:
            forced_bad += 1
    assert forced_bad > 0
    # Stated aggregate bound with an explicit gamma and t, exact integers.
    gamma = Fraction(1, 2)
    t = 3
    per_round = 1 - gamma / 2
    bound = per_round ** t
    assert per_round == Fraction(3, 4) and bound == Fraction(27, 64)
    assert (2 * gamma.denominator - gamma.numerator) ** t == 27
    assert (2 * gamma.denominator) ** t == 64
    return mismatches, forced_bad, bound


def malformed_treatment():
    """No-opening precommitments, false proofs, non-units, proof rejection."""
    malformed = Counter()
    fallback = 0
    for m, g in C_CONFIGS:
        bases = (m, g)
        H = subgroup((*SQUARES, g))
        c_binds = m not in H
        for c in UNITS:
            if c_openings(c, bases):
                continue
            malformed[(m, g)] += 1
            # The honest prover's rule is zero when c has no C opening,
            # whether C hides or C binds with an image gap.
            assert c_openings(c, bases) == []
            if c_binds:
                assert c not in H
                assert c not in {m * h % MOD for h in H}
            b_real = 0
            for u in UNITS:
                assert d_commit(4, b_real, u) == u * u % MOD
            outcomes, valid_bits = verifier_outcomes(c, bases)
            assert valid_bits == []
            for o in outcomes:
                if o[0] == 'open':
                    assert c_opening_bit(c, o, bases) is None
            # With no valid verifier opening, every real branch ends without
            # a response, whichever D unit, D mode, or invalid opening is used.
            for m_D in (4, 7):
                support = sorted({d_commit(m_D, b, u)
                                  for b in (0, 1) for u in UNITS})
                for pick in (outcomes[0], ('abort',), ('halt',)):
                    f = {d: pick for d in support}
                    real = real_core_views(c, bases, m_D, b_real, f)
                    assert all(final == ('terminal',) for _, _, final in real)
            # A false knowledge proof can answer only the all-zero challenge
            # vector; the accepted prefix reaches the explicit fallback branch,
            # never an e0-retention branch.
            h_support = sorted({base_pow(bases, r) * v * v % MOD
                                for r in BITS for v in UNITS})
            h = h_support[0]
            zero_resp = accepting_responses(h, c, 0, preimage_table(bases), bases)[0]
            assert proof_accepts(c, h, 0, zero_resp, bases)
            assert c_openings(c, bases) == []
            assert fallback_marker(c, bases) == ('fallback-no-opening',)
            fallback += 1
    assert malformed == Counter({(2, 2): 4, (4, 2): 4, (7, 4): 4})
    # Non-unit precommitments are rejected at the public membership gate.
    def membership_gate(c):
        return ('group',) if c in UNITS else ('reject-membership',)

    nonunits = tuple(c for c in range(MOD) if gcd(c, MOD) != 1)
    assert nonunits and all(membership_gate(c) == ('reject-membership',)
                            for c in nonunits)
    assert all(membership_gate(c) == ('group',) for c in UNITS)
    # A rejected verifier proof has one fixed terminal behavior, independent of
    # which representation the verifier might have had.
    c = 1
    bases = (2, GENERATOR)
    good = ((0, 0), 1)
    bad = ((0, 0), 2)
    assert proof_accepts(c, 1, 0, good, bases)
    assert not proof_accepts(c, 1, 0, bad, bases)
    rejection = first_stage_gate(c, 1, 0, bad, bases)
    assert rejection == ('reject-proof',)
    assert first_stage_gate(c, 1, 0, good, bases) == ('proceed',)
    # The rejection marker is public and therefore the same for every c and
    # every representation: no witness or bit is consulted on this branch.
    for c2 in (1, 2, 4, 8):
        assert first_stage_gate(c2, 1, 0, bad, bases) == rejection
    return malformed, fallback, nonunits, rejection


def commitment_laws():
    """Exact uniformity, hiding equality, disjointness, and D bijection."""
    for m, g in C_CONFIGS:
        bases = (m, g)
        H = subgroup((*SQUARES, g))
        dists = []
        for e in (0, 1):
            counts = Counter()
            for s in (0, 1):
                for w in UNITS:
                    counts[base_pow(bases, (e, s)) * w * w % MOD] += 1
            dists.append(counts)
        if m in H:
            assert dists[0] == dists[1]
            assert set(dists[0]) == set(H)
            assert len(set(dists[0].values())) == 1
        else:
            mH = {m * h % MOD for h in H}
            assert set(dists[0]) == set(H)
            assert set(dists[1]) == mH
            assert set(dists[0]).isdisjoint(dists[1])
            assert all(len(set(d.values())) == 1 for d in dists)
    for m_D in (4, 7):
        dists = []
        for b in (0, 1):
            dists.append(Counter(d_commit(m_D, b, u) for u in UNITS))
        if m_D in SQUARES:
            assert dists[0] == dists[1]
            root = next(s for s in UNITS if s * s % MOD == m_D)
            for d in dists[0]:
                opens0 = [u for b, u in d_openings(m_D, d) if b == 0]
                opens1 = [u for b, u in d_openings(m_D, d) if b == 1]
                assert sorted(opens1) == sorted(u * inv(root) % MOD for u in opens0)
                assert len(set(opens0)) == len(opens0) == len(opens1)
        else:
            assert set(dists[0]).isdisjoint(dists[1])
            assert all(len(set(d.values())) == 1 for d in dists)
            for d in UNITS:
                assert len({b for b, u in d_openings(m_D, d)}) <= 1
    return 'C and D commitment laws: uniform images, exact hiding, disjoint binding, D bijection'


def encoding_facts():
    """Print and check the mode/image facts used by every later section."""
    lines = []
    for m, g in C_CONFIGS:
        bases = (m, g)
        H = subgroup((*SQUARES, g))
        hides = m in H
        counts = Counter()
        malformed = 0
        for c in UNITS:
            ops = c_openings(c, bases)
            if ops:
                counts[len(ops)] += 1
            else:
                malformed += 1
        assert len(counts) == 1
        n_open = next(iter(counts))
        mH = {m * h % MOD for h in H}
        if hides:
            assert m in H
            assert mH == set(H)
            assert malformed == len(UNITS) - len(H)
        else:
            assert m not in H
            assert H.isdisjoint(mH)
            assert malformed == len(UNITS) - len(H) - len(mH)
        lines.append(
            'C m=%d g=%d %s H=%s openings=%d malformed=%d'
            % (m, g, 'hides' if hides else 'binds',
               tuple(sorted(H)), n_open, malformed)
        )
    return lines


def main():
    print('Python', python_version())
    print('MOD=%d units=%d squares=%s' % (MOD, len(UNITS), SQUARES))
    for line in encoding_facts():
        print(line)
    print(commitment_laws())
    pairs, table_count, table_trials, moved, by_mode = wi_check(K_WI)
    print('WI K=%d: pairs=%d tables=%d transcript_trials=%d '
          'per-challenge and joint counters exact; same-coin response movement=%d (%s)'
          % (K_WI, pairs, table_count, table_trials, moved,
             dict(sorted(by_mode.items()))))
    s_pairs, nonbit_pairs, malformed = special_soundness()
    print('special soundness: accepted (0,1) pairs=%d (non-bit response pairs=%d), '
          'all extracted openings valid; malformed=%s'
          % (s_pairs, nonbit_pairs, dict(sorted(malformed.items()))))
    checks, aggregate_trials, cases = allowed_view_checks()
    by_setup = Counter()
    for m, c, c_binds, m_D, d_binds, e0, nprefix, functions, nviews in cases:
        by_setup[('C-%s' % ('binds' if c_binds else 'hides'),
                  'D-%s' % ('binds' if d_binds else 'hides'))] += 1
    dep_checks, dep_trials = prefix_dependent_e0_check()
    print('views: exact real=simulated comparisons=%d aggregate_trials=%d '
          'cases=%d prefix-dependent-e0=%d/%d setups=%s'
          % (checks, aggregate_trials, len(cases), dep_checks, dep_trials,
             dict(sorted(by_setup.items()))))
    mismatches, forced_bad, bound = no_mode_and_boundary()
    print('no-mode: no D commitment opens both bits; fixed-commitment best '
          'success=1/2; yes-simulator mismatches e0=0:%d e0=1:%d; '
          'forced invalid e0 mismatches=%d'
          % (mismatches[0], mismatches[1], forced_bad))
    print('soundness bound: gamma=1/2, t=3, (1-gamma/2)^t=%s' % bound)
    malformed, fallback, nonunits, rejection = malformed_treatment()
    print('malformed treatment: malformed=%s fallback=%d nonunits=%s '
          'rejection=%s'
          % (dict(sorted(malformed.items())), fallback, nonunits, rejection))
    print('all checks passed')


if __name__ == '__main__':
    main()
