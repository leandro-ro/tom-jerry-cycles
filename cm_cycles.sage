# SageMath implementation of Algorithms 3.1, 3.1' and 3.9 of
#
#   K. Rubin, A. Silverberg. Choosing the correct elliptic curve in the CM
#   method. Mathematics of Computation 79 (2010), 545-561.
#
# following the authors' original PARI/GP code at
# https://www.math.uci.edu/~asilverb/bibliography/CMmethod.html as reference.
# We verify the correctness of this script through re-running Example 6.2 from Rubin et al.
#
# Input:  a squarefree positive integer d = 3 (mod 4), d != 3, and
#         half-integers u, v such that p := u^2 + d*v^2 is prime.
# Output: an elliptic curve over F_p with exactly p + 1 - 2u points.

import json
import os

proof.all(True)

pollist = {}  # cache for class polynomials

# root of A x^2 + B x + C in the complex upper half plane
def zz(qf, bits):
    A, B, C = qf
    CF = ComplexField(bits)
    return (-B + CF(B**2 - 4*A*C).sqrt()) / (2*A)  # principal sqrt has imag > 0

# numerical value of the class invariant gamma_3(zz(qf))*sqrt(disc);
# dec = working precision in decimal digits
def classinv(qf, dec):
    disc = qf[1]**2 - 4*qf[0]*qf[2]  # odd, because d = 3 (mod 4)
    assert disc % 2 == 1
    bits = ZZ((RR(dec) * RR(10).log(2)).ceil()) + 64
    CF = ComplexField(bits)
    zp = pari(zz(qf, bits))
    g3 = CF(pari([1, zp]).elleisnum(6, 1))   # g_3 of the lattice Z + Z*z
    et = CF(zp.eta(1))                       # Dedekind eta with the q^(1/24) factor
    return CF(disc).sqrt() * (-6)**3 * g3 / (2*CF.pi()*CF(0, 1)*et**2)**6

# one reduced quadratic form [A,B,C] per class of discriminant D, with
# gcd(A,c) = 1 and B normalized modulo 2N as required by Algorithm 3.9
def reducedforms(D, c=2):
    Btab = [3, 0, 0, -6, -3, 0, 0, -6, 3, 0, 0, 0, -3, 0, 0, 0,
            3, 0, 0, 0, -3, 0, 0, 0, 3, 0, 0, 0, -3, 0, 0, 0]
    B = Btab[(D - 1) % 32]
    qflist = [[1, 1, ZZ((1 - D)/4)]] if D % 2 == 1 else [[1, 0, ZZ(-D/4)]]
    btop = ZZ((RR(-D/3).sqrt() + 0.000001).floor())
    for b in range(D % 2, btop + 1, 2):
        q = ZZ((b**2 - D)/4)
        atop = ZZ((RR(q).sqrt() + 0.000001).floor())
        for a in range(b, atop + 1):
            if a > 1 and q % a == 0 and gcd(a, gcd(b, q // a)) == 1:
                if a == b or a**2 == q or b == 0:
                    qflist.append([a, b, q // a])
                else:
                    qflist.append([a, b, q // a])
                    qflist.append([a, -b, q // a])
    out = []
    for A0, B0, C0 in qflist:
        # make A odd if B*C is odd
        if A0 % 2 == 0 and (B0*C0) % 2 == 1:
            A0, B0, C0 = A0, B0 + 2*A0, C0 + B0 + A0
        # make gcd(A, c) = 1
        mu = -1
        while True:
            mu += 1
            if gcd(A0 + mu*B0 + mu**2*C0, c) == 1:
                break
        A0, B0, C0 = A0 + mu*B0 + mu**2*C0, B0 + 2*mu*C0, C0
        # normalize B modulo 2N
        mu = ZZ(A0*(B - B0)/2) % 4
        A0, B0, C0 = A0, B0 + 2*mu*A0, C0 + mu*B0 + mu**2*A0
        out.append([A0, B0, C0])
    return out

# Algorithm 3.9: minimal polynomial over Q of the class invariant
def classinvpol(D):
    if D in pollist:
        return pollist[D]
    qfl = reducedforms(D)
    h = len(qfl)
    # estimate the coefficient size at low precision first
    est = [abs(classinv(qf, 38)) for qf in qfl]
    Rw = PolynomialRing(est[0].parent(), 'w')
    wR = Rw.gen()
    bound = max(abs(cc) for cc in prod(wR - (e + 1) for e in est).list())
    newprec = ZZ((RR(bound).log()/RR(10).log() + 50).floor())
    # recompute at the higher precision and round to Z[w]
    cinvs = [classinv(qf, newprec) for qf in qfl]
    Cw = PolynomialRing(cinvs[0].parent(), 'w')
    wC = Cw.gen()
    fC = prod(wC - ci for ci in cinvs)
    f = PolynomialRing(ZZ, 'w')([cc.real().round() for cc in fC.list()])
    # sanity check the rounding
    newprec2 = ZZ((h*RR(max(abs(ci) for ci in cinvs)).log()/RR(10).log() + 50).floor())
    c1 = classinv(qfl[0], newprec2)
    if abs(f(c1)) > 1e-10:
        raise ArithmeticError("classinvpol: problem with precision")
    pollist[D] = f
    return f

# smallest non-square modulo p
def firstnonsquare(p):
    n = 1
    while True:
        n += 1
        if not Mod(n, p).is_square():
            return n

# roots of f over F, sorted as integers for a deterministic order
def _sortedroots(f, F):
    return sorted(f.change_ring(F).roots(multiplicities=False), key=ZZ)

# Algorithm 3.1: d = 3 (mod 4), d != 3; twist chosen by congruences on u, v
def alg3mod4(d, u, v, rootidx=0):
    p = ZZ(u**2 + d*v**2)
    F = GF(p)
    beta = _sortedroots(classinvpol(-d), F)[rootidx]
    alpha = -beta*F(v)/F(u)
    delta = 1728 + alpha**2
    a4 = -27*delta**3
    a6 = 54*alpha*delta**4
    cond = ((d % 8 == 7) and (ZZ(u - v) % 4 == 1)) or \
           ((d % 8 == 3) and (((ZZ(2*u) % 2 == 0) and (ZZ(u + v) % 4 == p % 4)) or
                             ((p % 4 == 1) and (ZZ(2*u) % 4 == 3)) or
                             ((p % 4 == 3) and (ZZ(2*v) % 4 == 1))))
    n = 1 if cond else firstnonsquare(p)
    return EllipticCurve(F, [a4*n**2, a6*n**3])

# Algorithm 3.1': d = 3 (mod 4), d != 3; twist chosen by a Jacobi symbol
def alg3mod4prime(d, u, v, rootidx=0):
    p = ZZ(u**2 + d*v**2)
    F = GF(p)
    beta = _sortedroots(classinvpol(-d), F)[rootidx]
    delta = 1728 - beta**2/F(d)
    a4 = 27*delta**3*d
    a6 = -54*beta*delta**4*d
    n = 1 if kronecker_symbol(ZZ(4*u), d) == 1 else firstnonsquare(p)
    return EllipticCurve(F, [a4*n**2, a6*n**3])

def allcurves(d, u, v):
    return [alg3mod4(d, u, v, k) for k in range(classinvpol(-d).degree())]

def allcurvesprime(d, u, v):
    return [alg3mod4prime(d, u, v, k) for k in range(classinvpol(-d).degree())]

# curve coefficients as integers, for comparisons
def _a4a6(E):
    return (ZZ(E.a4()), ZZ(E.a6()))

# self-test: re-run Example 6.2 of the paper and compare against expected values
def selftest():
    # Example 6.2: d = 339 = 3 (mod 4), class number 6
    d, u, v = 339, 31415926, 54331845
    p = ZZ(u**2 + d*v**2)
    assert p == 1001697800600701951
    N = p + 1 - 2*u
    pairs = set(_a4a6(E) for E in allcurves(d, u, v))
    pairsP = set(_a4a6(E) for E in allcurvesprime(d, u, v))
    assert (647953552270601199, 991648387830183931) in pairs      # Alg 3.1, paper values
    assert (445170408181393125, 757904404913672579) in pairsP     # Alg 3.1', paper values
    assert alg3mod4(d, u, v).cardinality() == N
    assert alg3mod4prime(d, u, v).cardinality() == N
    print("self-test, Example 6.2 (d=339, Algorithms 3.1/3.1'):  ok")

# a = -3 optimization: keep the curves that admit an a = -3 model and rescale
# them. Substituting (a, b) -> (u^4*a, u^6*b) gives an isomorphic curve (same
# group, same order); u^4 = -3/a is solvable iff -3/a is a fourth power, see
#
#   E. Brier, M. Joye. Fast point multiplication on elliptic curves through
#   isogenies. AAECC 2003, LNCS 2643, 43-50.
#
# a = -3 permits optimized point doubling in Jacobian coordinates
def minus3curves(curves):
    out = []
    for E in curves:
        F = E.base_field()
        assert F.order() % 4 == 3          # then fourth powers = squares
        c = F(-3)/E.a4()
        if not c.is_square():              # this curve has no a = -3 model
            continue
        s = c.sqrt()
        s = s if s.is_square() else -s     # the square root that is a square
        M = EllipticCurve(F, [-3, s**3*E.a6()])  # u^2 = s, so u^6*b = s^3*b
        assert M.is_isomorphic(E)
        out.append(M)
    return out


# least base point: smallest x >= 1 giving a curve point, smaller y root
def basepoint(E):
    F = E.base_field()
    x = F(1)
    while not (x**3 + E.a4()*x + E.a6()).is_square():
        x = x + 1
    y = (x**3 + E.a4()*x + E.a6()).sqrt()
    return E(x, min(ZZ(y), ZZ(-y)))            # deterministic: the smaller y root

# write one curve as a 'key value' file; integers in hex, field named p as in pasta
def writecurve(path, name, E, order, rigid):
    G = basepoint(E)
    rows = [("name", name),
            ("p", hex(ZZ(E.base_field().order()))),   # the field the curve lives over
            ("a", hex(ZZ(E.a4()))),                    # reduced residue modulo the field prime
            ("b", hex(ZZ(E.a6()))),
            ("l", hex(ZZ(order))),                     # group order (prime)
            ("gx", hex(ZZ(G[0]))),
            ("gy", hex(ZZ(G[1]))),
            ("h", "0x1"),                              # cofactor
            ("shape", "shortw"),
            ("rigid", rigid)]
    with open(path, "w") as fh:
        for k, v in rows:
            fh.write("%-6s %s\n" % (k, v))


def validate_order(E, order):
    field = ZZ(E.base_field().order())
    assert field.is_prime(proof=True) and order.is_prime(proof=True)
    assert E.discriminant() != 0
    G = basepoint(E)
    assert not G.is_zero() and order*G == E(0)
    radius = (4*field).isqrt()
    lower, upper = field + 1 - radius, field + 1 + radius
    assert lower <= order <= upper
    assert order > upper - lower  # exactly one multiple of order in the interval
    return G


def check_jerry_swu(E, z=-10):
    # RFC 9380, Section 6.6.2. These are map vectors, not hash-to-curve vectors.
    F = E.base_field()
    A, B, Z = E.a4(), E.a6(), F(z)
    R = PolynomialRing(F, 'x')
    x = R.gen()
    g = x**3 + A*x + B
    assert A != 0 and B != 0
    assert not Z.is_square() and Z != -1
    assert (g - Z).is_irreducible()
    assert g(B/(Z*A)).is_square()
    inputs = {F(0), F(1), F(2), F(-1)}
    if (-1/Z).is_square():
        root = (-1/Z).sqrt()
        inputs.update([root, -root])
    vectors = []
    for u in sorted(inputs, key=ZZ):
        den = Z**2*u**4 + Z*u**2
        x1 = B/(Z*A) if den == 0 else (-B/A)*(1 + 1/den)
        x2 = Z*u**2*x1
        xp = x1 if g(x1).is_square() else x2
        yp = g(xp).sqrt()
        if ZZ(yp) % 2 != ZZ(u) % 2:
            yp = -yp
        assert E(xp, yp) != E(0)
        vectors.append({"u": hex(ZZ(u)), "x": hex(ZZ(xp)), "y": hex(ZZ(yp)),
                        "exceptional": bool(den == 0)})
    return {"Z": int(z), "four_conditions": True, "map_vectors": vectors}


def cycle_candidates(p, q, d, class_number):
    # Jerry lives over F_p and has order q. The traces determine the conductor.
    trace = p + 1 - q
    conductor = ((4*p - trace**2) // d).isqrt()
    assert (q + 1 - p)**2 - 4*q == trace**2 - 4*p == -d*conductor**2
    u, v = trace/2, conductor/2
    candidates = allcurvesprime(d, u, v)
    hilbert = hilbert_class_polynomial(-d).change_ring(GF(p))
    roots = hilbert.roots(multiplicities=False)
    assert len(candidates) == len(roots) == hilbert.degree() == class_number
    assert {E.j_invariant() for E in candidates} == set(roots)
    validate_order(alg3mod4(d, u, v), q)  # independent twist rule in Algorithm 3.1
    for E in candidates:
        validate_order(E, q)
    return candidates, conductor


def generate_cycle(name, tom, p, d, *, class_number, tom_model, swu_z, report,
                   expected_b, expected_generator):
    q = ZZ(tom.base_field().order())
    validate_order(tom, p)
    candidates, conductor = cycle_candidates(p, q, d, class_number)
    enumeration = []
    eligible = []
    for index, E in enumerate(candidates):
        models = minus3curves([E])
        if models:
            model = models[0]
            validate_order(model, q)
            eligible.append((ZZ(model.a6()), "%s-partner-%d" % (name, index), model))
        enumeration.append({"root_index": index, "a": hex(ZZ(E.a4())),
                            "b": hex(ZZ(E.a6())), "j": hex(ZZ(E.j_invariant())),
                            "minus3_b": hex(ZZ(models[0].a6())) if models else None,
                            "order_verified": True})

    eligible.sort(key=lambda entry: entry[0])
    assert tuple(b for b, _, _ in eligible) == expected_b
    _, selected_name, jerry = eligible[0]
    assert basepoint(jerry) == jerry(*expected_generator)
    evidence = {"field_discriminant": -int(d), "frobenius_conductor": str(conductor),
                "tom_model": tom_model, "candidates": enumeration,
                "selection": "minimum nonnegative b among a=-3 models; least positive x, smaller y",
                "selected_file": "curves/" + selected_name, "jerry_swu": check_jerry_swu(jerry, swu_z)}

    os.makedirs("curves", exist_ok=True)
    os.makedirs("verify-out", exist_ok=True)
    bits = p.nbits()
    writecurve("curves/" + name, name, tom, p,
               "somewhat rigid: fixed external curve (std.neuromancer.sk/other/Tom-%d)" % bits)
    for _, partner_name, curve in eligible:
        rigid = ("somewhat rigid: frozen final choice (a=-3, smaller b of the two, least base point)"
                 if partner_name == selected_name else
                 "somewhat rigid: other eligible a=-3 CM candidate; least positive x, smaller y")
        writecurve("curves/" + partner_name, partner_name, curve, q, rigid)
    with open(os.path.join("verify-out", report), "w") as fh:
        json.dump(evidence, fh, indent=2)
        fh.write("\n")
    print("Jerry-%d: %d maximal-order classes, %d admit a=-3; selected %s"
          % (bits, len(candidates), len(eligible), evidence["selected_file"]))
