# -*- coding: utf-8 -*-
"""
Certification of the maximum relative error of the rational-logarithmic
approximation to the perimeter of an ellipse.

Method: adaptive bisection over z in [1e-12, 1]; on each subinterval I,
  sup_I |eps|  <=  |eps(mid)| + (sup_I |eps'|) * width/2,
where eps(mid) is a tight point evaluation and sup|eps'| is a direct
interval evaluation of the derivative (Arb ball arithmetic, python-flint).
For z in [0.95, 1] the exact part is computed via the Gauss-Kummer series
with explicit rigorous tail bounds (this avoids the degenerate r(z)
parametrization near z = 1). The edge z in [0, 1e-12] is covered by an
analytic lemma (|eps(z)| <= z), proved separately in the note.
"""
import time
from fractions import Fraction
from flint import arb, acb, ctx

PREC = 128
ctx.prec = PREC

# ---------- formula constants (all as rigorous balls) ----------
PI   = arb.pi()
LAM  = arb("222.6232676652460423250403081343657")
D1   = arb(8) / 15
CC   = arb(427) / 100
P0   = arb(4)/PI - arb(14)/11
Q1c  = arb(19)/PI - arb(1465)/242
P1   = Q1c + D1 * P0
Acst = arb(3) / 131072
Bcst = arb(-79) / 2097152
D_at1  = 1 + D1 + LAM + CC*LAM
DP_at1 = D1 + 2*LAM + 3*CC*LAM
Scst = Acst*D_at1 - P0 - P1
Tcst = Bcst*D_at1 + Acst*DP_at1 - P1 + 1/(8*PI)
P2 = 3*Scst - Tcst
P3 = Tcst - 2*Scst

BOUND = arb("1.5852e-8")          # upper bound to be certified for sup|eps|

# ---------- the candidate ----------
def Fc_parts(z):
    w  = (1 + 3*z).sqrt()
    T1 = 3*(1 - z) / (10 + w)
    lg = z.log()
    N  = P0 + P1*z + P2*z*z + P3*z*z*z - z*z*lg/(8*PI)
    D  = 1 + D1*z + LAM*z*z + CC*LAM*z*z*z
    h4 = (1 - z)**4
    T2 = h4*(1 - z)*N/D
    Fc = 1 + T1 + T2
    # derivatives
    wp  = 3/(2*w)
    T1p = -3/(10 + w) - 3*(1 - z)*wp/(10 + w)**2
    Np  = P1 + 2*P2*z + 3*P3*z*z - (2*z*lg + z)/(8*PI)
    Dp  = D1 + 2*LAM*z + 3*CC*LAM*z*z
    T2p = -5*h4*N/D + h4*(1 - z)*(Np*D - N*Dp)/(D*D)
    return Fc, T1p + T2p

# ---------- exact normalized perimeter, region A: z in [1e-12, 0.95] ----------
def Fe_parts_A(z):
    s  = (1 - z).sqrt()
    r  = (1 - s)/(1 + s)
    m  = 1 - r*r
    E  = acb(m).elliptic_e().real
    K  = acb(m).elliptic_k().real
    G  = (K - E)/m                      # regular: m >= 0.59 throughout region A
    rp = 1/(s*(1 + s)**2)
    Fe  = 4*E/(PI*(1 + r))
    Fep = (4/PI) * rp * (G*r*(1 + r) - E) / (1 + r)**2
    return Fe, Fep

# ---------- region B: z in [0.95, 1], Gauss-Kummer series in h with tails ----------
NTERM = 40
_c = [arb(1)]
for n in range(NTERM):
    ratio = (arb(2*n - 1)/arb(2*n + 2))**2
    _c.append(_c[-1] * ratio)          # c_{n+1} = c_n * ((2n-1)/(2n+2))^2

def Fe_parts_B(z):
    h = 1 - z                           # h in [0, 0.05]
    F = arb(0); hp = arb(1)
    for n in range(NTERM + 1):
        F += _c[n]*hp
        hp *= h
    Fp = arb(0); hp = arb(1)            # derivative, no division by h
    for n in range(1, NTERM + 1):
        Fp += n*_c[n]*hp
        hp *= h
    # tails: 0 <= h <= 0.05, coefficients positive and decreasing
    hmax = arb("0.05")
    tail  = _c[NTERM]*(hmax**(NTERM + 1))/(1 - hmax)
    tailp = _c[NTERM]*(hmax**NTERM)*((NTERM + 1)/(1 - hmax) + hmax/(1 - hmax)**2)
    F  = F  + arb(0).union(tail)        # tail lies in [0, tail]
    Fp = Fp + arb(0).union(tailp)
    return F, -Fp                       # dF/dz = -dF/dh

# ---------- eps and its derivative ----------
def eps_and_lip(z, region):
    Fc, Fcp = Fc_parts(z)
    Fe, Fep = (Fe_parts_A if region == 'A' else Fe_parts_B)(z)
    eps  = Fc/Fe - 1
    epsp = (Fcp*Fe - Fc*Fep)/(Fe*Fe)
    return eps, epsp

def ball(lo: Fraction, hi: Fraction):
    mid = (lo + hi)/2; rad = (hi - lo)/2
    return arb(arb(mid.numerator)/arb(mid.denominator),
               arb(rad.numerator)/arb(rad.denominator))

def point(x: Fraction):
    return arb(x.numerator)/arb(x.denominator)

# ---------- adaptive certification ----------
def certify(zl, zr, region, max_depth=64, budget=4000000, report_every=250000):
    stack = [(zl, zr, 0)]
    n_int = 0; n_split = 0; n_acc = 0; min_w = None; t0 = time.time()
    while stack:
        lo, hi, d = stack.pop()
        n_int += 1
        if n_int % report_every == 0:
            print(f"  ... {n_int} subintervals, stack {len(stack)}, t={time.time()-t0:.0f}s", flush=True)
        if n_int > budget:
            raise RuntimeError("subinterval budget exceeded")
        zb   = ball(lo, hi)
        mid  = (lo + hi)/2
        try:
            eps_m, _  = eps_and_lip(point(mid), region)
            _, epsp_I = eps_and_lip(zb, region)
        except Exception:
            eps_m = None
        ok = False
        if eps_m is not None and eps_m.is_finite() and epsp_I.is_finite():
            halfw = point(hi - lo)/2
            U = abs(eps_m) + abs(epsp_I)*halfw
            if U < BOUND:
                ok = True
                n_acc += 1
        if not ok:
            if d >= max_depth:
                raise RuntimeError(f"max depth reached on [{float(lo)}, {float(hi)}]")
            m2 = (lo + hi)/2
            stack.append((lo, m2, d+1)); stack.append((m2, hi, d+1))
            n_split += 1
        w = hi - lo
        if min_w is None or w < min_w: min_w = w
    return n_int, n_acc, n_split, min_w, time.time()-t0

def verify_edge_lemma_constants():
    """Certify in ball arithmetic every decimal inequality used in the
    boundary lemma (Appendix C of the note). Analytic steps (mean value
    theorem, convexity, monotonicity domains) are in the note; here each
    numeric constant is verified rigorously, with asserts."""
    delta = arb(1)/arb(10)**12
    absln = -delta.log()                       # |ln delta| > 0
    t1 = arb(3)/11 + arb(9)/242                # bound for |T1'|
    assert t1 < arb("0.31")
    Nmax = abs(P0) + abs(P1)*delta + abs(P2)*delta**2 + abs(P3)*delta**3 \
           + delta**2*absln/(8*PI)
    assert Nmax < arb("5.13e-4")
    Npmax = abs(P1) + 2*abs(P2)*delta + 3*abs(P3)*delta**2 \
            + (2*delta*absln + delta)/(8*PI)
    assert Npmax < arb("5.56e-3")
    Dpmax = D1 + 2*LAM*delta + 3*CC*LAM*delta**2
    assert Dpmax < arb("0.534")
    T2b = 5*Nmax + Npmax + Nmax*Dpmax
    assert T2b < arb("8.5e-3")
    assert t1 + T2b < arb("0.33")              # |F_c'| <= 0.33 on [0, delta]
    # numeric corroboration of F'(1) = 1/pi  (sum n*c_n with rigorous tail)
    c = arb(1); Ssum = arb(0)
    for n in range(2000):
        c = c*(arb(2*n - 1)/arb(2*n + 2))**2
        Ssum += (n + 1)*c
    S_up = Ssum + 1/(2*PI*arb(2*2000 - 1))
    assert S_up < 1/PI + arb("1e-6") and Ssum > 1/PI - arb("1e-4")
    assert 4/PI - delta/PI > arb("1.273")      # lower bound of the denominator
    assert (arb("0.33") + 1/PI)/arb("1.273") < arb("0.52")
    print("edge lemma [0, 1e-12]: every decimal constant certified in ball arithmetic;")
    print("  together with the analytic steps of Appendix C:  |eps(z)| <= 0.52*z <= 1e-12")

if __name__ == "__main__":
    print(f"prec = {PREC} bits; bound to certify: BOUND = {BOUND}")

    # --- validation against an independent mpmath implementation ---
    from mpmath import mp, mpf, ellipe as mpe, sqrt as msqrt, log as mlog, pi as MPI
    mp.dps = 60
    def eps_mp(zv):
        z = zv if isinstance(zv, mpf) else mpf(zv); h = 1 - z
        w = msqrt(1 + 3*z)
        L  = mpf('222.6232676652460423250403081343657')
        d1 = mpf(8)/15; c = mpf(427)/100
        p0 = 4/MPI - mpf(14)/11; q1 = 19/MPI - mpf(1465)/242; p1 = q1 + d1*p0
        A = mpf(3)/131072; B = mpf(-79)/2097152
        D1v = 1 + d1 + L + c*L; DP1v = d1 + 2*L + 3*c*L
        S = A*D1v - p0 - p1; T = B*D1v + A*DP1v - p1 + 1/(8*MPI)
        p2 = 3*S - T; p3 = T - 2*S
        z2 = 0 if z == 0 else z*z*mlog(z)
        Fc = 1 + 3*h/(10 + w) + h**5*(p0 + p1*z + p2*z**2 + p3*z**3 - z2/(8*MPI)) \
                                  / (1 + d1*z + L*z**2 + c*L*z**3)
        r = (1 - msqrt(h))/(1 + msqrt(h))
        Fe = 4*mpe(1 - r**2)/(MPI*(1 + r))
        return Fc/Fe - 1
    def assert_in_ball(ball_val, ref_mp, tol, label):
        assert ball_val.is_finite(), label + ": non-finite ball"
        ref = arb(mp.nstr(ref_mp, 45))
        if abs(ball_val - ref) > tol:
            raise AssertionError(label + ": mpmath reference lies outside the Arb ball")
    for zt, reg in [(Fraction(1,100), 'A'), (Fraction(3,10), 'A'),
                    (Fraction(97,100), 'B'), (Fraction(999,1000), 'B')]:
        zq = mpf(zt.numerator)/zt.denominator
        e_ball, ep_ball = eps_and_lip(point(zt), reg)
        e_ref = eps_mp(zq)
        hs = mpf('1e-20')
        ep_ref = (eps_mp(zq + hs) - eps_mp(zq - hs))/(2*hs)
        assert_in_ball(e_ball, e_ref, arb(0), f"eps value at z={float(zt)}")
        assert_in_ball(ep_ball, ep_ref, arb('1e-30'), f"eps' (fd) at z={float(zt)}")
        print(f"  check z={float(zt)} [{reg}]: eps_ball={e_ball}  eps_mp={mp.nstr(e_ref,12)}  OK")
    # A/B consistency at the seam (assert-enforced)
    eA,_ = eps_and_lip(point(Fraction(95,100)), 'A')
    eB,_ = eps_and_lip(point(Fraction(95,100)), 'B')
    assert eA.is_finite() and eB.is_finite()
    if abs(eA - eB) > arb(0):
        raise AssertionError("A/B seam mismatch at z=0.95")
    print(f"  seam z=0.95: A and B agree within ball overlap  OK")

    verify_edge_lemma_constants()

    # --- lower bound: rigorous point evaluation at the reported extremum ---
    z1 = arb("0.01009376954513258656537")
    e1, _ = eps_and_lip(z1, 'A')
    assert abs(e1) > arb("1.5851297637e-8")
    print(f"\nlower bound (assert-enforced): |eps(z1)| = {abs(e1)} > 1.5851297637e-8")

    # --- certification ---
    print("\nregion A: [1e-12, 0.95]")
    nA, aA, sA, wA, tA = certify(Fraction(1, 10**12), Fraction(95,100), 'A')
    print(f"  OK: processed {nA} nodes of the adaptive bisection tree; "
          f"accepted {aA} disjoint leaf subintervals ({sA} splits); "
          f"min width {float(wA):.3e}; {tA:.0f}s")
    print("region B: [0.95, 1]")
    nB, aB, sB, wB, tB = certify(Fraction(95,100), Fraction(1,1), 'B')
    print(f"  OK: processed {nB} nodes of the adaptive bisection tree; "
          f"accepted {aB} disjoint leaf subintervals ({sB} splits); "
          f"min width {float(wB):.3e}; {tB:.0f}s")

    print(f"\nCERTIFIED: sup over z in [1e-12,1] of |eps(z)| < {BOUND}")
    print("upper bound = union of (i) the ball-arithmetic certification on [1e-12, 1]")
    print("and (ii) the edge lemma on [0, 1e-12], whose constants are certified above;")
    print("with the assert-enforced lower bound this gives:")
    print("  1.5851297637e-8 <= max|eps| < 1.5852e-8")
