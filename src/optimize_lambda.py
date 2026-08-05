# -*- coding: utf-8 -*-
"""
Reproduction of the minimax parameter lambda.

Objective. Within the fixed denominator architecture
    D(z) = 1 + (8/15) z + lam z^2 + (427/100) lam z^3,
with p0, p1 pinned by the flat-limit asymptotics and p2, p3 pinned by the
circle-side conditions Q(1), Q'(1) (both recomputed for every trial lam),
find lam such that the two principal extrema of the relative error
eps(z; lam), of opposite signs, are equalized in modulus:
    phi(lam) := eps(z_plus(lam); lam) + eps(z_minus(lam); lam) = 0,
where z_plus, z_minus solve d(eps)/dz = 0 near 0.0101 and 0.0377.

Method. Nested solve at 60 working decimal digits (mpmath):
inner 1D root-finding for the two extremum locations, outer secant
iteration on the scalar equation phi(lam) = 0, starting from lam = 222.6.
Stopping: mpmath default tolerance at mp.dps = 50.
Bracketing: a sign change of phi over [lam* - 1e-24, lam* + 1e-24] is
verified, so the equalizing value lies in that interval.

Caveats. This is a high-precision numerical reproduction, not an
interval-arithmetic certificate; and equalization of the two principal
extrema makes lam a *candidate* for the minimax parameter of this
architecture -- formal global minimax optimality is not established here.
"""
from mpmath import mp, mpf, ellipe, sqrt, log, pi, findroot, diff

mp.dps = 50

D1 = mpf(8)/15
C  = mpf(427)/100
P0 = 4/pi - mpf(14)/11
Q1 = 19/pi - mpf(1465)/242
P1 = Q1 + D1*P0
A  = mpf(3)/131072
B  = mpf(-79)/2097152

LAM_REF = "222.6232676652460423250403081343657"   # value quoted in the note

def p23(lam):
    D_1  = 1 + D1 + lam + C*lam
    DP_1 = D1 + 2*lam + 3*C*lam
    S = A*D_1 - P0 - P1
    T = B*D_1 + A*DP_1 - P1 + 1/(8*pi)
    return 3*S - T, T - 2*S

def eps(z, lam):
    z = mpf(z); h = 1 - z
    p2, p3 = p23(lam)
    z2 = 0 if z == 0 else z*z*log(z)
    N  = P0 + P1*z + p2*z**2 + p3*z**3 - z2/(8*pi)
    D  = 1 + D1*z + lam*z**2 + C*lam*z**3
    Fc = 1 + 3*h/(10 + sqrt(1 + 3*z)) + h**5*N/D
    r  = (1 - sqrt(h))/(1 + sqrt(h))
    Fe = 4*ellipe(1 - r**2)/(pi*(1 + r))
    return Fc/Fe - 1

def _unused(lam, z0):
    raise NotImplementedError  # replaced below

H  = mpf('1e-22')   # fd step for eps'
H2 = mpf('1e-12')   # fd step for eps''

def epsz(z, lam):
    return (eps(z + H, lam) - eps(z - H, lam))/(2*H)

def epszz(z, lam):
    return (epsz(z + H2, lam) - epsz(z - H2, lam))/(2*H2)

_guess = {'p': mpf('0.0101'), 'n': mpf('0.0377')}
_brk   = {'p': (mpf('0.004'), mpf('0.02')), 'n': (mpf('0.028'), mpf('0.05'))}

def solve_extremum(lam, tag):
    """Safeguarded Newton on eps'(z)=0 inside a fixed bracket."""
    a, b = _brk[tag]
    z = _guess[tag]
    for _ in range(60):
        g = epsz(z, lam)
        gp = epszz(z, lam)
        step = g/gp
        znew = z - step
        if not (a < znew < b):                     # safeguard: bisect the bracket
            fa = epsz(a, lam)
            lo, hi = a, b
            for _ in range(40):
                m = (lo + hi)/2
                fm = epsz(m, lam)
                if fa*fm <= 0: hi = m
                else: lo, fa = m, fm
            znew = (lo + hi)/2
        if abs(znew - z) < mpf('1e-42'):
            z = znew; break
        z = znew
    _guess[tag] = z
    return z

def phi(lam):
    zp = solve_extremum(lam, 'p')
    zn = solve_extremum(lam, 'n')
    return eps(zp, lam) + eps(zn, lam), zp, zn

def solve_lambda(l_lo, l_hi):
    """Bracketed bisection + secant tail on phi(lam) = 0."""
    f_lo = phi(l_lo)[0]; f_hi = phi(l_hi)[0]
    assert f_lo*f_hi < 0, "no sign change of phi on the initial bracket"
    for _ in range(20):                            # bisection to ~1e-5
        m = (l_lo + l_hi)/2
        fm = phi(m)[0]
        if f_lo*fm <= 0: l_hi, f_hi = m, fm
        else: l_lo, f_lo = m, fm
    x0, f0, x1, f1 = l_lo, f_lo, l_hi, f_hi       # secant tail
    for _ in range(40):
        x2 = x1 - f1*(x1 - x0)/(f1 - f0)
        if not (l_lo <= x2 <= l_hi):
            x2 = (l_lo + l_hi)/2
        f2 = phi(x2)[0]
        if f_lo*f2 <= 0: l_hi, f_hi = x2, f2
        else: l_lo, f_lo = x2, f2
        if abs(x2 - x1) < mpf('1e-45') or f2 == 0:
            return x2
        x0, f0, x1, f1 = x1, f1, x2, f2
    return x2

if __name__ == "__main__":
    lam = solve_lambda(mpf('222.5'), mpf('222.75'))
    resid, zp, zn = phi(lam)

    s_found = mp.nstr(lam, 34)
    print("recovered lambda =", s_found)
    print("quoted    lambda =", LAM_REF)
    a, b = s_found.replace('.', ''), LAM_REF.replace('.', '')
    match = 0
    for x, y in zip(a, b):
        if x != y: break
        match += 1
    print(f"matching leading digits: {match} of {len(LAM_REF.replace('.',''))}")

    print("\nextrema at the recovered lambda:")
    print("  z_plus  =", mp.nstr(zp, 24), "  eps =", mp.nstr(eps(zp, lam), 21))
    print("  z_minus =", mp.nstr(zn, 24), "  eps =", mp.nstr(eps(zn, lam), 21))
    print("equalization residual phi(lambda) =", mp.nstr(resid, 5))

    p2, p3 = p23(lam)
    print("\nderived coefficients at this lambda:")
    print("  p2 =", mp.nstr(p2, 22))
    print("  p3 =", mp.nstr(p3, 22))

    h = mpf('1e-24')
    s1 = phi(lam - h)[0]
    s2 = phi(lam + h)[0]
    print("\nbracketing check:")
    print("  phi(lam - 1e-24) =", mp.nstr(s1, 5))
    print("  phi(lam + 1e-24) =", mp.nstr(s2, 5))
    if s1*s2 < 0:
        print("  sign change confirmed: the equalizing lambda lies in "
              "[lam - 1e-24, lam + 1e-24]")
    else:
        print("  WARNING: no sign change over +/-1e-24; widen the bracket")
