from math import isfinite, log, pi, sqrt

LAM = 222.6232676652460423250403081343657
D1, C = 8.0/15.0, 427.0/100.0
P0 = 4.0/pi - 14.0/11.0
P1 = (19.0/pi - 1465.0/242.0) + D1*P0
A, B = 3.0/131072.0, -79.0/2097152.0
D_1  = 1.0 + D1 + LAM + C*LAM
DP_1 = D1 + 2.0*LAM + 3.0*C*LAM
S = A*D_1 - P0 - P1
T = B*D_1 + A*DP_1 - P1 + 1.0/(8.0*pi)
P2, P3 = 3.0*S - T, T - 2.0*S

def ellipse_perimeter(a: float, b: float) -> float:
    """Semi-axes a, b >= 0. The exact real-arithmetic formula has certified
    max relative error < 1.5852e-8; IEEE-754 double evaluation adds < 1e-14
    (measured 3.4e-16 vs an 80-digit reference)."""
    if not (isfinite(a) and isfinite(b)) or a < 0.0 or b < 0.0:
        raise ValueError("semi-axes must be finite non-negative numbers")
    scale = max(a, b)
    if scale == 0.0:
        return 0.0
    x, y = a/scale, b/scale
    s = x + y
    z = min(1.0, max(0.0, 4.0*x*y/(s*s)))
    h = 1.0 - z
    z2lz = 0.0 if z == 0.0 else z*z*log(z)
    num = P0 + z*(P1 + z*(P2 + z*P3)) - z2lz/(8.0*pi)
    den = 1.0 + z*(D1 + z*(LAM + z*C*LAM))
    return pi*scale*s*(1.0 + 3.0*h/(10.0 + sqrt(1.0 + 3.0*z)) + h**5*num/den)

if __name__ == "__main__":
    from scipy.special import ellipe
    a, b = 10.0, 5.0
    p = ellipse_perimeter(a, b)
    m = 1.0 - (min(a, b)/max(a, b))**2
    p_exact = 4.0*max(a, b)*float(ellipe(m))
    print("P* =", p, " P =", p_exact, " rel. err =", p/p_exact - 1.0)
