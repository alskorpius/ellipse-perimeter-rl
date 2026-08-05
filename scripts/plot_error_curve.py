"""Regenerate docs/error_curve.png (conventions of Sykora 2005-07:
bold trace = positive error, thin trace = negative)."""
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.special import ellipe
from math import pi, log, sqrt

LAM = 222.62326766524604; D1, C = 8/15, 4.27
P0 = 4/pi - 14/11; P1 = (19/pi - 1465/242) + D1*P0
A, B = 3/131072, -79/2097152
D_1 = 1 + D1 + LAM + C*LAM; DP_1 = D1 + 2*LAM + 3*C*LAM
S = A*D_1 - P0 - P1; T = B*D_1 + A*DP_1 - P1 + 1/(8*pi)
P2, P3 = 3*S - T, T - 2*S

def eps_of_y(y):
    z = 4*y/(1+y)**2; h = 1 - z
    z2 = 0.0 if z == 0 else z*z*log(z)
    N = P0 + z*(P1 + z*(P2 + z*P3)) - z2/(8*pi)
    D = 1 + z*(D1 + z*(LAM + z*C*LAM))
    Fc = 1 + 3*h/(10 + sqrt(1+3*z)) + h**5*N/D
    Fe = 4*ellipe(1 - y*y)/(pi*(1+y))
    return Fc/Fe - 1

ys = np.logspace(-4, 0, 6000)
eps = np.array([eps_of_y(float(y)) for y in ys])
fig, ax = plt.subplots(figsize=(9.5, 6), dpi=150)
sign = np.sign(eps); idx = np.where(np.diff(sign) != 0)[0]
for s_ in np.split(np.arange(len(ys)), idx+1):
    if len(s_) < 2: continue
    ax.loglog(ys[s_], np.abs(eps[s_]), color='#1a1a1a',
              lw=2.4 if eps[s_[len(s_)//2]] > 0 else 0.9)
ax.axhline(1.52e-7, color='#b22222', ls='--', lw=1.1)
ax.text(1.3e-4, 1.75e-7, 'reduced Ahmadi (Sykora 2007): 152 ppb', color='#b22222', fontsize=9)
ax.axhline(5.7e-7, color='#22599b', ls='--', lw=1.1)
ax.text(1.3e-4, 6.6e-7, 'R2/2exp (Ayala-Raggi & Rendon-Marin): 570 ppb', color='#22599b', fontsize=9)
ax.axhline(1.5852e-8, color='#555555', ls=':', lw=1.3)
ax.text(1.3e-4, 1.05e-8, 'certified bound: 1.5852e-8 (15.85 ppb)', color='#333333', fontsize=9)
ax.set_xlabel('y = b/a'); ax.set_ylabel('|relative error|')
ax.set_title('Rational-logarithmic approximation - relative error curve', fontsize=11)
ax.set_xlim(1e-4, 1); ax.set_ylim(1e-12, 2e-6)
ax.grid(True, which='both', alpha=0.25, lw=0.4)
plt.tight_layout(); plt.savefig('docs/error_curve.png')
print('docs/error_curve.png regenerated')
