# A certified 15.85 ppb approximation to the perimeter of an ellipse

A single-line **rational–logarithmic** formula for the perimeter of an ellipse with semi-axes `a, b ≥ 0`, with a **computer-assisted certificate** of its maximum relative error.

```
s = a + b,   z = 4ab/s²,   h = 1 − z

P* = π·s·( 1  +  3h / (10 + √(1+3z))  +  h⁵ · N(z)/D(z) )

N(z) = p₀ + p₁·z + p₂·z² + p₃·z³ − z²·ln(z)/(8π)
D(z) = 1 + (8/15)·z + λ·z² + (427/100)·λ·z³

λ = 222.6232676652460423250403081343657
```

with `p₀ = 4/π − 14/11`, `p₁ = 19/π − 1465/242 + (8/15)·p₀` (exact, from the flat-limit
asymptotics of the elliptic integral E), and `p₂, p₃` determined by exact circle-side
conditions (Villarino's h⁵, h⁶ coefficients). Only λ is fitted.

**Theorem (certified, Arb ball interval arithmetic).**

```
1.5851297637×10⁻⁸  ≤  max |P*/P − 1|  <  1.5852×10⁻⁸        (15.85 ppb)
        0 ≤ z ≤ 1
```

The formula is symmetric in `a, b`, scale-invariant, and **exact in both limits**
(`P* = 2πa` for the circle, `P* = 4a` for the degenerate flat ellipse).

## Context

| best value in class | error | source |
|---|---|---|
| best published single-line formula (R2/2exp) | ≈ 5.7×10⁻⁷ | Ayala-Raggi & Rendón-Marín, AppliedMath 2026 |
| best in Sýkora's online catalogue (reduced Ahmadi) | ≈ 1.52×10⁻⁷ | Stan's Library, 2007 |
| **this formula (certified)** | **< 1.5852×10⁻⁸** | this repository |

The accuracy *class* itself is not new — Hastings-type polynomial-log approximations of
E(m) (Abramowitz–Stegun 17.3.36, 1955; Cody 1965) reach the same level with eight fitted
coefficients. What is specific here: the symmetric variable, exactness at **both**
endpoints, a single fitted parameter, and the certificate. **No claim of priority is
made**; see the note for the full comparison and open questions.

## Reproduce everything

```bash
pip install -r requirements.txt
python src/certify.py           # ≈ 1 min: full certificate of the error bound
python src/optimize_lambda.py   # ≈ 1 min: recovers λ from scratch to all 34 digits
```

`certify.py` is assert-enforced end to end: cross-validation against an independent
mpmath implementation (ball containment, finite-difference derivative check, A/B seam),
programmatic certification of every decimal constant of the boundary lemma, adaptive
bisection over 391,119 disjoint subintervals, and a rigorous lower bound. One run
reproduces the complete theorem. `optimize_lambda.py` reproduces the minimax fit
itself (equalization of the two principal error extrema), recovering λ to all quoted
digits with a sign-change bracket of width 2×10⁻²⁴.

## Repository contents

| path | contents |
|---|---|
| `docs/Ellipse_perimeter_note_rev2_EN.docx` | technical note: construction, certified bound, relation to prior work, proofs (Appendices A–D) |
| `docs/Motivation_note_EN.docx` | companion note: the exploratory route, including unsuccessful geometric constructions |
| `docs/error_curve.png` | relative error curve, conventions of Sýkora's reviews |
| `src/ellipse_perimeter.py` | reference double-precision implementation |
| `src/certify.py` | the certificate (Arb / python-flint) |
| `src/optimize_lambda.py` | reproduction of the minimax parameter λ |
| `src/EllipseRL.m` | MATLAB/Octave drop-in, compatible with Sýkora's benchmark program |
| `scripts/plot_error_curve.py` | regenerates the figure |

## Status and transparency

This is a working note by an independent researcher, not a peer-reviewed publication.
The value of λ is a *candidate* for the minimax parameter of this architecture; formal
optimality is open. Computational and AI-assisted tools were used extensively
(exploration, algebra, code, drafting); all claims are intended to be judged solely by
the formulas and the runnable verification in this repository. The author reviewed all
content and bears sole responsibility for it.

## Citing

This repository is archived on Zenodo: DOI
[10.5281/zenodo.21798982](https://doi.org/10.5281/zenodo.21798982) (see `CITATION.cff`).

## License

Code: MIT (see `LICENSE`). Documents in `docs/`: CC BY 4.0.

---

Oleh Popenkov — independent researcher, St. John's, NL, Canada · oleh.popenkov@gmail.com · ORCID [0009-0008-9894-2982](https://orcid.org/0009-0008-9894-2982)
