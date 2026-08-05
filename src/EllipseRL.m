function S = EllipseRL(a, b)
%ELLIPSERL  Rational-logarithmic approximation to the perimeter of an ellipse.
%
%   S = ELLIPSERL(a, b) returns an approximation to the perimeter of the
%   ellipse with semi-axes a, b >= 0 (scalar or arrays of equal size).
%
%   Properties (conventions of S. Sykora, Stan's Library, 2005-2007):
%     - symmetric under exchange of a and b; correct scaling behavior;
%     - exact at both extremes: S(a,a) = 2*pi*a and S(a,0) = 4*a;
%     - sign-changing error curve with four nearly equalized extrema
%       +/-1.585e-8 at y = b/a ~ 0.00254, 0.0096, 0.0232, 0.0574;
%     - CERTIFIED maximum relative error of the underlying real-arithmetic
%       formula:  1.5851297637e-8 <= max|eps| < 1.5852e-8  (15.85 ppb),
%       proved in Arb ball interval arithmetic (see the accompanying note);
%       IEEE-754 double evaluation adds < 1e-14 relative error;
%     - operations: one sqrt + one log + ~20 arithmetic; with sqrt ~ 10
%       op-equivalents and log ~ 15, roughly 60 op-equivalents in total.
%
%   The logarithmic term is not fitted: -z^2*log(z)/(8*pi) is the exact
%   leading singular term of the flat-limit asymptotics of the Ramanujan II
%   residual (the same logarithm as in Cayley's 1876 series). p0, p1 are
%   exact; p2, p3 follow from Villarino's exact h^5, h^6 coefficients at
%   the circle end; lambda is the single minimax-fitted parameter
%   (full value: 222.6232676652460423250403081343657).
%
%   Drop-in companion for EllipsePerimeterApproximations.m (S. Sykora).

  lam = 222.62326766524604;         % nearest double to the 34-digit value
  d1  = 8/15;   c = 427/100;
  p0  = 4/pi - 14/11;
  p1  = (19/pi - 1465/242) + d1*p0;
  A   = 3/131072;   B = -79/2097152;
  Dv  = 1 + d1 + lam + c*lam;       % D(1)
  Dp  = d1 + 2*lam + 3*c*lam;       % D'(1)
  Sc  = A*Dv - p0 - p1;
  Tc  = B*Dv + A*Dp - p1 + 1/(8*pi);
  p2  = 3*Sc - Tc;
  p3  = Tc - 2*Sc;

  s = a + b;
  z = zeros(size(s));
  m = (s > 0);
  z(m) = max(0, min(1, 4*a(m).*b(m)./s(m).^2));
  h = 1 - z;

  zl = z;  zl(z == 0) = 1;          % z^2*log(z) -> 0 as z -> 0
  z2lz = z.^2 .* log(zl);

  N = p0 + z.*(p1 + z.*(p2 + z*p3)) - z2lz/(8*pi);
  D = 1 + z.*(d1 + z.*(lam + z*(c*lam)));

  S = pi*s.*(1 + 3*h./(10 + sqrt(1 + 3*z)) + h.^5.*N./D);
end
