"""Two-date separating-profile coefficients for the stated symmetric-cost game.

These functions evaluate prescribed profiles. Positive last-date curvature does
not imply equilibrium. A nonzero slope, the slope equation, nonnegative profiled
curvature, and nonsingular mean equations must be checked separately.
"""
from __future__ import annotations
import math


def coefficients(rho, s, *, eta0=1.0, eta1=1.0, L=2.0,
                 phi0=0.0, phi1=0.0, lam=1.0):
    if s == 0:
        raise ValueError("A separating slope must be nonzero.")
    b = 1 - rho
    c = lam * b
    h = eta1 + phi1 + L + 2 * c
    d = phi1 + L + c
    if h <= 0 or h * h <= c * c:
        raise ValueError("The continuation system is not positive definite.")
    k = -(h * d - c * lam / 2) / (h * h - c * c)
    ell = -(h * lam / 2 - c * d) / (h * h - c * c)
    g = -b / (h + c)
    beta = 1 / (h + c)
    r = ell * (1 + 1 / s) + g * rho * lam
    f = lam * (0.5 - rho) * r - lam * rho * rho
    tau = (d + c * (r + rho)) / h
    Q0 = phi0 + phi1 + L + lam
    A = Q0 + f - tau * d
    H = eta0 + lam + Q0 + 2 * f - h * tau * tau
    C = lam * (0.5 - rho) - tau * c
    D = -rho - tau * b
    P = A + C * ell
    Q = lam * (1 - tau) / 2 + C * k
    R = rho * lam * (D + C * g)
    F = tau - 1 + C * beta
    mean_diag = eta0 + lam + P + R
    mean_off = lam / 2 + Q + R
    return dict(rho=rho, s=s, b=b, c=c, h=h, d=d, k=k, ell=ell,
                g=g, beta=beta, r=r, f=f, tau=tau, Q0=Q0, A=A,
                H=H, H_s=H, C=C, D=D, P=P, Q=Q, R=R, F=F,
                psi=s * H + A, mean_diag=mean_diag, mean_off=mean_off,
                Mplus=mean_diag + mean_off, Mminus=mean_diag - mean_off)


def normalized_polynomial(rho):
    r = rho
    a2 = (8*r**7 - 116*r**6 + 652*r**5 - 1572*r**4 + 250*r**3
          + 6641*r**2 - 12632*r + 7363)
    a1 = -4*r**6 + 58*r**5 - 222*r**4 - 88*r**3 + 2165*r**2 - 4362*r + 2750
    a0 = -(2*r*r - 6*r + 1) * (2*r**3 - 14*r*r + 16*r + 5)
    return a2, a1, a0


def normalized_slopes(rho):
    """Return the two algebraic roots, including the excluded zero artifact.

    Labels are slope magnitude, not a claim that both roots are equilibria.
    The shallow root is inadmissible at (3-sqrt(7))/2 and has negative
    best-response curvature below 2-sqrt(2).
    """
    a2, a1, a0 = normalized_polynomial(rho)
    discr = a1*a1 - 4*a2*a0
    steep = (-a1 - math.sqrt(discr)) / (2*a2)
    shallow = a0 / (a2*steep)  # stable near the excluded zero root
    return steep, shallow
