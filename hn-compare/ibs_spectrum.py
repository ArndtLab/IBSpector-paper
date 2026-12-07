"""
ibs_spectrum.py
===============
Expected IBS tract length spectrum for a single population with
piecewise-constant demographic history.

The value returned is a SURVIVAL function: the expected number of IBS tracts
of length >= L, per surveyed base pair. It is not a per-bp density. See the
``ibs_spectrum`` docstring for the evidence and for how to difference it
across bin edges when comparing against binned empirical densities.

All parameters are in natural units:
  - population sizes N  in individuals
  - times t             in generations (present = 0, increasing toward the past)
  - mutation rate mu    per site per generation
  - recombination rate r per site per generation

Derivation / reference
----------------------
Harris & Nielsen (2013), PLoS Genetics.
Original Python 2 code: Inferring-demography-from-IBS repository.

Numerically validated against the original ``calc_ibs_backcoal_varmu.py`` /
``demographic_function_builder.py`` code (agreement is at float precision,
~1e-16 relative, over a wide grid of L, t, N and epoch counts).

The original formulas are written in coalescent units: theta = 4*N_ref*mu,
rho = 4*N_ref*r, population sizes in units of N_ref, and time in units of
2*N_ref generations (standard diploid coalescent scaling), with N_ref fixed
by the module's hardcoded theta/rho values (N_ref = 10,000). This module
reproduces that exactly by anchoring to the SAME fixed reference size
internally (``_N_REF`` below) and converting every (mu, r, N, t) call into
coalescent units before evaluating the ported formulas.

Note: this internal rescaling is NOT eliminable by choosing an arbitrary
N_ref (e.g. N_ref=1, "absolute units").
The closed-form approximation used for L >= 200,000 bp contains a
term depending on time alone (not paired with a rescaled N or rate), which
is only correct when evaluated with the SAME fixed N_ref used throughout
the original code; using a different N_ref for that term silently gives a
different, unrelated approximation whose value can be off by orders of
magnitude.

Computational cost
------------------
For a single tract length L and K epoch boundaries (K+1 constant epochs):

  * 2*(K+1) evaluations of _prob_single_epoch() are needed.
  * For L < 200 000 bp each call uses 2–4 evaluations of the confluent
    hypergeometric function hyp1f1 from mpmath (series expansion).
    This is the dominant cost: roughly 10–100 ms per hyp1f1 call in
    pure-Python mpmath, so a single spectrum point with K epochs takes
    O(K × 10–100 ms).
  * For L >= 200 000 bp the formula switches to a closed-form
    approximation that avoids special functions entirely.
  * Evaluating the spectrum over a grid of M tract lengths costs
    M × (cost of one point), since evaluations are independent.
"""

import math
from math import exp, log, pi
from mpmath import hyp1f1 as hyper

# Fixed internal reference population size, matching the value implicit in
# the original code's hardcoded theta=0.001 (mu=2.5e-8), rho=0.0004 (r=1e-8):
# theta = 4*_N_REF*mu, rho = 4*_N_REF*r  =>  _N_REF = 10,000.
# This is a pure computational anchor (not a modelling assumption): every
# (mu, r, N, t) is converted to coalescent units via this constant before
# evaluating the formulas, making the result algebraically identical to the
# original code for ANY absolute mu, r, N, t.
_N_REF = 10_000.0


# ---------------------------------------------------------------------------
# Core single-epoch formula
# (ported from calc_ibs_backcoal_varmu.py, Python 3, explicit mu/r)
# ---------------------------------------------------------------------------

def _prob_L_from_mut(L, ta, N, mu, r):
    """
    Base formula for the contribution of one epoch.

    This is prob_L_from_mut(L, ta, ts, phi=1, N, theta=mu) from the original
    code, simplified for phi=1 (single population, no mixture) and
    constant mutation rate (theta0 = mu).

    Parameters
    ----------
    L  : int    tract length in base pairs
    ta : float  epoch start time in generations
    N  : float  population size in individuals
    mu : float  mutation rate per site per generation
    r  : float  recombination rate per site per generation
    """
    theta = mu
    rho   = r

    if L < 200_000 and L > 0:
        b = 0.5 + 0.25*L*rho*N + 0.5*L*theta*N
        c = (0.25 + 0.5*exp(ta/N) - 0.5*exp(2*ta/N)) * L*rho*N
        prob1 = 0.5 * exp(0.5*L*((-1.5 + exp(-ta/N))*N*rho - 2*ta*theta) + c) * hyper(1, b+1, -c) / b
        b2 = b + 0.5*theta*N
        c2 = (0.25 + exp(ta/N)*(0.5 - 0.5*exp(ta/N))) * L*rho*N
        prob2 = -0.5 * exp(-0.75*L*rho*N + 0.5*exp(-ta/N)*L*rho*N - ta*theta - L*ta*theta + c2) \
                * hyper(1, b2+1, -c2) / b2
        return float(abs(math.fsum([prob1, prob2])))
    else:
        # Closed-form approximation for large L
        prob = (
            exp(-ta*L*(rho+theta)) / (1 + L*N*(rho+theta))
            - exp(-ta*(L*(rho+theta)+theta)) / (1 + L*(rho+theta)*N + theta*N)
        ) * (1 + L*((-exp(-rho*ta)+1)/(1 - rho*N) - rho*N*(1 - exp(-ta))/(1 - rho*N)))
        return prob


def _recent_shallow(L, ta, N, mu, r):
    """Shallow-coalescence correction (phi=1 branch of recent_shallow_recent)."""
    theta = mu
    rho   = r
    prob = (
        log((1+(L-1)*(rho+theta)*N - rho*N)*(1+(L-1)*N*(rho+theta)) /
            ((1+theta*N)*(1+rho*N+theta*N)))
        / (2 + L*(rho+theta)*N - rho*N)
        - exp(-ta*theta)
        * log((1+(L-1)*N*(rho+theta))**2 / ((1+N*theta)*(1+N*(rho+2*theta))))
        / (2 + (L*(rho+theta)+theta-rho)*N)
    )
    return prob * exp(-ta*L*(rho+theta)) * (1 - exp(-ta*rho)) / ((rho+theta)*N)


def _recent_deep(L, ta, N, mu, r):
    """Deep-coalescence correction (phi=1 branch of recent_deep_recent)."""
    theta = mu
    rho   = r
    prob = (
        log((1+(L-1)*(rho+theta)*N) / (1+rho*N+theta*N))
        * exp(-ta*L*(rho+theta))
        * (1.0/(1+L*N*(rho+theta)) - 1.0/(2+L*N*(rho+theta)-rho*N))
        - log((1+L*(rho+theta)*N-rho*N) / (1+rho*N+2*theta*N))
        * exp(-ta*(L*(rho+theta)+theta))
        * (1.0/(1+L*(rho+theta)*N+theta*N) - 1.0/(2+L*(rho+theta)*N+N*theta-N*rho))
        + log((1+(L-1)*(rho+theta)*N-rho*N) / (1+theta*N))
        * exp(-ta*L*(rho+theta))
        * (1.0/(1+L*(rho+theta)*N)
           - 1.0/(2+L*(rho+theta)*N-rho*N)
           - exp(-ta*theta)/(1+L*(rho+theta)*N+theta*N)
           + exp(-ta*theta)/(2+L*(rho+theta)*N+theta*N-rho*N))
    )
    return prob * rho / ((1 - rho*N)*(rho+theta))


# Cubic approximation for the polylogarithm (from original code)
_s1 = log(4) / 4
_y0 = -pi**2/6 - log(4)**2/2
_s2 = log(2)
_y1 = -pi**2/12 - log(2)
_x0, _x1 = -4, -2
_a_poly = -(-_s1*_x0 - _s2*_x0 + _s1*_x1 + _s2*_x1 + 2*_y0 - 2*_y1) / (_x0-_x1)**3
_b_poly = -(  _s1*_x0**2 + 2*_s2*_x0**2 + _s1*_x0*_x1 - _s2*_x0*_x1
             - 2*_s1*_x1**2 - _s2*_x1**2
             - 3*_x0*_y0 - 3*_x1*_y0 + 3*_x0*_y1 + 3*_x1*_y1) / (_x0-_x1)**3
_c_poly = -(-_s2*_x0 + _s1*_x1)/(_x0-_x1) \
          - 3*_x0*_x1*(-_s1*_x0 - _s2*_x0 + _s1*_x1 + _s2*_x1 + 2*_y0 - 2*_y1)/(_x0-_x1)**3
_d_poly = -(  _s2*_x0**3*_x1 + _s1*_x0**2*_x1**2 - _s2*_x0**2*_x1**2
             - _s1*_x0*_x1**3 - 3*_x0*_x1**2*_y0 + _x1**3*_y0
             - _x0**3*_y1 + 3*_x0**2*_x1*_y1) / (_x0-_x1)**3


def _Li(z):
    """Piecewise approximation to the Spence / dilogarithm-related function."""
    if z > -2:
        return -pi**2/12 + (z+1)*log(2)
    elif z > -4:
        return _a_poly*z**3 + _b_poly*z**2 + _c_poly*z + _d_poly
    else:
        return -pi**2/6 - log(-z)**2/2


def _two_recombs(L, ta, N, mu, r):
    """Two-recombination correction (phi=1 branch of prob_L_2_recombs)."""
    t = mu * N   # theta*N  (N already in individuals, mu in per-site-per-gen)
    rv = r * N   # rho*N

    prob1 = 0.0
    prob1 += (
        log((rv+(L-2)*(rv+t))/(2*rv+t)) * log(1+(L-1)*(rv+t))
        - _Li((rv+(L-2)*(rv+t))/(1+(L-1)*(rv+t)))
        + _Li((2*rv+t)/(1+(L-1)*(rv+t)))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 -= (
        log(1+t) * log((rv+(L-2)*(rv+t))/(2*rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 -= (
        log(2+t+(L-2)*(rv+t)) * log((1+(L-2)*(rv+t))/(1+rv+t))
        - _Li((1+(L-2)*(rv+t))/(2+t+(L-2)*(rv+t)))
        + _Li((1+rv+t)/(2+t+(L-2)*(rv+t)))
    ) / ((1-rv)*(3-2*rv+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 += (
        log(1+t) * log((1+(L-2)*(rv+t))/(1+rv+t))
    ) / ((1-rv)*(3-2*rv+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 += (
        -log(1+t)*log((1+rv+2*t)/(rv+t))
        + log(1+t+(L-3)*(rv+t))*log((1+t+(L-2)*(rv+t))/(rv+t))
        - _Li(-(1+t)/(rv+t))
        + _Li(-(1+t+(L-3)*(rv+t))/(rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 -= (
        log(1+t) * log((1-rv+(L-1)*(rv+t))/(1+2*rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 -= (
        _Li(-(1+t+(L-3)*(rv+t))/(1+t))
        + log(1+t+(L-3)*(rv+t))*log((2-2*rv+(L-1)*(rv+t))/(1+t))
        - _Li(-1) - log(1+t)*log(2)
    ) / ((1-rv)*(3-2*rv+L*(rv+t))*(2-rv+L*(rv+t)))
    prob1 += (
        log(1+t)*log((2-2*rv+(L-1)*(rv+t))/(2+2*t))
    ) / ((1-rv)*(3-2*rv+L*(rv+t))*(2-rv+L*(rv+t)))

    prob2 = 0.0
    prob2 -= (
        log(2+t+(L-2)*(rv+t))*log((1+(L-2)*(rv+t))/(1+rv+t))
        - _Li((1+(L-2)*(rv+t))/(2+t+(L-2)*(rv+t)))
        + _Li((1+rv+t)/(2+t+(L-2)*(rv+t)))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob2 += (
        log(1+t)*log((1+(L-2)*(rv+t))/(1+rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob2 += (
        log(1+(L-1)*(rv+t))*log((rv+(L-2)*(rv+t))/(2*rv+t))
        + _Li((2*rv+t)/(1+(L-1)*(rv+t)))
        - _Li((rv+(L-2)*(rv+t))/(1+(L-1)*(rv+t)))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob2 -= (
        log(1+t)*log((rv+(L-2)*(rv+t))/(2*rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))

    prob3 = 0.0
    prob3 += (
        log(1+(L-1)*(rv+t))*log((rv+(L-2)*(rv+t))/(2*rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob3 -= (
        log(1+t)*log((rv+(L-2)*(rv+t))/(2*rv+t))
        - _Li(-(rv+(L-2)*(rv+t))/(1+t))
        + _Li(-(2*rv+t)/(1+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob3 -= (
        log(1+(L-1)*(rv+t))*log((1+(L-2)*(rv+t))/(1+rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))
    prob3 += (
        log(rv+t)*log((1+(L-2)*(rv+t))/(1+rv+t))
        - _Li(-(1+(L-2)*(rv+t))/(rv+t))
        + _Li(-(1+rv+t)/(rv+t))
    ) / ((1-rv)*(1+L*(rv+t))*(2-rv+L*(rv+t)))

    prob = rv**2/(rv+t)**2 * exp(-ta*L*(r+mu)) * (2*prob1 - prob2 - prob3)

    prob4 = 0.0
    prob4 += (
        log((L-1)/2)*log(1+t+(L-1)*(rv+t))
        - _Li((L-1)*(rv+t)/(1+t+(L-1)*(rv+t)))
        + _Li(2*(rv+t)/(1+t+(L-1)*(rv+t)))
    ) / ((1-rv)*(1+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 -= (
        log(1+t)*log((L-1)/2)
    ) / ((1-rv)*(1+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 -= (
        log(2+2*t+(L-2)*(rv+t))*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
        - _Li((1+t+(L-2)*(rv+t))/(2+2*t+(L-2)*(rv+t)))
        + _Li((1+2*t+rv)/(2+2*t+(L-2)*(rv+t)))
    ) / ((1-rv)*(3-2*rv+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 += (
        log(1+t)*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
    ) / ((1-rv)*(3-2*rv+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 += (
        -log(1+t)*log((1+rv+2*t)/(rv+t))
        + log(1+t+(L-3)*(rv+t))*log((1+t+(L-2)*(rv+t))/(rv+t))
        - _Li(-(1+t)/(rv+t))
        + _Li(-(1+t+(L-3)*(rv+t))/(rv+t))
    ) / ((1-rv)*(1+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 -= (
        log(1+t)*log((1-rv+(L-1)*(rv+t))/(1+2*rv+t))
    ) / ((1-rv)*(1+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 -= (
        _Li(-(1+t+(L-3)*(rv+t))/(1+t))
        + log(1+t+(L-3)*(rv+t))*log((2-2*rv+(L-1)*(rv+t))/(1+t))
        - _Li(-1) - log(1+t)*log(2)
    ) / ((1-rv)*(3-2*rv+t+L*(rv+t))*(2-rv+t+L*(rv+t)))
    prob4 += (
        log(1+t)*log((2-2*rv+(L-1)*(rv+t))/(2+2*t))
    ) / ((1-rv)*(3-2*rv+t+L*(rv+t))*(2-rv+t+L*(rv+t)))

    prob5 = 0.0
    prob5 -= (
        log(2+2*t+(L-2)*(rv+t))*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
        - _Li((1+t+(L-2)*(rv+t))/(2+2*t+(L-2)*(rv+t)))
        + _Li((1+2*t+rv)/(2+2*t+(L-2)*(rv+t)))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob5 += (
        log(1+t)*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob5 += (
        log(1+t+(L-1)*(rv+t))*log((L-1)/2)
        + _Li(2*(rv+t)/(1+t+(L-1)*(rv+t)))
        - _Li((L-1)*(rv+t)/(1+t+(L-1)*(rv+t)))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob5 -= (
        log(1+t)*log((L-1)/2)
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))

    prob6 = 0.0
    prob6 += (
        log(1+t+(L-1)*(rv+t))*log((L-1)/2)
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob6 -= (
        log(1+t)*log((L-1)/2)
        - _Li(-(L-1)*(rv+t)/(1+t))
        + _Li(-2*(rv+t)/(1+t))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob6 -= (
        log(1+t+(L-1)*(rv+t))*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))
    prob6 += (
        log(rv+t)*log((1+t+(L-2)*(rv+t))/(1+2*t+rv))
        - _Li(-(1+t+(L-2)*(rv+t))/(rv+t))
        + _Li(-(1+rv+2*t)/(rv+t))
    ) / ((1-rv)*(2-rv+t+L*(rv+t))*(1+t+L*(rv+t)))

    prob -= rv**2/(rv+t)**2 * exp(-ta*(L*(r+mu)+mu)) * (2*prob4 - prob5 - prob6)

    # Three-recombination term
    prob13 = (
        1.0/((rv+t)*(3-2*rv+L*(rv+t)))
        * (
            log((2+(-3+L)*rv+(-2+L)*t)/(2+t))
            * log((1+(-2+L)*rv+(-1+L)*t)*(1+(-1+L)*(rv+t)))
            + log((1+(-2+L)*rv+(-1+L)*t)/(1+rv+2*t))
            * log((1+(-2+L)*rv+(-1+L)*t)*(1+(-1+L)*(rv+t)))
        )
    )
    prob13 -= (
        log((1+t)*(1+rv+t))
        * (-log(2+t) - log(1+rv+2*t) + log(2+(-3+L)*rv+(-2+L)*t) + log(1+(-2+L)*rv+(-1+L)*t))
        / ((rv+t)*(3-2*rv+L*(rv+t)))
    )
    prob13 -= (
        exp(-ta*mu)
        * 2.0/((rv+t)*(3-2*rv+t+L*(rv+t)))
        * (
            log(1+(-3+L)*(rv+t))*log((2+(-3+L)*rv+(-1+L)*t)/(1+2*t))
            - _Li(-1.0/(1+2*t))
            + _Li(-(1+(-3+L)*(rv+t))/(1+2*t))
            + (-log(1+rv+2*t)+log(1+(-2+L)*rv+(-1+L)*t))*log(1+(-1+L)*(rv+t))
        )
    )
    prob13 += (
        exp(-ta*mu)
        * log(1+t)*log(1+rv+2*t)
        * (-log(2*(1+t)) - log(1+rv+2*t) + log(2+(-3+L)*rv+(-1+L)*t) + log(1+(-2+L)*rv+(-1+L)*t))
        / ((rv+t)*(3+(-2+L)*rv+t+L*t))
    )

    prob += prob13 * (1 - exp(-ta*r))**2 * exp(-ta*(L*(r+mu) - 2*r))

    return prob


def _prob_single_epoch(L, t, N, mu, r):
    """
    P(IBS tract of length L | constant population N, epoch starting at time t).

    This is the single-epoch building block (phi=1, constant mu).
    For L < 200,000 uses mpmath.hyp1f1 (slow but precise).
    For L >= 200,000 uses the closed-form approximation (fast).

    Parameters
    ----------
    L  : int    tract length in base pairs
    t  : float  epoch start time in generations (0 = present)
    N  : float  population size in individuals
    mu : float  mutation rate per site per generation
    r  : float  recombination rate per site per generation

    Unit conversion (validated against the original code)
    ------------------------------------------------------
    Converts to coalescent units using the FIXED reference size _N_REF
    (see module docstring for why an arbitrary/eliminable N_ref does not
    work here): theta = 4*_N_REF*mu, rho = 4*_N_REF*r, N_c = N/_N_REF,
    ta = t/(2*_N_REF). This reproduces the original formulas to float
    precision for any absolute (mu, r, N, t)
    """
    theta = 4.0 * _N_REF * mu
    rho = 4.0 * _N_REF * r
    N_c = N / _N_REF
    ta = t / (2.0 * _N_REF)
    prob = _prob_L_from_mut(L, ta, N_c, theta, rho)
    prob += _recent_shallow(L, ta, N_c, theta, rho)
    prob += _recent_deep(L, ta, N_c, theta, rho)
    if L > 3:
        prob += _two_recombs(L, ta, N_c, theta, rho)
    return prob


# ---------------------------------------------------------------------------
# Public interface
# ---------------------------------------------------------------------------

def ibs_spectrum(L, times, sizes, mu, r):
    """
    Expected number of IBS tracts of length >= L, per surveyed base pair, for a
    single population with piecewise-constant demographic history and constant
    rates. This is a SURVIVAL function in L, not a density -- see Returns.

    Parameters
    ----------
    L : int
        Tract length in base pairs.
    times : sequence of float
        Epoch boundary times [t1, t2, ...] in generations, in present-to-past
        order (t1 < t2 < ...). The number of size changes K = len(times).
    sizes : sequence of float
        Population sizes [N0, N1, ..., NK] in individuals (haploid).
        len(sizes) must equal len(times) + 1.
        N0 is the size from the present up to time t1,
        N1 is the size from t1 to t2, etc.
    mu : float
        Mutation rate per site per generation.
    r : float
        Recombination rate per site per generation.

    Returns
    -------
    float
        S(L) = expected number of IBS tracts of length >= L, per surveyed base
        pair. Multiply by the total surveyed sequence length to get the
        expected COUNT of tracts of length >= L.

    Notes — comparing to binned empirical data
    ------------------------------------------
    To compare against a per-bin, per-bp DENSITY (counts / (total_bp * width),
    as produced by bin_ibs_tracts.jl), difference S across the bin edges:

        y[i] = -(S(edges[i+1]) - S(edges[i])) / (edges[i+1] - edges[i])

    Alternatively, compare S(L) * total_bp directly against reverse-cumulative
    observed counts, as infer_onepop_cumulative.py does.

    Notes — validity at small L
    ---------------------------
    The formula is not monotonic below roughly 100 bp: S can increase with L
    there, so edge-differencing yields negative "densities". The original
    method was only ever applied above a cutoff for this reason -- Harris &
    Nielsen's user_manual.tex (lines 230, 247) prescribes
    min_tract_length = 100 bp for humans.

    Notes — Computational cost
    --------------------------
    For K epoch boundaries:
    - Requires 2*(K+1) evaluations of _prob_single_epoch.
    - For L < 200,000 each call invokes 2–4 evaluations of mpmath.hyp1f1
      (confluent hypergeometric function), the dominant cost at ~10–100 ms/call
      in pure-Python mpmath. A single grid point with K epochs costs O(K * 40 ms).
    - For L >= 200,000 only elementary arithmetic is used — fast.
    - Grid evaluation over M points costs M times the above (no shared work).

    Example
    -------
    >>> # Constant population of 10,000 individuals
    >>> ibs_spectrum(1000, [], [10_000], mu=1.25e-8, r=1e-8)

    >>> # Two epochs: size 5,000 from present to 1,000 gen ago, then 20,000
    >>> ibs_spectrum(1000, [1_000], [5_000, 20_000], mu=1.25e-8, r=1e-8)
    """
    times = list(times)
    sizes = list(sizes)

    if len(sizes) != len(times) + 1:
        raise ValueError(
            f"len(sizes) must equal len(times)+1, got {len(sizes)} and {len(times)+1}"
        )

    # Telescoping sum: spectrum(L) = Σ_k w_k * _prob_single_epoch(L, t_k, N_k)
    # Initialise with the stationary (present-day) contribution.
    prob_terms = []
    uncoal = 1.0  # fraction of pairs not yet coalesced

    # Contribution from first epoch (t=0, N=sizes[0])
    prob_terms.append(uncoal * _prob_single_epoch(L, 0.0, sizes[0], mu, r))

    time = 0.0
    for i, (dt, N_old, N_new) in enumerate(
        zip(
            [t - (times[i-1] if i > 0 else 0) for i, t in enumerate(times)],
            sizes[:-1],
            sizes[1:],
        )
    ):
        time += dt
        # Propagate uncoalesced fraction through the epoch.
        # Diploid pairwise-coalescence rate is 1/(2N) per generation (matches
        # the original code's coalescent-unit time_lapse(), see
        # test_ibs_spectrum_vs_original.py).
        uncoal *= exp(-dt / (2.0 * N_old))
        # Subtract old epoch's contribution at the boundary, add new epoch's
        prob_terms.append(-uncoal * _prob_single_epoch(L, time, N_old, mu, r))
        prob_terms.append( uncoal * _prob_single_epoch(L, time, N_new, mu, r))

    return math.fsum(prob_terms)


def ibs_spectrum_grid(L_grid, times, sizes, mu, r):
    """
    Evaluate the expected IBS spectrum over a discrete set of tract lengths.

    Parameters
    ----------
    L_grid : array-like of int
        Tract lengths in base pairs (need not be sorted).
    times : sequence of float
        Epoch boundary times in generations (see ``ibs_spectrum``).
    sizes : sequence of float
        Population sizes in individuals (see ``ibs_spectrum``).
    mu : float
        Mutation rate per site per generation.
    r : float
        Recombination rate per site per generation.

    Returns
    -------
    list of float
        S(L) at each L in L_grid, in the same order. S is a survival function
        (expected tracts of length >= L per surveyed bp)

    Notes
    -----
    Evaluations are independent for each L; no intermediate state is shared.
    Total cost scales as len(L_grid) × cost_per_point(K), where K = len(times).
    See ``ibs_spectrum`` for the per-point cost breakdown.

    Example
    -------
    >>> import numpy as np
    >>> L_grid = np.logspace(2, 5, 50).astype(int)
    >>> vals = ibs_spectrum_grid(L_grid, [1_000], [5_000, 20_000],
    ...                          mu=1.25e-8, r=1e-8)
    """
    return [ibs_spectrum(int(L), times, sizes, mu, r) for L in L_grid]
