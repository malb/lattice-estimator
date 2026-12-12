# -*- coding: utf-8 -*-
"""
EXAMPLES::
    >>> from estimator import prob
    >>> from estimator.nd import SparseTernary
    >>> # guess no coordinates: we will do one guess, and hit with probability 1
    >>> prob.guessing_set_and_hit_probability(0, SparseTernary(16, 16, 512), 0)
    (1, 1.0)
    >>> # guess 16 coordinates are all zero
    >>> prob.guessing_set_and_hit_probability(16, SparseTernary(16, 16, 512), 0)
    (1, 0.350436753852275)
    >>> # guess 16 coordinates have total Hamming weight at most 1
    >>> prob.guessing_set_and_hit_probability(16, SparseTernary(16, 16, 512), 1)
    (33, 0.736293996803598)

"""

from sage.all import binomial, ZZ, log, ceil, RealField, oo, exp, RDF, cached_function
from sage.all import RealDistribution, RR, sqrt, prod, erf
from .conf import max_n_cache
from .nd import NoiseDistribution
from .util import LazyEvaluation


chi_squared_cdf = LazyEvaluation(lambda i: RealDistribution('chisquared', i).cum_distribution_function, 2*max_n_cache)


def conditional_chi_squared(d1, d2, lt, l2):
    """
    Probability that a gaussian sample (var=1) of dim d1+d2 has length at most
    lt knowing that the d2 first coordinates have length at most l2

    :param d1: Dimension of non length-bounded coordinates
    :param d2: Dimension of length-bounded coordinates
    :param lt: Length threshold (maximum length of whole vector)
    :param l2: Length threshold for the first d2 coordinates.

    EXAMPLE::
        >>> from estimator import prob
        >>> prob.conditional_chi_squared(100, 5, 105, 1)
        0.6358492948586715

        >>> prob.conditional_chi_squared(100, 5, 105, 5)
        0.5764336909205551

        >>> prob.conditional_chi_squared(100, 5, 105, 10)
        0.5351747076352109

        >>> prob.conditional_chi_squared(100, 5, 50, 10)
        1.170759720628...e-06

        >>> prob.conditional_chi_squared(100, 5, 50, .7)
        5.4021875103989546e-06
    """
    D1, D2 = chi_squared_cdf[d1], chi_squared_cdf[d2]
    l2 = RR(l2)

    PE2 = D2(l2)
    # In large dim, we can get underflow leading to NaN
    # When this happens, assume lifting is successfully (underestimating security)
    if PE2==0:
        raise ValueError("Numerical underflow in conditional_chi_squared")

    steps = 5 * (d1 + d2)

    # Numerical computation of the integral
    proba = 0.
    for i in range(steps)[::-1]:
        l2_min = i * l2 / steps
        l2_mid = (i + .5) * l2 / steps
        l2_max = (i + 1) * l2 / steps

        PC2 = (D2(l2_max) - D2(l2_min)) / PE2
        PE1 = D1(lt - l2_mid)

        proba += PC2 * PE1

    return proba


def gaussian_cdf(mu, sigma, t):
    """
    Compute the cdf of a continuous gaussian random variable with mean mu and standard deviation
    sigma (i.e. computes Pr(X <= t), where X is a gaussian random variable).

    :params mu: the mean of the gaussian random variable.
    :params sigma: the standard deviation of the gaussian random variable.
    :params t: the limit at which to calculate the cdf.

    :returns: the evaluation of the cdf at t.
    """
    return RR((1/2)*(1 + erf((t - mu)/(sqrt(2)*sigma))))


def mitm_babai_probability(r, stddev, fast=False):
    """
    Compute the "e-admissibility" probability associated to the mitm step, according to
    [WAHC:SonChe19]_

    :params r: the squared GSO lengths
    :params stddev: the std.dev of the error distribution
    :param fast: toggle for setting p = 1 (faster, but underestimates security)
    :return: probability for the mitm process
    """
    if fast:
        # overestimate the probability -> underestimate security
        return 1

    # Note: `r` contains *square norms*, so convert to non-square norms.
    # Follow the proof of Lemma 4.2 [WAHC:SonChe19]_, because that one uses standard deviation.
    xs = [sqrt(.5 * ri) / stddev for ri in r]
    # Using RDF.pi() to prevent memory leakage:
    # see https://ask.sagemath.org/question/45863/memory-usage-strictly-increasing-on-sage-interactive-shell/
    p = prod(RR(erf(x) - (1 - exp(-x**2)) / (x * sqrt(RDF.pi()))) for x in xs)
    assert 0.0 <= p <= 1.0
    return p


def unreduced_secret_axes(r, xi, rel_tol=1e-9):
    """
    Number of trailing Gram-Schmidt vectors of a reduced q-ary basis that are still (±) the scaled
    secret axes ξ⋅e_i, i.e. that lattice reduction is unchanged.

    In the embedding ``[q I_m | A_{n}; 0 | ξ I_{n}]`` such a vector has squared norm exactly ξ², so
    we count the trailing entries of `r` equal to ξ² up to a relative tolerance. Simulated profiles
    reproduce ξ² to within a relative 1e-15 there, while the first reduced vector is off by 1e-4 or
    more, so the two are well separated.

    :param r: squared Gram-Schmidt norms
    :param xi: scaling factor ξ of the identity part
    :param rel_tol: relative tolerance for recognising ξ²

    EXAMPLE::

        >>> from estimator import prob
        >>> prob.unreduced_secret_axes([100.0, 25.0, 4.0, 4.0, 4.0], 2)
        3
        >>> prob.unreduced_secret_axes([100.0, 25.0, 4.0, 4.0, 3.9], 2)
        0

    """
    squared = RR(xi) ** 2
    count = 0
    for r_ in reversed(r):
        if abs(RR(r_) / squared - 1) > rel_tol:
            break
        count += 1
    return count


def babai(r, norm, xi=None, p_zero=None, rel_tol=1e-9):
    """
    Babai probability following [JMC:Wunderer19]_.

    :param r: squared Gram-Schmidt norms
    :param norm: expected norm of the target vector
    :param xi: scaling factor ξ of the secret part of a Bai-Galbraith embedding, see below
    :param p_zero: probability that a coefficient of the secret is zero, see below

    The model of [JMC:Wunderer19]_ assumes the target is distributed uniformly on a sphere of
    radius ``norm``, which is appropriate wherever lattice reduction has mixed the coordinates.

    When ``xi`` and ``p_zero`` are both given, the trailing Gram-Schmidt vectors that reduction has
    left as the scaled secret axes ξ⋅e_i are instead treated exactly. For such a vector the
    coefficient of the target ``(e | -ξ⋅s)`` is ⟨t, ξ⋅e_i⟩/ξ² = -s_i, so Babai's nearest plane
    returns the planted vector only if that secret coefficient is zero, which happens with
    probability ``p_zero``. The spherical model cannot see this, as it spreads the norm evenly over
    all coordinates, and so grossly overestimates the probability of a successful lift on a basis
    whose secret block is unreduced.

    .. note :: The coefficients are treated as independent, as in the spherical model. For a secret
       of fixed Hamming weight they are negatively correlated, so this is an upper bound.

    EXAMPLE::

        >>> from estimator import prob
        >>> r = [100.0, 25.0] + [4.0] * 8
        >>> prob.babai(r, 12)  # doctest: +ELLIPSIS
        6.92411449998...e-07

    The eight trailing vectors of squared norm ξ² = 4 are secret axes, so the lift succeeds only if
    those eight secret coefficients vanish. Here that is more likely than the spherical model
    assumes, in the sparse regime of issue #226 it is far less likely::

        >>> prob.babai(r, 12, xi=2, p_zero=0.9)  # doctest: +ELLIPSIS
        0.01573596911...

    """
    if xi is not None and p_zero is not None:
        axes = unreduced_secret_axes(r, xi, rel_tol=rel_tol)
        if axes:
            p_axes = RR(p_zero) ** axes
            r = r[: len(r) - axes]
            # with at most one coordinate left the spherical model degenerates
            return p_axes * (babai(r, norm) if len(r) > 1 else RR(1))

    denom = float(2 * norm) ** 2
    T = RealDistribution("beta", ((len(r) - 1) / 2, 1.0 / 2))
    probs = [1 - T.cum_distribution_function(1 - r_ / denom) for r_ in r]
    return prod(probs)


def drop(n, h, k, fail=0, rotations=False):
    """
    Probability that ``k`` randomly sampled components have ``fail`` non-zero components amongst
    them.

    :param n: LWE dimension `n > 0`
    :param h: number of non-zero components
    :param k: number of components to ignore
    :param fail: we tolerate ``fail`` number of non-zero components amongst the `k` ignored
        components
    :param rotations: consider rotations of the basis to exploit ring structure (NTRU only)
    """

    N = n  # population size
    K = n - h  # number of success states in the population
    n = k  # number of draws
    k = n - fail  # number of observed successes
    prob_drop = binomial(K, k) * binomial(N - K, n - k) / binomial(N, n)
    if rotations:
        return 1 - (1 - prob_drop) ** N
    else:
        return prob_drop


def amplify(target_success_probability, success_probability, majority=False):
    """
    Return the number of trials needed to amplify current `success_probability` to
    `target_success_probability`

    :param target_success_probability: targeted success probability < 1
    :param success_probability: targeted success probability < 1
    :param majority: if `True` amplify a decisional problem, not a computational one
       if `False` then we assume that we can check solutions, so one success suffices

    :returns: number of required trials to amplify
    """
    if target_success_probability < success_probability:
        return ZZ(1)
    if success_probability == 0.0:
        return oo

    prec = max(
        53,
        2 * ceil(abs(float(log(success_probability, 2)))),
        2 * ceil(abs(float(log(1 - success_probability, 2)))),
        2 * ceil(abs(float(log(target_success_probability, 2)))),
        2 * ceil(abs(float(log(1 - target_success_probability, 2)))),
    )
    prec = min(prec, 2048)
    RR = RealField(prec)

    success_probability = RR(success_probability)
    target_success_probability = RR(target_success_probability)

    try:
        if majority:
            eps = success_probability / 2
            return ceil(2 * log(2 - 2 * target_success_probability) / log(1 - 4 * eps**2))
        else:
            # target_success_probability = 1 - (1-success_probability)^trials
            return ceil(log(1 - target_success_probability) / log(1 - success_probability))
    except ValueError:
        return oo


def amplify_sigma(target_advantage, sigma, q):
    """
    Amplify distinguishing advantage for a given σ and q

    :param target_advantage:
    :param sigma: (Lists of) Gaussian width parameters
    :param q: Modulus q > 0

    """
    try:
        sigma = sum(sigma_**2 for sigma_ in sigma).sqrt()
    except TypeError:
        pass
    if sigma > 16 * q:
        return oo

    # Using RDF.pi() to prevent memory leakage:
    # see https://ask.sagemath.org/question/45863/memory-usage-strictly-increasing-on-sage-interactive-shell/
    advantage = float(exp(-float(RDF.pi()) * (float(sigma / q) ** 2)))
    return amplify(target_advantage, advantage, majority=True)


@cached_function
def guessing_set_and_hit_probability(zeta: int, dist: NoiseDistribution, hw: int):
    """
    Guessing set and corresponding hit probability for guessing ζ coordinates from a vector drawn from `dist`.
    We guess all such subvectors up to Hamming weight `hw`, and compute the probability that at least one of
    these guesses is correct. We return the raw guessing set size, i.e., no MitM speedup.

    :param zeta: the length of the subvector we guess
    :param dist: the distribution from which the entire vector is drawn
    :param hw: the maximum Hamming weight of the subvectors we guess

    :returns: a tuple (search_space, hit_probability) where `search_space` is the number of guesses, and
    `hit_probability` is the probability that at least one of these guesses is correct.

    """
    if zeta > dist.n:
        raise ValueError(f"Trying to guess {zeta} coordinates of a vector of length {dist.n}")

    if zeta == 0:
        # no guessing to do: we will do one call, and hit with probability 1
        search_space = 1
        hit_probability = 1.0
        return search_space, hit_probability

    else:
        # we form the set of all vectors of weight hw when drawing from dist
        # the total number of non-zero entries
        h = dist.hamming_weight
        # e.g. (-1, 1) -> two non-zero per entry
        base = dist.bounds[1] - dist.bounds[0]
        # our starting hw
        min_hw = max(0, zeta - dist.n + h)
        max_hw = min(zeta, h)

        if hw < min_hw:
            raise ValueError(f"hw={hw} < min feasible hw={min_hw}")
        if hw > max_hw:
            raise ValueError(f"hw={hw} > max feasible hw={max_hw}")

        # calculate the number of elements of exactly hw and the probability this segment has weight exactly hw
        if hw == 0:
            search_space = binomial(zeta, hw)
        elif base == oo:
            search_space = oo
        else:
            search_space = binomial(zeta, hw) * base**hw

        probability = RR(drop(dist.n, h, zeta, fail=hw))

        if hw > min_hw:
            # recurse using cached values for smaller hw
            prev_search_space, prev_probability = guessing_set_and_hit_probability(
                zeta, dist, hw - 1
            )
            search_space += prev_search_space
            probability += prev_probability

        return search_space, probability
