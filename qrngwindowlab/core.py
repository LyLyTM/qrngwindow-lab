"""Exact toy model of adaptive extraction-window length for a QRNG whose
min-entropy is non-stationary (inspired by the abstract of arXiv:2612.38484).

Self-defined model, everything exact with fractions.Fraction:

- The entropy source emits iid bits with P(bit=1) = p >= 1/2, so the
  per-bit min-entropy is H = -log2(p).  Logs are never computed: an output
  length m extracted from n bits is *safe* iff 2**m * p**n <= 1, an exact
  rational inequality.
- Each step: an observation window of W_o bits is drawn at the current
  regime p_obs; the estimate is p_hat = max(k, W_o-k)/W_o.  The chosen
  output length for the following extraction window of W_e bits (drawn at
  regime p_ext, possibly already changed) is the largest m with
  2**m * p_hat**W_e <= 1, minus a base correction c0 (confidence margin)
  and, when armed, an extra heterogeneity correction.
- A window is *flagged* for over-extraction when m exceeds the truly safe
  length for p_ext.  Metrics follow the paper's abstract: total output
  over accepted (unflagged) windows and the fraction of flagged windows,
  plus expected excess bits on flagged windows and accepted rate per raw
  extraction bit consumed.
- Policies: fixed window; heterogeneity switching (compare the two most
  recent block estimates, shrink/grow the next windows); correction term
  (extra bits subtracted when heterogeneity is high, up to rejecting the
  window); both; and an oracle that knows p_ext.  Expectations are exact:
  binomial pmfs over observation counts, DP over the policy state
  (previous block estimate, mode, correction armed).
"""

from fractions import Fraction
from functools import lru_cache
from math import comb

F = Fraction
REJECT = 10 ** 6  # correction so large the window outputs nothing


@lru_cache(maxsize=None)
def binom_pmf(n, p):
    """Exact pmf of Bin(n, p) as a tuple of Fractions indexed by k."""
    q = 1 - p
    return tuple(F(comb(n, k)) * p ** k * q ** (n - k) for k in range(n + 1))


@lru_cache(maxsize=None)
def safe_output(n, p):
    """Largest m >= 0 with 2**m * p**n <= 1 (exact, no logs)."""
    if p <= F(1, 2):
        return n
    if p >= 1:
        return 0
    lo, hi = 0, n
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if F(2) ** mid * p ** n <= 1:
            lo = mid
        else:
            hi = mid - 1
    return lo


def estimate_p(k, w):
    """p_hat from k ones in w bits: max(k, w-k)/w (>= 1/2)."""
    return F(max(k, w - k), w)


@lru_cache(maxsize=None)
def phat_dist(w_obs, p_obs):
    """Distribution of p_hat: tuple of (p_hat, probability), aggregated."""
    agg = {}
    for k, pk in enumerate(binom_pmf(w_obs, p_obs)):
        if pk:
            ph = estimate_p(k, w_obs)
            agg[ph] = agg.get(ph, F(0)) + pk
    return tuple(sorted(agg.items()))


def chosen_from_phat(p_hat, w_ext, correction=0):
    return max(0, safe_output(w_ext, p_hat) - correction)


def chosen_output(k, w_obs, w_ext, correction=0):
    return chosen_from_phat(estimate_p(k, w_obs), w_ext, correction)


# ---------------------------------------------------------------- policies
# plan(state) -> (w_obs, w_ext, correction); update(state, p_hat) -> state.

class FixedPolicy:
    def __init__(self, w_obs, w_ext, base=0):
        self.w_obs, self.w_ext, self.base = w_obs, w_ext, base

    def initial_state(self):
        return None

    def plan(self, state):
        return self.w_obs, self.w_ext, self.base

    def update(self, state, p_hat):
        return None


class AdaptivePolicy:
    """Heterogeneity switching and/or correction term.

    state = (prev_p_hat or None, mode, armed).  After each observation
    block the heterogeneity index D = |p_hat - prev_p_hat| is compared
    with tau: D > tau shrinks the next windows one rung (if switch) and
    arms the extra correction; D <= tau grows them one rung back.
    """

    def __init__(self, ladder, tau, base=0, correction=0, switch=True,
                 start=None):
        self.ladder = ladder          # list of (w_obs, w_ext), small -> large
        self.tau = tau
        self.base = base
        self.correction = correction
        self.switch = switch
        self.start = len(ladder) - 1 if start is None else start

    def initial_state(self):
        return (None, self.start, False)

    def plan(self, state):
        _, mode, armed = state
        w_obs, w_ext = self.ladder[mode]
        return w_obs, w_ext, self.base + (self.correction if armed else 0)

    def update(self, state, p_hat):
        prev, mode, _ = state
        if prev is None:
            return (p_hat, mode, False)
        het = abs(p_hat - prev) > self.tau
        if self.switch:
            mode = max(0, mode - 1) if het else min(len(self.ladder) - 1,
                                                    mode + 1)
        return (p_hat, mode, het)


class OraclePolicy:
    """Knows p_ext; handled specially in simulate (m = truly safe)."""

    def __init__(self, w_ext):
        self.w_ext = w_ext

    def initial_state(self):
        return None

    def plan(self, state):
        return 0, self.w_ext, 0

    def update(self, state, p_hat):
        return None


# ---------------------------------------------------------------- simulate

def simulate(policy, schedule):
    """Exact expectations over a regime schedule [(p_obs, p_ext), ...]."""
    oracle = isinstance(policy, OraclePolicy)
    dist = {policy.initial_state(): F(1)}
    acc = flagged = excess = chosen = consumed = F(0)
    for p_obs, p_ext in schedule:
        new_dist = {}
        for state, prob in dist.items():
            w_obs, w_ext, corr = policy.plan(state)
            consumed += prob * w_ext
            m_safe = safe_output(w_ext, p_ext)
            if oracle:
                acc += prob * m_safe
                chosen += prob * m_safe
                ns = policy.update(state, None)
                new_dist[ns] = new_dist.get(ns, F(0)) + prob
                continue
            for p_hat, pk in phat_dist(w_obs, p_obs):
                w = prob * pk
                m = chosen_from_phat(p_hat, w_ext, corr)
                chosen += w * m
                if m > m_safe:
                    flagged += w
                    excess += w * (m - m_safe)
                else:
                    acc += w * m
                ns = policy.update(state, p_hat)
                new_dist[ns] = new_dist.get(ns, F(0)) + w
        dist = new_dist
    return {
        "accepted": acc,
        "flagged": flagged,
        "excess": excess,
        "chosen": chosen,
        "consumed": consumed,
        "steps": len(schedule),
    }


def schedule_constant(p, steps):
    return [(p, p)] * steps


def schedule_step(p_before, p_after, at, steps, lag=0):
    """Regime changes at step `at` for extraction; observation sees it
    `lag` steps later (stale estimate) or earlier if lag < 0."""
    out = []
    for t in range(steps):
        p_ext = p_after if t >= at else p_before
        p_obs = p_after if t >= at + lag else p_before
        out.append((p_obs, p_ext))
    return out


def schedule_drift(p_start, p_end, steps):
    if steps == 1:
        return [(p_start, p_start)]
    out = []
    for t in range(steps):
        p = p_start + (p_end - p_start) * F(t, steps - 1)
        out.append((p, p))
    return out


def schedule_oscillate(p_lo, p_hi, period, steps):
    return [(p_hi, p_hi) if (t // period) % 2 else (p_lo, p_lo)
            for t in range(steps)]


def window_stats(w_obs, w_ext, p_obs, p_ext, correction=0):
    """One window, no policy state: (E[accepted], P(flag), E[excess])."""
    m_safe = safe_output(w_ext, p_ext)
    acc = flagged = excess = F(0)
    for p_hat, pk in phat_dist(w_obs, p_obs):
        m = chosen_from_phat(p_hat, w_ext, correction)
        if m > m_safe:
            flagged += pk
            excess += pk * (m - m_safe)
        else:
            acc += pk * m
    return acc, flagged, excess


def overextract_prob(w_obs, w_ext, p_obs, p_ext, correction=0):
    return window_stats(w_obs, w_ext, p_obs, p_ext, correction)[1]


def expected_chosen(w_obs, w_ext, p_obs, correction=0):
    return sum(pk * chosen_from_phat(ph, w_ext, correction)
               for ph, pk in phat_dist(w_obs, p_obs))
