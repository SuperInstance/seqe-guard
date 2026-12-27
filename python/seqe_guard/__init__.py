"""SeqE-Guard: online closed testing with sequential e-values.

Python port of the Rust crate ``seqe-guard``. Implements Algorithm 1 of
Fischer & Ramdas, "Admissible online closed testing must employ e-values"
(arXiv:2407.15733): simultaneous lower bounds on the number of true
discoveries in data-adaptively chosen query sets, in linear time, with all
state in the log domain. Independent implementation, not the authors' code.

Example:
    >>> guard = SeqEGuard(0.05)
    >>> for p in [0.4, 0.001, 0.9, 0.0002, 0.003, 0.7]:
    ...     guard.observe_p(p, kappa_calibrator(0.5), include=p <= 0.01)
    0
    0
    0
    1
    2
    2
    >>> guard.bound
    2
    >>> guard.true_discovery_lower_bound([1, 3])
    1
"""

from __future__ import annotations

import heapq
import math
from typing import Callable, Iterable, List, Optional

__version__ = "0.1.0"
__all__ = [
    "SeqEGuard",
    "kappa_calibrator",
    "log_calibrator",
    "threshold_calibrator",
    "bonferroni_rejections",
    "holm_rejections",
]

# A calibrator maps a p-value to a log e-value.
Calibrator = Callable[[float], float]


def _check_p(p: float) -> None:
    if math.isnan(p) or not 0.0 <= p <= 1.0:
        raise ValueError(f"p-value must be in [0, 1], got {p}")


def kappa_calibrator(kappa: float) -> Calibrator:
    """Vovk-Wang calibrator f(p) = kappa * p^(kappa-1), 0 < kappa < 1.

    Returns a function p -> log f(p). Kappa near 1 bets on frequent mild
    evidence (good for aggregating weak signals); kappa = 0.5 gives
    f(p) = 1 / (2 sqrt(p)).
    """
    if math.isnan(kappa) or not 0.0 < kappa < 1.0:
        raise ValueError(f"kappa must be in (0, 1), got {kappa}")

    def log_e(p: float) -> float:
        _check_p(p)
        if p == 0.0:
            return math.inf
        return math.log(kappa) + (kappa - 1.0) * math.log(p)

    return log_e


def log_calibrator(p: float) -> float:
    """Log calibrator f(p) = -ln p; returns log f(p)."""
    _check_p(p)
    if p == 0.0:
        return math.inf
    return math.log(-math.log(p)) if p < 1.0 else -math.inf


def threshold_calibrator(a: float) -> Calibrator:
    """All-or-nothing calibrator f(p) = 1/a if p <= a else 0.

    Warning: exact zeros freeze the SeqE-Guard product; prefer kappa.
    """
    if math.isnan(a) or not 0.0 < a <= 1.0:
        raise ValueError(f"threshold a must be in (0, 1], got {a}")

    def log_e(p: float) -> float:
        _check_p(p)
        return -math.log(a) if p <= a else -math.inf

    return log_e


class SeqEGuard:
    """SeqE-Guard state for one query path plus full log-e history.

    Indices are 0-based in arrival order. The bound holds simultaneously
    over all times and all query subsets with probability >= 1 - alpha,
    provided each e-value is valid conditional on the past
    (E[E_t | past] <= 1 under its null).
    """

    def __init__(self, alpha: float) -> None:
        if math.isnan(alpha) or not 0.0 < alpha < 1.0:
            raise ValueError(f"alpha must be in (0, 1), got {alpha}")
        self.alpha = alpha
        self._log_threshold = -math.log(alpha)
        self._bound = 0
        self._queried = 0
        self._active: List[float] = []  # max-heap via negated log e-values
        self._active_finite_log_sum = 0.0
        self._active_pos_inf = 0
        self._active_neg_inf = 0
        self._log_u = 0.0
        self._history: List[float] = []

    @property
    def seen(self) -> int:
        """Number of hypotheses observed so far."""
        return len(self._history)

    @property
    def queried_size(self) -> int:
        """Size |S_t| of the live query set."""
        return self._queried

    @property
    def bound(self) -> int:
        """True-discovery lower bound d_t for the live query set."""
        return self._bound

    def fdp_upper_bound(self) -> Optional[float]:
        """1 - d_t/|S_t| under the simultaneous guarantee; None if empty."""
        if self._queried == 0:
            return None
        return 1.0 - self._bound / self._queried

    def active_log_product(self) -> float:
        """Log of prod_{i in A union U} E_i, compared against ln(1/alpha)."""
        if self._active_neg_inf > 0 or self._log_u == -math.inf:
            return -math.inf
        if self._active_pos_inf > 0:
            return math.inf
        return self._active_finite_log_sum + self._log_u

    def observe_e(self, e: float, include: bool) -> int:
        """Observe e-value ``e >= 0``; ``include`` joins the query set."""
        if math.isnan(e) or e < 0.0:
            raise ValueError(f"e-value must be >= 0 and not NaN, got {e}")
        return self.observe_log_e(math.log(e) if e > 0 else -math.inf, include)

    def observe_log_e(self, log_e: float, include: bool) -> int:
        """Observe a log e-value (-inf = E 0, +inf = conclusive)."""
        if math.isnan(log_e):
            raise ValueError("log e-value must not be NaN")
        self._history.append(log_e)
        if include:
            self._queried += 1
            heapq.heappush(self._active, -log_e)
            if log_e == math.inf:
                self._active_pos_inf += 1
            elif log_e == -math.inf:
                self._active_neg_inf += 1
            else:
                self._active_finite_log_sum += log_e
            if self.active_log_product() >= self._log_threshold:
                self._bound += 1
                largest = -heapq.heappop(self._active)
                if largest == math.inf:
                    self._active_pos_inf -= 1
                elif largest == -math.inf:
                    self._active_neg_inf -= 1
                else:
                    self._active_finite_log_sum -= largest
        elif log_e < 0.0:
            self._log_u += log_e
        return self._bound

    def observe_p(self, p: float, calibrator: Calibrator, include: bool) -> int:
        """Observe a p-value converted by ``calibrator`` (p -> log e)."""
        return self.observe_log_e(calibrator(p), include)

    def true_discovery_lower_bound(self, subset: Iterable[int]) -> int:
        """Bound for an arbitrary post-hoc subset, by O(seen) replay.

        Covered by the same simultaneous 1 - alpha guarantee however the
        subset was chosen (Corollary 3.2 of the paper).
        """
        indices = list(subset)
        in_subset = [False] * len(self._history)
        for i in indices:
            if not 0 <= i < len(self._history):
                raise IndexError(
                    f"index {i} out of range: only {len(self._history)} seen"
                )
            if in_subset[i]:
                raise ValueError(f"duplicate index {i} in query subset")
            in_subset[i] = True
        replay = SeqEGuard(self.alpha)
        for i, log_e in enumerate(self._history):
            replay.observe_log_e(log_e, in_subset[i])
        return replay.bound

    def subset_fdp_upper_bound(self, subset: Iterable[int]) -> Optional[float]:
        """FDP upper bound 1 - d(S)/|S| for a post-hoc subset."""
        indices = list(subset)
        if not indices:
            return None
        d = self.true_discovery_lower_bound(indices)
        return 1.0 - d / len(indices)


def bonferroni_rejections(p_values: Iterable[float], alpha: float) -> int:
    """Number of Bonferroni rejections at family-wise level alpha."""
    ps = list(p_values)
    if not ps or math.isnan(alpha) or alpha <= 0.0:
        return 0
    threshold = alpha / len(ps)
    return sum(1 for p in ps if p <= threshold)


def holm_rejections(p_values: Iterable[float], alpha: float) -> int:
    """Number of Holm rejections at family-wise level alpha."""
    ps = sorted(p_values)
    if not ps or math.isnan(alpha) or alpha <= 0.0:
        return 0
    rejected = 0
    for i, p in enumerate(ps):
        if p <= alpha / (len(ps) - i):
            rejected += 1
        else:
            break
    return rejected
