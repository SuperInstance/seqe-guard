/**
 * SeqE-Guard: online closed testing with sequential e-values.
 *
 * TypeScript port of the Rust crate `seqe-guard`. Implements Algorithm 1 of
 * Fischer & Ramdas, "Admissible online closed testing must employ e-values"
 * (arXiv:2407.15733): simultaneous lower bounds on the number of true
 * discoveries in data-adaptively chosen query sets, in linear time, with
 * all state in the log domain. Independent implementation, not the
 * authors' code.
 */

/** A calibrator maps a p-value to a log e-value. */
export type Calibrator = (p: number) => number;

/**
 * Suggested bet-cap fraction for `guardedE` / `guardedLogE`:
 * `eps = 0.0089`, so the worst single-step loss it permits is
 * `-log10(eps) ≈ 2.05` dex. A documented suggestion, not a default:
 * the guard applies only through the guarded entry points, and `eps`
 * must be fixed before the stream is seen. Same value and reasoning
 * as the `e-process` crate's `DEFAULT_GUARD_EPS`.
 */
export const DEFAULT_GUARD_EPS = 0.0089;

function checkGuardEps(eps: number): void {
  if (Number.isNaN(eps) || !(eps > 0 && eps < 1)) {
    throw new RangeError(`bet-cap fraction eps must be in (0, 1), got ${eps}`);
  }
}

/**
 * Bet cap: `(1 - eps) * e + eps >= eps`. An e-value of exactly 0
 * freezes the SeqE-Guard product forever; the cap mixes the factor
 * with the no-bet factor 1 so one bad sample costs at most
 * `-log10(eps)` dex instead. Still an e-value whenever `e` is.
 */
export function guardedE(e: number, eps: number): number {
  if (Number.isNaN(e) || e < 0) {
    throw new RangeError(`e-value must be >= 0 and not NaN, got ${e}`);
  }
  checkGuardEps(eps);
  return (1 - eps) * e + eps;
}

/** Log-domain `guardedE`. `-Infinity` maps to exactly `ln eps`. */
export function guardedLogE(logE: number, eps: number): number {
  if (Number.isNaN(logE)) throw new RangeError("log e-value must not be NaN");
  checkGuardEps(eps);
  const a = Math.log1p(-eps) + logE;
  const b = Math.log(eps);
  if (a === Infinity) return Infinity;
  const [hi, lo] = a > b ? [a, b] : [b, a];
  return hi + Math.log1p(Math.exp(lo - hi));
}

function checkP(p: number): void {
  if (Number.isNaN(p) || p < 0 || p > 1) {
    throw new RangeError(`p-value must be in [0, 1], got ${p}`);
  }
}

/**
 * Vovk-Wang calibrator f(p) = kappa * p^(kappa-1), 0 < kappa < 1.
 * Returns p -> log f(p). Kappa near 1 bets on frequent mild evidence
 * (good for aggregating weak signals); kappa = 0.5 gives 1 / (2 sqrt(p)).
 */
export function kappaCalibrator(kappa: number): Calibrator {
  if (Number.isNaN(kappa) || !(kappa > 0 && kappa < 1)) {
    throw new RangeError(`kappa must be in (0, 1), got ${kappa}`);
  }
  return (p: number): number => {
    checkP(p);
    if (p === 0) return Infinity;
    return Math.log(kappa) + (kappa - 1) * Math.log(p);
  };
}

/** Log calibrator f(p) = -ln p; returns log f(p). */
export function logCalibrator(p: number): number {
  checkP(p);
  if (p === 0) return Infinity;
  if (p === 1) return -Infinity;
  return Math.log(-Math.log(p));
}

/**
 * All-or-nothing calibrator f(p) = 1/a if p <= a else 0.
 * Warning: exact zeros freeze the SeqE-Guard product; prefer kappa.
 */
export function thresholdCalibrator(a: number): Calibrator {
  if (Number.isNaN(a) || !(a > 0 && a <= 1)) {
    throw new RangeError(`threshold a must be in (0, 1], got ${a}`);
  }
  return (p: number): number => {
    checkP(p);
    return p <= a ? -Math.log(a) : -Infinity;
  };
}

/**
 * SeqE-Guard state for one query path plus full log-e history.
 * Indices are 0-based in arrival order. The bound holds simultaneously
 * over all times and all query subsets with probability >= 1 - alpha,
 * provided each e-value is valid conditional on the past.
 */
export class SeqEGuard {
  readonly alpha: number;
  private readonly logThreshold: number;
  private boundValue = 0;
  private queried = 0;
  private active: number[] = []; // max-heap of log e-values
  private activeFiniteLogSum = 0;
  private activePosInf = 0;
  private activeNegInf = 0;
  private logU = 0;
  private history: number[] = [];

  constructor(alpha: number) {
    if (Number.isNaN(alpha) || !(alpha > 0 && alpha < 1)) {
      throw new RangeError(`alpha must be in (0, 1), got ${alpha}`);
    }
    this.alpha = alpha;
    this.logThreshold = -Math.log(alpha);
  }

  /** Number of hypotheses observed so far. */
  get seen(): number {
    return this.history.length;
  }

  /** Size |S_t| of the live query set. */
  get queriedSize(): number {
    return this.queried;
  }

  /** True-discovery lower bound d_t for the live query set. */
  get bound(): number {
    return this.boundValue;
  }

  /** 1 - d_t/|S_t| under the simultaneous guarantee; null if empty. */
  fdpUpperBound(): number | null {
    if (this.queried === 0) return null;
    return 1 - this.boundValue / this.queried;
  }

  /** Log of prod_{i in A union U} E_i, compared against ln(1/alpha). */
  activeLogProduct(): number {
    if (this.activeNegInf > 0 || this.logU === -Infinity) return -Infinity;
    if (this.activePosInf > 0) return Infinity;
    return this.activeFiniteLogSum + this.logU;
  }

  private heapPush(x: number): void {
    const h = this.active;
    h.push(x);
    let i = h.length - 1;
    while (i > 0) {
      const parent = (i - 1) >> 1;
      if (h[parent] >= h[i]) break;
      [h[parent], h[i]] = [h[i], h[parent]];
      i = parent;
    }
  }

  private heapPopMax(): number {
    const h = this.active;
    const top = h[0];
    const last = h.pop() as number;
    if (h.length > 0) {
      h[0] = last;
      let i = 0;
      for (;;) {
        const left = 2 * i + 1;
        const right = left + 1;
        let largest = i;
        if (left < h.length && h[left] > h[largest]) largest = left;
        if (right < h.length && h[right] > h[largest]) largest = right;
        if (largest === i) break;
        [h[largest], h[i]] = [h[i], h[largest]];
        i = largest;
      }
    }
    return top;
  }

  /** Observe e-value `e >= 0`; `include` joins the query set. */
  observeE(e: number, include: boolean): number {
    if (Number.isNaN(e) || e < 0) {
      throw new RangeError(`e-value must be >= 0 and not NaN, got ${e}`);
    }
    return this.observeLogE(e > 0 ? Math.log(e) : -Infinity, include);
  }

  /** Observe a log e-value (-Infinity = E 0, +Infinity = conclusive). */
  observeLogE(logE: number, include: boolean): number {
    if (Number.isNaN(logE)) throw new RangeError("log e-value must not be NaN");
    this.history.push(logE);
    if (include) {
      this.queried += 1;
      this.heapPush(logE);
      if (logE === Infinity) this.activePosInf += 1;
      else if (logE === -Infinity) this.activeNegInf += 1;
      else this.activeFiniteLogSum += logE;
      if (this.activeLogProduct() >= this.logThreshold) {
        this.boundValue += 1;
        const largest = this.heapPopMax();
        if (largest === Infinity) this.activePosInf -= 1;
        else if (largest === -Infinity) this.activeNegInf -= 1;
        else this.activeFiniteLogSum -= largest;
      }
    } else if (logE < 0) {
      this.logU += logE;
    }
    return this.boundValue;
  }

  /** Observe a p-value converted by `calibrator` (p -> log e). */
  observeP(p: number, calibrator: Calibrator, include: boolean): number {
    return this.observeLogE(calibrator(p), include);
  }

  /**
   * Observe an e-value with the bet cap applied first: the factor
   * entering the product is `guardedE(e, eps) >= eps`, so a zero costs
   * at most `-log10(eps)` dex instead of freezing the product.
   * Opt-in: `observeE` is unchanged.
   */
  observeEGuarded(e: number, eps: number, include: boolean): number {
    return this.observeLogE(Math.log(guardedE(e, eps)), include);
  }

  /** Log-domain `observeEGuarded`. */
  observeLogEGuarded(logE: number, eps: number, include: boolean): number {
    return this.observeLogE(guardedLogE(logE, eps), include);
  }

  /**
   * Bound for an arbitrary post-hoc subset, by O(seen) replay.
   * Covered by the same simultaneous 1 - alpha guarantee however the
   * subset was chosen (Corollary 3.2 of the paper).
   */
  trueDiscoveryLowerBound(subset: Iterable<number>): number {
    const inSubset = new Array<boolean>(this.history.length).fill(false);
    for (const i of subset) {
      if (!Number.isInteger(i) || i < 0 || i >= this.history.length) {
        throw new RangeError(
          `index ${i} out of range: only ${this.history.length} seen`,
        );
      }
      if (inSubset[i]) throw new RangeError(`duplicate index ${i} in query subset`);
      inSubset[i] = true;
    }
    const replay = new SeqEGuard(this.alpha);
    this.history.forEach((logE, i) => replay.observeLogE(logE, inSubset[i]));
    return replay.bound;
  }

  /** FDP upper bound 1 - d(S)/|S| for a post-hoc subset. */
  subsetFdpUpperBound(subset: Iterable<number>): number | null {
    const indices = [...subset];
    if (indices.length === 0) return null;
    return 1 - this.trueDiscoveryLowerBound(indices) / indices.length;
  }
}

/** Number of Bonferroni rejections at family-wise level alpha. */
export function bonferroniRejections(pValues: Iterable<number>, alpha: number): number {
  const ps = [...pValues];
  if (ps.length === 0 || Number.isNaN(alpha) || alpha <= 0) return 0;
  const threshold = alpha / ps.length;
  return ps.filter((p) => p <= threshold).length;
}

/** Number of Holm rejections at family-wise level alpha. */
export function holmRejections(pValues: Iterable<number>, alpha: number): number {
  const ps = [...pValues].sort((a, b) => a - b);
  if (ps.length === 0 || Number.isNaN(alpha) || alpha <= 0) return 0;
  let rejected = 0;
  for (let i = 0; i < ps.length; i++) {
    if (ps[i] <= alpha / (ps.length - i)) rejected += 1;
    else break;
  }
  return rejected;
}
