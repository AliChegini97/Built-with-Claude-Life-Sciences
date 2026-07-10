"""
Posterior-Transform Variable-Essentiality Scoring
=================================================

The redesign of the 1D-likelihood method (``likelihood_1d_variability.py``, kept as
the legacy baseline). Instead of hard-thresholding each cell line's log-likelihood
ratio and taking the Shannon entropy of the binary states, this module keeps the
**continuous per-line posterior** ``P(essential | x)`` and scores each gene's
cross-line variability with a **pluggable registry** of statistics.

**Single input: the posterior matrix.** This module takes an already-computed
posterior probability matrix ``P(essential | x)`` (cell lines x genes, values in
``[0, 1]``) as its only data input. It does *not* see the gene-effect scores or the
control gene sets, and it does not fit the transform itself — build the posterior
upstream (e.g. ``mixture_kde_posterior.transform_effect_matrix``, or inject DepMap's
released ``CRISPRGeneDependency.csv``) and hand it in. Whatever the source, the
posterior is already calibrated so that ``P = 0.5`` **is** the essentiality boundary
(``b0``) on every cell line.

Design:

- **Cohort-agnostic.** The posterior matrix is expected to be already restricted to
  the target cohort (any set of cell lines). Nothing is hardcoded to a lineage;
  "myeloid" is only the worked example in the scripts.
- **Boundary is fixed by construction.** Because ``P`` is calibrated, ``b0 = 0.5``.
  The gate uses a symmetric **fixed margin** around it (one knob, ``tail``): a line is
  *confidently essential* when ``P >= 1 - tail`` and *confidently non-essential* when
  ``P <= tail`` (default ``tail = 0.1`` -> thresholds ``0.9`` / ``0.1``). No per-line
  refit and no control genes are needed to place the boundary.
- **Posterior transform kills the "death vs. more death" artifact.** A gene lethal in
  every line, whatever the magnitude, saturates to ``P ~= 1`` and so has near-zero
  cross-line spread — it cannot pass the two-sided gate.
- **Gate, not a score.** ``n_ess`` = # lines with ``P >= p_ess`` (confidently
  essential), ``n_non`` = # lines with ``P <= p_non`` (confidently non-essential). The
  two-sided gate ``n_ess >= k AND n_non >= k`` is the "must cross the boundary" filter
  and the death-vs-death guard; ranking is a *separate* axis (the chosen scorer).
- **Pluggable scoring registry** (``SCORE_METHODS`` / ``get_score_method``), mirroring
  the repo's ``BOUNDARY_METHODS`` / ``OVERLAP_METRICS`` registries. Every scorer has a
  uniform signature ``(post_df, gate_df, eps)`` and returns a per-gene ``pd.Series``;
  the caller picks by name and compares variants downstream. The committed default is
  ``"bimodal"``.
- **Significance / quality flags** are *separate* helpers, not folded into the score:
  a within-gene 1-vs-2-component modality statistic (:func:`within_gene_modality`),
  a leave-lines-out stability flag (:func:`leave_lines_out_stability`), and a
  Beta-U epsilon-stability flag (:func:`beta_u_epsilon_stability`). At small cohort
  sizes formal significance for a *rare* (<~ ``k``-line) subtype is underpowered
  regardless of the null; these helpers report that honestly rather than hide it.

Nothing in this module mutates ``likelihood_1d_variability.py``; that function is the
legacy comparison baseline the scripts still run.
"""

from __future__ import annotations

from typing import Callable, Dict, Tuple

import numpy as np
import pandas as pd

# The committed default ranking statistic (see the redesign plan). ``"bimodal"`` reads
# the whole per-line posterior shape and targets a two-subtype split; it is epsilon-free
# (moment-based) and vectorized. Alternatives live in SCORE_METHODS for comparison.
DEFAULT_METHOD = "bimodal"

# Default symmetric gate margin on the posterior scale (see module docstring).
DEFAULT_TAIL = 0.1


# ---------------------------------------------------------------------------
# 1. Boundaries + gate (posterior scale)
# ---------------------------------------------------------------------------
def gate_thresholds(tail: float = DEFAULT_TAIL) -> Tuple[float, float]:
    """The confident non-essential / essential posterior thresholds ``(p_non, p_ess)``.

    ``b0 = 0.5`` is the essentiality crossover by construction; the gate places a
    symmetric margin around it: ``p_non = tail`` (a line is confidently non-essential
    when ``P <= p_non``) and ``p_ess = 1 - tail`` (confidently essential when
    ``P >= p_ess``). ``tail`` must lie in ``(0, 0.5)``.
    """
    if not 0.0 < tail < 0.5:
        raise ValueError(f"tail must be in (0, 0.5); got {tail!r}.")
    return float(tail), float(1.0 - tail)


def gate_counts(posterior_matrix: pd.DataFrame, tail: float = DEFAULT_TAIL) -> pd.DataFrame:
    """Per-gene confident-line counts on the posterior scale.

    ``n_ess`` = # lines with ``P >= p_ess`` (confidently essential), ``n_non`` = # lines
    with ``P <= p_non`` (confidently non-essential), ``n_valid`` = # lines the gene is
    measured in. ``NaN`` posteriors are excluded automatically (NaN comparisons are
    False, and are not counted as valid).
    """
    p_non, p_ess = gate_thresholds(tail)
    P = posterior_matrix.to_numpy(dtype=float)
    finite = np.isfinite(P)
    with np.errstate(invalid="ignore"):
        ess_mask = (P >= p_ess) & finite
        non_mask = (P <= p_non) & finite
    return pd.DataFrame(
        {
            "n_ess": ess_mask.sum(axis=0).astype(float),
            "n_non": non_mask.sum(axis=0).astype(float),
            "n_valid": finite.sum(axis=0).astype(float),
        },
        index=posterior_matrix.columns,
    )


def gate_mask(gate_df: pd.DataFrame, k: int = 3) -> pd.Series:
    """The two-sided "must cross the boundary" gate: ``n_ess >= k AND n_non >= k``."""
    return (gate_df["n_ess"] >= k) & (gate_df["n_non"] >= k)


# ---------------------------------------------------------------------------
# 2. Scoring registry  (each scorer: raw per-gene Series; gating applied by the caller)
# ---------------------------------------------------------------------------
def _score_bimodal(post_df, gate_df, eps=1e-3):
    """Bimodality coefficient of the per-line posterior, per gene (epsilon-free).

    ``BC = (skew^2 + 1) / kurtosis`` (kurtosis = excess + 3). Higher = more mass at
    both extremes (a two-subtype split); ``BC > ~0.555`` classically flags bimodality.
    Moment-based, so no rail clip is needed. Genes with < 3 finite lines or zero
    variance score 0.
    """
    g = post_df.skew(axis=0)
    kur = post_df.kurt(axis=0) + 3.0  # pandas .kurt is excess (Fisher)
    with np.errstate(invalid="ignore", divide="ignore"):
        bc = (g ** 2 + 1.0) / kur
    bc = bc.replace([np.inf, -np.inf], np.nan).fillna(0.0)
    return bc.clip(lower=0.0)


def _score_beta_u(post_df, gate_df, eps=1e-3):
    """Beta-U: method-of-moments Beta fit of the clipped posterior, scored by U-ness
    (mass at both extremes). ``u = -(log alpha + log beta)`` -- large when both shape
    parameters are small (U-shaped). Epsilon-sensitive by construction (the clip and
    the sigma_E >> sigma_N posterior floor move the lobes); pair with
    :func:`beta_u_epsilon_stability`.
    """
    p = post_df.clip(eps, 1.0 - eps)
    m = p.mean(axis=0)
    v = p.var(axis=0, ddof=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        common = m * (1.0 - m) / v - 1.0
        alpha = (m * common).clip(lower=1e-9)
        beta = ((1.0 - m) * common).clip(lower=1e-9)
        u = -(np.log(alpha) + np.log(beta))
    u = u.where(v > 0, 0.0)
    return u.replace([np.inf, -np.inf], np.nan).fillna(0.0).clip(lower=0.0)


def _score_posterior_std(post_df, gate_df, eps=1e-3):
    """Standard deviation of the per-line posterior, per gene (a symmetric-spread
    baseline; buries rare hits -- kept for comparison)."""
    return post_df.std(axis=0, ddof=0).fillna(0.0)


def _score_entropy(post_df, gate_df, eps=1e-3):
    """Shannon entropy of the mean posterior treated as a Bernoulli -- the soft analog
    of the legacy Likelihood1D entropy (comparison baseline). NB: this is the entropy of
    the *mean*, so it peaks whenever the average posterior is ~0.5 and cannot tell a
    genuine crossing from a uniformly-ambiguous gene; :func:`_score_cross_entropy` is the
    cross-line version that can."""
    p_bar = post_df.mean(axis=0).clip(1e-9, 1 - 1e-9)
    h = -(p_bar * np.log2(p_bar)) - ((1 - p_bar) * np.log2(1 - p_bar))
    return h.fillna(0.0)


def _binary_entropy(p):
    """Binary (base-2) Shannon entropy, clipped away from the log singularities."""
    p = np.clip(p, 1e-12, 1.0 - 1e-12)
    return -(p * np.log2(p)) - ((1.0 - p) * np.log2(1.0 - p))


def _score_cross_entropy(post_df, gate_df, eps=1e-3):
    """Cross-line entropy: the **Jensen-Shannon divergence** of the per-line Bernoulli
    posteriors, per gene -- equivalently the **mutual information** ``I(essential; line)``
    in bits,

        ``JS = H( mean_i P_i )  -  mean_i H(P_i)``

    with ``H`` the binary entropy. It is the entropy *decomposition* across cell lines:
    the marginal uncertainty about essentiality minus the average uncertainty once you
    know the line, i.e. how many bits the line identity tells you about essentiality.

    High = essentiality is strongly line-dependent (a genuine crossing). Unlike the
    mean-entropy ``"entropy"`` baseline, a flat/ambiguous gene (every line ``P ~ 0.5``)
    scores ~0 because its within-line entropy is already ~1 bit, and a pan-essential /
    pan-non-essential gene scores ~0 because its marginal entropy is ~0. **Balance-biased**
    (peaks at a 50/50 split), like the whole entropy family -- pair with the gate and the
    ``count_ess`` effect-size axis to keep rare subtypes visible. Genes with < 3 finite
    lines score 0.
    """
    h_line = _binary_entropy(post_df)                    # per (line, gene); NaN where P is NaN
    h_within = h_line.mean(axis=0)                       # mean over finite lines (skipna)
    h_total = _binary_entropy(post_df.mean(axis=0))      # entropy of the per-gene mean posterior
    js = (h_total - h_within).clip(lower=0.0)
    n_valid = post_df.notna().sum(axis=0)
    js = js.where(n_valid >= 3, 0.0)
    return js.replace([np.inf, -np.inf], np.nan).fillna(0.0)


def _score_count_min(post_df, gate_df, eps=1e-3):
    """``min(n_ess, n_non)`` -- balance-biased (maximized at a 50/50 split); kept in the
    registry as an honest comparison competitor, not the default."""
    return np.minimum(gate_df["n_ess"], gate_df["n_non"]).astype(float)


def _score_count_product(post_df, gate_df, eps=1e-3):
    """``n_ess * n_non`` -- also balance-biased; comparison competitor."""
    return (gate_df["n_ess"] * gate_df["n_non"]).astype(float)


def _score_count_ess(post_df, gate_df, eps=1e-3):
    """``n_ess`` alone -- the effect-size axis (how many lines confidently essential),
    ranked among gated genes. Interpretable, epsilon-free; not balance-biased."""
    return gate_df["n_ess"].astype(float)


SCORE_METHODS: Dict[str, Callable[..., pd.Series]] = {
    "bimodal": _score_bimodal,          # DEFAULT: posterior bimodality coefficient
    "beta_u": _score_beta_u,            # shape (epsilon-sensitive; flag it)
    "posterior_std": _score_posterior_std,
    "entropy": _score_entropy,          # legacy analog (entropy of the mean)
    "cross_line_entropy": _score_cross_entropy,  # JS divergence / mutual info across lines
    "count_min": _score_count_min,      # balance-biased competitor
    "count_product": _score_count_product,
    "count_ess": _score_count_ess,      # effect-size axis
}


def get_score_method(method: str) -> Callable[..., pd.Series]:
    """Resolve a scorer by name from the registry (mirrors ``get_boundary_method``)."""
    try:
        return SCORE_METHODS[method]
    except KeyError as exc:
        valid = ", ".join(sorted(SCORE_METHODS))
        raise ValueError(f"Unknown score method '{method}'. Choose from: {valid}.") from exc


# ---------------------------------------------------------------------------
# 3. Top-level entry point
# ---------------------------------------------------------------------------
def compute_posterior_variability(
    posterior_matrix: pd.DataFrame,
    method: str = DEFAULT_METHOD,
    k: int = 3,
    tail: float = DEFAULT_TAIL,
    eps: float = 1e-3,
    gate: bool = True,
    gate_df: pd.DataFrame = None,
) -> pd.Series:
    """Score every gene in ``posterior_matrix`` for variable essentiality.

    Forms the gate counts on the posterior scale (fixed margin ``tail`` around
    ``b0 = 0.5``), applies the named ``method`` scorer, and (when ``gate=True``) zeroes
    genes that fail the two-sided gate ``n_ess >= k AND n_non >= k``. Returns a per-gene
    ``pd.Series`` (index = ``posterior_matrix.columns``) named ``"Posterior_<method>"``;
    higher = more variably essential.

    Precompute ``gate_df`` once with :func:`gate_counts` and pass it in when sweeping
    many ``method`` variants over the same posterior (the scripts do this).
    """
    post_df = posterior_matrix
    if gate_df is None:
        gate_df = gate_counts(post_df, tail=tail)

    scorer = get_score_method(method)
    scores = scorer(post_df, gate_df, eps=eps).astype(float)
    scores = scores.reindex(post_df.columns).fillna(0.0)

    if gate:
        scores = scores.where(gate_mask(gate_df, k=k).reindex(post_df.columns).fillna(False), 0.0)

    return scores.rename(f"Posterior_{method}")


# ---------------------------------------------------------------------------
# 4. Significance / quality-flag helpers  (separate from the score, by design)
# ---------------------------------------------------------------------------
def _gaussian_loglik(x: np.ndarray) -> float:
    """Max Gaussian log-likelihood of a 1-D sample (MLE mean/std)."""
    n = len(x)
    if n < 2:
        return np.nan
    sd = max(float(np.std(x)), 1e-6)
    mu = float(np.mean(x))
    return float(np.sum(-0.5 * np.log(2 * np.pi * sd ** 2) - (x - mu) ** 2 / (2 * sd ** 2)))


def within_gene_modality(values: np.ndarray, min_lines: int = 6) -> float:
    """Within-gene 1-vs-2-component modality score: ``BIC(1) - BIC(2)`` (higher favors
    two components / bimodal). A fast 1-D two-component fit (best threshold split over
    the sorted values) stands in for a full GMM.

    Pass the gene's per-line **posterior** values (a clean crossing is strongly bimodal
    on the posterior scale: a lobe near ``P ~= 1`` and a lobe near ``P ~= 0``). This is
    the significance/modality lens the C1 adjudication settled on -- a within-gene test
    with no cross-gene matching. It is *underpowered* for a rare minority component at
    small cohort sizes (the boundary-irregularity of the mixture LRT), so treat it as a
    candidate diagnostic to be empirically calibrated on true-negative / synthetic genes,
    not a calibrated p-value. Returns ``nan`` for fewer than ``min_lines`` values.
    """
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    n = len(x)
    if n < min_lines:
        return np.nan
    ll1 = _gaussian_loglik(x)
    xs = np.sort(x)
    best_ll2 = -np.inf
    # candidate thresholds = midpoints between consecutive sorted values
    for j in range(1, n):
        a, b = xs[:j], xs[j:]
        if len(a) < 2 or len(b) < 2:
            continue
        ll = (
            _gaussian_loglik(a)
            + _gaussian_loglik(b)
            + len(a) * np.log(len(a) / n)
            + len(b) * np.log(len(b) / n)
        )
        best_ll2 = max(best_ll2, ll)
    if not np.isfinite(best_ll2):
        return np.nan
    bic1 = -2 * ll1 + 2 * np.log(n)         # 2 params (mu, sigma)
    bic2 = -2 * best_ll2 + 5 * np.log(n)    # 5 params (2 mu, 2 sigma, 1 weight)
    return float(bic1 - bic2)


def leave_lines_out_stability(
    posterior_matrix: pd.DataFrame,
    tail: float = DEFAULT_TAIL,
    genes: list = None,
    k: int = 3,
    drop: int = 3,
    n_iter: int = 200,
    seed: int = 42,
) -> pd.Series:
    """Fragility flag: fraction of leave-``drop``-lines-out resamples in which a gene
    still passes the gate. Low = the crossing rests on a handful of lines.

    This is a *stability* diagnostic, not a significance test (bootstrapping the
    observed data cannot separate real from noise -- the structure survives every
    resample). Preferred over the with-replacement bootstrap at small cohort sizes
    (no duplicate-line distortion of the integer counts). Vectorized over resamples.
    The gate is recomputed on the posterior scale each resample (``P >= 1 - tail``
    essential, ``P <= tail`` non-essential).
    """
    genes = list(genes) if genes is not None else list(posterior_matrix.columns)
    sub = posterior_matrix[genes]
    p_non, p_ess = gate_thresholds(tail)
    P = sub.to_numpy(dtype=float)
    n_lines = P.shape[0]
    if drop >= n_lines:
        drop = max(1, n_lines - 1)
    rng = np.random.default_rng(seed)
    passes = np.zeros(len(genes), dtype=float)
    for _ in range(n_iter):
        keep = rng.choice(n_lines, size=n_lines - drop, replace=False)
        Pk = P[keep]
        valid = np.isfinite(Pk)
        with np.errstate(invalid="ignore"):
            n_ess = ((Pk >= p_ess) & valid).sum(axis=0)
            n_non = ((Pk <= p_non) & valid).sum(axis=0)
        passes += ((n_ess >= k) & (n_non >= k)).astype(float)
    return pd.Series(passes / n_iter, index=genes, name="gate_stability")


def beta_u_epsilon_stability(
    post_df: pd.DataFrame,
    gate_df: pd.DataFrame,
    k: int = 3,
    eps_list: tuple = (0.1, 0.05, 0.01),
    top_n: int = 500,
) -> float:
    """Quality flag for the epsilon-sensitivity of ``beta_u``: the minimum pairwise
    Spearman correlation of the gated Beta-U ranking across the clip values in
    ``eps_list`` (restricted to the top-``top_n`` genes at the middle epsilon).

    Near 1.0 = the ranking is robust to the clip; well below 1.0 = the Beta-U ordering
    is driven by the nuisance clip (the failure mode the review flagged) and Beta-U
    should not be the shipped default. Returns ``nan`` if there is nothing to rank.
    """
    mask = gate_mask(gate_df, k=k).reindex(post_df.columns).fillna(False).to_numpy()
    rankings = {}
    for e in eps_list:
        s = _score_beta_u(post_df, gate_df, eps=e)
        s = s.reindex(post_df.columns).fillna(0.0)
        s = s.where(pd.Series(mask, index=post_df.columns), 0.0)
        rankings[e] = s
    mid = eps_list[len(eps_list) // 2]
    top_genes = rankings[mid].sort_values(ascending=False).head(top_n).index
    if len(top_genes) < 3:
        return float("nan")
    rank_frame = pd.DataFrame({e: rankings[e].loc[top_genes] for e in eps_list})
    corr = rank_frame.corr(method="spearman")
    off_diag = corr.to_numpy()[np.triu_indices(len(eps_list), k=1)]
    return float(np.nanmin(off_diag)) if len(off_diag) else float("nan")
