"""Single-sample GSEA (ssGSEA) engine — Broad ssGSEA2.0, on any dataset.

A dataset-agnostic ssGSEA scorer for the whole project: give it any
**genes × samples** matrix and a gene-set collection and it returns per-sample,
per-gene-set enrichment scores. It reproduces DepMap's
``OmicsExpressionGeneSetEnrichment*`` from ``log2(TPM+1)`` expression, but the
same engine scores a CRISPR **gene-effect** matrix (pathway-level essentiality),
a proteomics matrix, or any other genes × samples signal — so multiple apps
share one implementation.

Public entry point
------------------
``run_ssgsea(matrix, gene_sets, method=...)`` — score a **genes × samples**
:class:`pandas.DataFrame` against a gene-set collection (a
:class:`shared_utils.python.geneset_loader.GeneSetCollection`, a
``{name: [genes]}`` dict, or a ``{name: set}`` mapping) and return a
**gene-sets × samples** :class:`pandas.DataFrame` of enrichment scores.

Two interchangeable backends:

* ``method="numpy"``  – a faithful, fully-vectorized port of ssGSEA2.0's
  non-directional ``gsea.score`` (sample-norm ``rank``, ``weight``,
  ``correl.type``, ``area.under.RES``; ``score_type`` ``"ES"`` or ``"NES"``).
  Deterministic; matches the real Broad R to Pearson 1.0000. The reference.
* ``method="gseapy"`` – :func:`gseapy.ssgsea` configured to the same ssGSEA2.0
  parameters (its *defaults* are traps — ``weight=0.25``, ``max_size=500``, a
  global-range ``NES`` — all overridden here).

Example — pathway-level essentiality from a CRISPR gene-effect matrix::

    from shared_utils.python import ssgsea, geneset_loader
    ge = load_gene_effect()                       # models × "SYMBOL (Entrez)" cols
    ge = ssgsea.parse_expression_symbols(ge)      # -> genes × models, bare symbols
    z  = ssgsea.zscore(ge, axis="gene")           # standardise each gene across lines
    sets = geneset_loader.load_geneset("MITOCARTA_HUMAN_TSV")
    scores = ssgsea.run_ssgsea(z, sets, method="numpy")    # gene-sets × models

Preprocessing helpers (``parse_expression_symbols``, ``zscore``) and gene-set
alignment helpers (``msigdb_legacy_name``, ``map_collection_to_columns``, for
matching recomputed scores to a reference matrix's columns) round out the
module. See ``apps/DepMapOmicsSSGSEA/docs/ssgsea_method.md`` for the exact
ssGSEA2.0 parameters and the ES-vs-NES analysis.

Run from the repo root with ``PYTHONPATH=.``.
"""
from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from typing import Iterable, Mapping, Sequence

import numpy as np
import pandas as pd

logger = logging.getLogger(__name__)

__all__ = [
    "strip_gene_id",
    "parse_expression_symbols",
    "zscore",
    "msigdb_legacy_name",
    "map_collection_to_columns",
    "GeneSetMatch",
    "coerce_gene_sets",
    "ssgsea_numpy",
    "ssgsea_gseapy",
    "run_ssgsea",
]

# ssGSEA2.0 CLI defaults DepMap used (ssgsea-cli.R L20-26; see docs/ssgsea_method.md).
DEFAULT_WEIGHT = 0.75
DEFAULT_CORREL_TYPE = "z.score"
DEFAULT_SAMPLE_NORM = "rank"
DEFAULT_MIN_OVERLAP = 10        # ssGSEA2.0.R L297
DEFAULT_MAX_SIZE = 2000         # Read.GeneSets.db2 thres.max (ssGSEA2.0.R L211)


# --------------------------------------------------------------------------- #
# Preprocessing
# --------------------------------------------------------------------------- #
_ID_SUFFIX = re.compile(r"\s*\([^)]*\)\s*$")


def strip_gene_id(name: str) -> str:
    """Strip a trailing ``(id)`` from a DepMap-style gene column label.

    Handles both the all-genes expression form ``"TSPAN6 (ENSG00000000003)"`` and
    the CRISPR gene-effect form ``"A1BG (1)"`` (Entrez) — any parenthetical
    suffix — returning the bare HGNC symbol (``"TSPAN6"`` / ``"A1BG"``).
    """
    return _ID_SUFFIX.sub("", str(name)).strip()


def parse_expression_symbols(
    df: pd.DataFrame,
    *,
    orient: str = "samples_by_genes",
    collapse: str = "mean",
) -> pd.DataFrame:
    """Return a **genes × samples** frame keyed by bare HGNC symbol.

    DepMap matrices label genes ``"SYMBOL (id)"`` — ``(ENSG…)`` for the all-genes
    expression file, ``(Entrez)`` for CRISPR gene-effect. This strips that suffix
    (:func:`strip_gene_id`), transposes to genes × samples, and collapses any
    duplicate symbols by ``collapse`` (``"mean"``, ``"max"``, or ``"sum"``) so the
    gene index is unique.

    ``orient`` describes the input: ``"samples_by_genes"`` (the DepMap layout —
    models/profiles as rows, genes as columns — the default) or
    ``"genes_by_samples"`` (already transposed).
    """
    if orient == "samples_by_genes":
        expr = df.T
    elif orient == "genes_by_samples":
        expr = df.copy()
    else:
        raise ValueError("orient must be 'samples_by_genes' or 'genes_by_samples'")

    expr.index = [strip_gene_id(g) for g in expr.index]
    expr.index.name = "gene"

    if expr.index.has_duplicates:
        n_dup = int(expr.index.duplicated().sum())
        logger.info("Collapsing %d duplicate gene symbols by %s", n_dup, collapse)
        grouped = expr.groupby(level=0, sort=False)
        expr = getattr(grouped, collapse)()
    return expr


def zscore(
    expr: pd.DataFrame,
    *,
    axis: str = "gene",
    ddof: int = 1,
    drop_zero_var: bool = True,
) -> pd.DataFrame:
    """Z-score a **genes × samples** frame.

    ``axis="gene"`` (DepMap's "z-scores of log2(TPM+1)") standardises **each gene
    across samples**; ``axis="sample"`` standardises each sample across genes.
    Genes with zero variance yield NaN and are dropped when ``drop_zero_var``.
    """
    if axis == "gene":
        mu = expr.mean(axis=1)
        sd = expr.std(axis=1, ddof=ddof)
        z = expr.sub(mu, axis=0).div(sd.replace(0.0, np.nan), axis=0)
    elif axis == "sample":
        mu = expr.mean(axis=0)
        sd = expr.std(axis=0, ddof=ddof)
        z = expr.sub(mu, axis=1).div(sd.replace(0.0, np.nan), axis=1)
    else:
        raise ValueError("axis must be 'gene' or 'sample'")

    if drop_zero_var:
        bad = z.isna().any(axis=1)
        if bool(bad.any()):
            logger.info("Dropping %d zero-variance/NaN genes after z-score", int(bad.sum()))
            z = z.loc[~bad]
    return z


# --------------------------------------------------------------------------- #
# Gene-set name matching (GO Description -> MSigDB legacy column name)
# --------------------------------------------------------------------------- #
def msigdb_legacy_name(name: str, *, prefix: str = "") -> str:
    """Normalise a term name to the MSigDB **legacy** style (``GO_..._UPPER``).

    Uppercases, maps every run of non-alphanumeric characters to a single ``_``,
    and strips leading/trailing ``_``. With ``prefix="GO_"`` this turns the GO
    term description ``"mitochondrial genome maintenance"`` into
    ``"GO_MITOCHONDRIAL_GENOME_MAINTENANCE"`` — the DepMap column name.
    """
    s = re.sub(r"[^A-Z0-9]+", "_", str(name).strip().upper()).strip("_")
    return f"{prefix}{s}" if prefix else s


@dataclass
class GeneSetMatch:
    """Result of matching a gene-set collection to a set of target column names.

    ``gene_sets`` maps each matched **target column name** to its member gene
    list (ready for ssGSEA). ``audit`` is a tidy per-term frame; ``unmatched_targets``
    lists target columns with no local term.
    """

    gene_sets: dict[str, list[str]]
    audit: pd.DataFrame
    unmatched_targets: list[str]

    @property
    def n_matched(self) -> int:
        return len(self.gene_sets)


def map_collection_to_columns(
    collection,
    target_columns: Iterable[str],
    *,
    prefix: str = "GO_",
    use: str = "name",
    on_collision: str = "union",
) -> GeneSetMatch:
    """Match a :class:`GeneSetCollection` (or ``{name: genes}``) to ``target_columns``.

    Each set's ``name`` (``use="name"``, the GO Description via the loader) is
    normalised with :func:`msigdb_legacy_name` and matched to the target column
    of the same normalised value. ``on_collision`` resolves several local terms
    hitting one target: ``"union"`` (union their genes), ``"first"`` (keep the
    first), or ``"drop"`` (drop the ambiguous target).

    Returns a :class:`GeneSetMatch` whose ``gene_sets`` is keyed by the **target
    column name** (so scores align 1:1 with the ground-truth matrix), plus a full
    per-term audit table.
    """
    targets = list(dict.fromkeys(str(c) for c in target_columns))
    target_set = set(targets)

    # Normalise each collection member to a candidate target name.
    records = []
    hits: dict[str, list[tuple[str, frozenset]]] = {}
    for name, genes, native in _iter_named_sets(collection, use=use):
        norm = msigdb_legacy_name(name, prefix=prefix)
        matched = norm in target_set
        records.append(
            dict(term=name, native_id=native, normalized=norm, matched=matched,
                 n_genes=len(genes))
        )
        if matched:
            hits.setdefault(norm, []).append((native or name, frozenset(genes)))

    gene_sets: dict[str, list[str]] = {}
    n_collisions = 0
    for norm, members in hits.items():
        if len(members) > 1:
            n_collisions += 1
            if on_collision == "first":
                genes = members[0][1]
            elif on_collision == "drop":
                continue
            else:  # union
                genes = frozenset().union(*(g for _, g in members))
        else:
            genes = members[0][1]
        gene_sets[norm] = sorted(genes)

    if n_collisions:
        logger.info("Resolved %d normalized-name collisions via on_collision=%r",
                    n_collisions, on_collision)

    audit = pd.DataFrame.from_records(
        records, columns=["term", "native_id", "normalized", "matched", "n_genes"]
    )
    unmatched_targets = sorted(target_set - set(gene_sets))
    logger.info("Matched %d/%d target columns from %d collection terms",
                len(gene_sets), len(targets), len(records))
    return GeneSetMatch(gene_sets=gene_sets, audit=audit,
                        unmatched_targets=unmatched_targets)


def _iter_named_sets(collection, *, use: str = "name"):
    """Yield ``(name, genes, native_id)`` from a GeneSetCollection or a dict."""
    if isinstance(collection, Mapping):
        for k, v in collection.items():
            yield str(k), list(v), ""
        return
    for gs in collection:  # GeneSetCollection of GeneSet
        name = getattr(gs, use, None) or getattr(gs, "name", None) or getattr(gs, "id")
        yield str(name), list(gs.genes), getattr(gs, "native_id", "") or getattr(gs, "id", "")


def coerce_gene_sets(gene_sets) -> dict[str, list[str]]:
    """Normalise any accepted gene-set container to ``{name: [genes]}``.

    Accepts a :class:`GeneSetCollection` (uses its ``to_dict``), a ``Mapping`` of
    ``name -> iterable[genes]``, or an iterable of :class:`GeneSet`.
    """
    if hasattr(gene_sets, "to_dict") and not isinstance(gene_sets, Mapping):
        return {k: list(v) for k, v in gene_sets.to_dict(key="name").items()}
    if isinstance(gene_sets, Mapping):
        return {str(k): list(v) for k, v in gene_sets.items()}
    return {name: list(genes) for name, genes, _ in _iter_named_sets(gene_sets)}


# --------------------------------------------------------------------------- #
# Shared gene-set preparation for scoring
# --------------------------------------------------------------------------- #
def _prepare_sets(
    gene_sets: Mapping[str, Iterable[str]],
    gene_index: pd.Index,
    *,
    min_overlap: int,
    max_size: int | None,
):
    """Intersect sets with the expression gene index; filter by size.

    Returns ``(names, flat_pos, offsets, sizes)`` where ``flat_pos`` concatenates
    the integer row positions of each kept set's members (grouped by set),
    ``offsets`` are the per-set start indices into ``flat_pos``, and ``sizes`` the
    member counts. Mirrors ssGSEA2.0: raw set size capped at ``max_size`` (DB
    read) and overlap size floored at ``min_overlap`` (L297).
    """
    pos_of = {g: i for i, g in enumerate(gene_index)}
    names: list[str] = []
    chunks: list[np.ndarray] = []
    sizes: list[int] = []
    for name, genes in gene_sets.items():
        genes = set(genes)
        if max_size is not None and len(genes) > max_size:
            continue
        member_pos = np.fromiter((pos_of[g] for g in genes if g in pos_of),
                                 dtype=np.int64)
        if member_pos.size < min_overlap:
            continue
        member_pos.sort()
        names.append(name)
        chunks.append(member_pos)
        sizes.append(member_pos.size)

    if not names:
        raise ValueError(
            f"No gene set meets min_overlap={min_overlap} against the "
            f"{len(gene_index)} expression genes.")
    flat_pos = np.concatenate(chunks)
    sizes_arr = np.asarray(sizes, dtype=np.int64)
    offsets = np.empty(len(sizes_arr), dtype=np.int64)
    offsets[0] = 0
    np.cumsum(sizes_arr[:-1], out=offsets[1:])
    return names, flat_pos, offsets, sizes_arr


# --------------------------------------------------------------------------- #
# Backend 1 — faithful vectorized ssGSEA2.0 port
# --------------------------------------------------------------------------- #
def _rank_normalize(col: np.ndarray, sample_norm: str) -> np.ndarray:
    """Apply ssGSEA2.0 ``sample.norm.type`` to one sample column (ssGSEA2.0.R L237)."""
    if sample_norm == "none":
        return col.astype(np.float64, copy=True)
    # average ranks over finite entries, then 10000*rank/Ng  (Ng = n genes)
    from scipy.stats import rankdata
    ranks = rankdata(col, method="average")
    v = 10000.0 * ranks / col.size
    if sample_norm == "rank":
        return v
    if sample_norm == "log.rank":
        return np.log(v + np.e)
    if sample_norm == "log":
        c = np.where(col < 1, 1.0, col)
        return np.log(c + np.e)
    raise ValueError(f"unknown sample_norm {sample_norm!r}")


def _correl_vector(v: np.ndarray, correl_type: str) -> np.ndarray:
    """ssGSEA2.0 ``correl.type`` transform of the (rank-normalized) column (L404-419)."""
    if correl_type == "rank":
        return v
    if correl_type == "z.score":
        sd = v.std(ddof=1)
        return (v - v.mean()) / sd if sd > 0 else np.zeros_like(v)
    if correl_type == "symm.rank":
        mid = v[int(np.ceil(v.size / 2)) - 1]
        return np.where(v > mid, v, 2.0 * v - mid)
    raise ValueError(f"unknown correl_type {correl_type!r}")


def _area_under_res_all_sets(
    weights: np.ndarray,        # |correl|^weight per gene, gene order
    pos: np.ndarray,            # 1-based rank position (descending) per gene
    flat_pos: np.ndarray,       # member gene row-indices, grouped by set
    offsets: np.ndarray,
    sizes: np.ndarray,
    n_genes: int,
) -> np.ndarray:
    """Vectorized ``area.under.RES`` ES for every gene set of one sample.

    Implements the closed form (algebraically equal to ssGSEA2.0.R L385-387):
    ``ES = 0.5 * Σ_k (gaps_k+1) * (vext_k + RESprev_k)``, evaluated across all
    sets at once with segment cumsums. See ``_ssgsea2_es_reference`` for the
    line-by-line R mirror the tests check this against.
    """
    m = flat_pos.size
    set_of = np.repeat(np.arange(sizes.size), sizes)

    mpos = pos[flat_pos].astype(np.float64)     # member positions (1-based)
    mw = weights[flat_pos]                       # member weights |correl|^weight

    # sort members by position *within* each set (sets already grouped/contiguous)
    key = set_of.astype(np.int64) * (n_genes + 1) + mpos.astype(np.int64)
    order = np.argsort(key, kind="stable")
    mpos = mpos[order]
    mw = mw[order]

    # up_i = w_i / Σ_set w   (peak increments)
    sum_w = np.add.reduceat(mw, offsets)
    up = mw / np.repeat(sum_w, sizes)

    # within-set cumulative up (each set's up sums to 1, so subtract completed-set count)
    csum = np.cumsum(up)
    base = np.concatenate(([0.0], csum[offsets[1:] - 1]))
    U = csum - np.repeat(base, sizes)            # cumulative up through member j
    U_prev = U - up                              # cumulative up excluding member j

    local = np.arange(m) - np.repeat(offsets, sizes)   # 0-based ordinal within set
    r = local + 1.0                                     # 1-based ordinal
    is_first = local == 0

    p_prev = np.empty(m)
    p_prev[1:] = mpos[:-1]
    p_prev[0] = 0.0
    p_prev[offsets] = 0.0                        # reset at each set start

    Nm = np.repeat((n_genes - sizes).astype(np.float64), sizes)

    # valleys_j (= vext for k<=Nh) and RESprev_j
    vext = U_prev - (mpos - r) / Nm
    resprev = np.where(is_first, 0.0, U_prev - (p_prev - (r - 1.0)) / Nm)
    term = (mpos - p_prev) * (vext + resprev)
    body = np.add.reduceat(term, offsets)

    # tail segment (k = Nh+1): vext=0, RESprev = 1 - (p_last - Nh)/Nm
    last_idx = offsets + sizes - 1
    p_last = mpos[last_idx]
    Nm_s = (n_genes - sizes).astype(np.float64)
    tail = (n_genes - p_last + 1.0) * (1.0 - (p_last - sizes) / Nm_s)

    return 0.5 * (body + tail)


def _ssgsea2_es_reference(
    v: np.ndarray, correl: np.ndarray, member_pos: np.ndarray, weight: float
) -> float:
    """Slow, line-by-line mirror of ssGSEA2.0 non-directional ``gsea.score`` (L550-589).

    Used only by the tests to validate :func:`_area_under_res_all_sets`.
    """
    n = v.size
    order = np.argsort(-v, kind="stable")            # order(decreasing=T)
    inset = np.zeros(n, dtype=bool)
    inset[member_pos] = True
    ordered_inset = inset[order]
    ind = np.nonzero(ordered_inset)[0] + 1           # 1-based positions
    nh = ind.size
    nm = n - nh
    cv = np.abs(correl[order][ind - 1]) ** weight
    up = cv / cv.sum()
    gaps = np.concatenate([ind - 1, [n]]) - np.concatenate([[0], ind])
    down = gaps / nm
    res_full = np.cumsum(np.concatenate([up, [up[-1]]]) - down)
    res = res_full[:nh]
    valleys = res - up
    gaps1 = gaps + 1
    vext = np.concatenate([valleys, [0.0]])
    res_prev = np.concatenate([[0.0], res])
    area = vext * gaps1 + 0.5 * (res_prev - vext) * gaps1
    return float(area.sum())


def _fill_nan(a: np.ndarray) -> np.ndarray:
    """Linearly fill NaNs in a 1-D array (nearest-neighbour at the ends)."""
    a = np.asarray(a, dtype=np.float64).copy()
    good = np.isfinite(a)
    if good.all() or not good.any():
        return a
    idx = np.arange(a.size)
    a[~good] = np.interp(idx[~good], idx[good], a[good])
    return a


def _build_null_subsets(sizes: np.ndarray, n_genes: int, nperm: int, n_grid: int, rng):
    """Random gene-index subsets on a log-spaced size grid, for the NES null.

    ssGSEA2.0's NES divides ``ES`` by the mean of a permutation null built by
    shuffling gene labels — a null that depends **only on the set size**. So we
    build the null once on a log-spaced grid of sizes (``nperm`` random subsets
    each) and reuse it across samples (common random numbers), instead of the
    per-set permutation the R does. Returns ``(grid, flat, offsets, sizes)``.
    """
    lo, hi = int(sizes.min()), int(sizes.max())
    grid = np.unique(np.clip(np.round(np.geomspace(lo, hi, n_grid)).astype(int), lo, hi))
    chunks, szs = [], []
    for gs in grid:
        for _ in range(nperm):
            chunks.append(rng.choice(n_genes, size=int(gs), replace=False))
            szs.append(int(gs))
    flat = np.concatenate(chunks)
    szs = np.asarray(szs, dtype=np.int64)
    offs = np.empty(szs.size, dtype=np.int64)
    offs[0] = 0
    np.cumsum(szs[:-1], out=offs[1:])
    return grid.astype(np.float64), flat, offs, szs


def _nes_scale(es: np.ndarray, sizes: np.ndarray, null_es: np.ndarray,
               grid: np.ndarray, nperm: int) -> np.ndarray:
    """ssGSEA2.0 NES: divide ES by the sign-matched permutation-null mean (L746-761).

    ``null_es`` are the ES of the grid×nperm random subsets for one sample; the
    per-size sign-matched means are interpolated onto each real set's size.
    """
    ne = null_es.reshape(grid.size, nperm)
    pos_mean = _fill_nan(np.array([row[row >= 0].mean() if np.any(row >= 0) else np.nan
                                   for row in ne]))
    neg_mean = _fill_nan(np.array([row[row < 0].mean() if np.any(row < 0) else np.nan
                                   for row in ne]))
    pm = np.interp(sizes, grid, pos_mean)
    nm = np.interp(sizes, grid, neg_mean)
    eps = np.finfo(np.float64).eps
    pm = np.where(pm > 0, pm, eps)
    nm = np.where(nm < 0, nm, -eps)
    return np.where(es >= 0, es / pm, es / np.abs(nm))


def ssgsea_numpy(
    expr: pd.DataFrame,
    gene_sets,
    *,
    weight: float = DEFAULT_WEIGHT,
    correl_type: str = DEFAULT_CORREL_TYPE,
    sample_norm: str = DEFAULT_SAMPLE_NORM,
    min_overlap: int = DEFAULT_MIN_OVERLAP,
    max_size: int | None = DEFAULT_MAX_SIZE,
    score_type: str = "ES",
    nperm: int = 200,
    n_grid: int = 48,
    seed: int = 42,
    progress_every: int = 200,
) -> pd.DataFrame:
    """Faithful, vectorized Broad ssGSEA2.0 scoring.

    ``expr`` is **genes × samples** (already z-scored if reproducing DepMap).
    ``gene_sets`` is any container accepted by :func:`coerce_gene_sets`. Returns a
    **gene-sets × samples** :class:`pandas.DataFrame`.

    ``score_type="ES"`` (default) returns the deterministic raw enrichment score.
    ``score_type="NES"`` additionally divides each ES by ssGSEA2.0's sign-matched
    permutation-null mean — but exploits the fact that the null depends only on
    set size, so the null is built once on a log-spaced size grid (``n_grid``
    sizes × ``nperm`` random subsets, ``seed``) and interpolated per set. This is
    a fast, near-exact stand-in for the R ``nperm=1000`` NES (which is infeasible
    at 6.5k sets × 1.7k samples); it stays deterministic for a fixed ``seed``.
    """
    do_nes = score_type.upper() == "NES"
    sets = coerce_gene_sets(gene_sets)
    gene_index = expr.index
    names, flat_pos, offsets, sizes = _prepare_sets(
        sets, gene_index, min_overlap=min_overlap, max_size=max_size)

    X = np.ascontiguousarray(expr.to_numpy(dtype=np.float64))  # genes x samples
    n_genes, n_samples = X.shape
    out = np.empty((len(names), n_samples), dtype=np.float64)
    sizes_f = sizes.astype(np.float64)

    if do_nes:
        rng = np.random.default_rng(seed)
        grid, null_flat, null_offs, null_szs = _build_null_subsets(
            sizes, n_genes, nperm, n_grid, rng)

    logger.info("ssgsea_numpy: %d sets x %d samples x %d genes (weight=%s, correl=%s, "
                "score=%s)", len(names), n_samples, n_genes, weight, correl_type, score_type)
    for j in range(n_samples):
        v = _rank_normalize(X[:, j], sample_norm)
        correl = _correl_vector(v, correl_type)
        w = np.abs(correl) ** weight
        # 1-based descending rank position per gene
        order = np.argsort(-v, kind="stable")
        pos = np.empty(n_genes, dtype=np.float64)
        pos[order] = np.arange(1, n_genes + 1)
        es = _area_under_res_all_sets(w, pos, flat_pos, offsets, sizes, n_genes)
        if do_nes:
            null_es = _area_under_res_all_sets(w, pos, null_flat, null_offs, null_szs, n_genes)
            out[:, j] = _nes_scale(es, sizes_f, null_es, grid, nperm)
        else:
            out[:, j] = es
        if progress_every and (j + 1) % progress_every == 0:
            logger.info("  ...scored %d/%d samples", j + 1, n_samples)

    return pd.DataFrame(out, index=pd.Index(names, name="gene_set"),
                        columns=expr.columns)


# --------------------------------------------------------------------------- #
# Backend 2 — gseapy.ssgsea configured to ssGSEA2.0 parameters
# --------------------------------------------------------------------------- #
def ssgsea_gseapy(
    expr: pd.DataFrame,
    gene_sets,
    *,
    weight: float = DEFAULT_WEIGHT,
    correl_norm_type: str = "zscore",
    sample_norm_method: str = DEFAULT_SAMPLE_NORM,
    min_overlap: int = DEFAULT_MIN_OVERLAP,
    max_size: int | None = DEFAULT_MAX_SIZE,
    value: str = "ES",
    threads: int = 4,
    seed: int = 42,
) -> pd.DataFrame:
    """Score with :func:`gseapy.ssgsea`, configured to ssGSEA2.0 parameters.

    Returns a **gene-sets × samples** frame of the requested ``value`` column
    (``"ES"`` — the raw area statistic — by default; gseapy's ``"NES"`` is a
    whole-matrix range rescale that we deliberately avoid). ``expr`` is
    genes × samples (z-scored if reproducing DepMap).
    """
    import gseapy as gp

    sets = coerce_gene_sets(gene_sets)
    # gseapy filters set size *after* intersecting with the data; pass min/max as-is.
    ss = gp.ssgsea(
        data=expr,
        gene_sets=sets,
        sample_norm_method=sample_norm_method,
        correl_norm_type=correl_norm_type,
        weight=weight,
        min_size=min_overlap,
        max_size=max_size if max_size is not None else 100000,
        permutation_num=0,
        no_plot=True,
        threads=threads,
        seed=seed,
        outdir=None,
        verbose=False,
    )
    res = ss.res2d
    if value not in res.columns:
        raise KeyError(f"gseapy result has no {value!r} column; got {list(res.columns)}")
    wide = res.pivot(index="Term", columns="Name", values=value).astype(np.float64)
    wide = wide.reindex(columns=expr.columns)          # keep sample order
    wide.index.name = "gene_set"
    return wide


# --------------------------------------------------------------------------- #
# Unified entry point
# --------------------------------------------------------------------------- #
def run_ssgsea(expr: pd.DataFrame, gene_sets, *, method: str = "numpy", **kwargs) -> pd.DataFrame:
    """Score ``expr`` (genes × samples) against ``gene_sets`` with the chosen backend.

    ``method`` is ``"numpy"`` (faithful ssGSEA2.0 port, default) or ``"gseapy"``.
    Extra keyword arguments are forwarded to the backend.
    """
    if method == "numpy":
        return ssgsea_numpy(expr, gene_sets, **kwargs)
    if method == "gseapy":
        return ssgsea_gseapy(expr, gene_sets, **kwargs)
    raise ValueError(f"method must be 'numpy' or 'gseapy'; got {method!r}")
