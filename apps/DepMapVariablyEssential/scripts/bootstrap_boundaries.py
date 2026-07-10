"""Resampling analysis of the decision boundaries (``b0`` / ``b1`` / ``b2``).

Four resampling schemes are run, all scoring boundaries with the
``Posterior (mixture, KDE)`` setting (``method="posterior"``,
``posterior_prior="mixture"``, ``posterior_model="kde"``). The ``"mixture"``
prior needs a ``population`` array to estimate ``pi_E``; it is passed explicitly
here (via ``calculate_boundaries(..., population=...)``) — without it the prior
silently degrades to the equal prior.

Schemes
-------
Gene axis (boundaries pooled over *all* cell lines):

- ``run_gene_subsampling``  -> ``boundary_gene_subsampling.tsv``
  The legacy scheme: draw 2000 genes at random (no replacement) from the whole
  matrix, split into two arbitrary 1000-gene halves, and label the
  more-negative-median half "essential". NB: the two halves are draws from the
  same genome-wide distribution, so this is a *degenerate null* — the crossover
  collapses near 0 and the band blows out. Kept for reference/contrast only.

- ``run_gene_bootstrap``    -> ``boundary_gene_bootstrap.tsv``
  A proper nonparametric bootstrap over the *control gene sets*: resample the
  curated essential / non-essential control genes WITH replacement (each at its
  original size), so the spread reflects the sampling variability of the
  boundary due to the choice of control genes.

Cell-line axis (boundaries from the fixed gold-standard control genes):

- ``run_cell_line_subsampling`` -> ``boundary_cell_line_subsampling.tsv``
  Draw 40 cell lines without replacement (m-of-n subsampling; 40 ~ the Myeloid
  cohort size). Measures boundary variability at a small cohort size.

- ``run_cell_line_bootstrap``   -> ``boundary_cell_line_bootstrap.tsv``
  A proper nonparametric bootstrap over cell lines: resample the full cohort
  WITH replacement at its original size, so the spread is the sampling variance
  of the all-cell-lines boundary the pipeline actually uses.

Per-cell-line axis (one boundary triple per line, no resampling):

- ``run_per_cell_line``         -> ``boundary_per_cell_line.tsv``
  Compute ``b0`` / ``b1`` / ``b2`` **independently for each cell line** from that
  line's own control gene-effect scores and its own gene-effect population (same
  ``Posterior (mixture, KDE)`` setting). This is *not* a resampling estimate of one
  pooled boundary: the spread across rows is genuine cell-line-to-cell-line
  **biological heterogeneity** of the boundary, which the notebook contrasts with
  the bootstrap/subsampling *sampling* spread. Run it in isolation with
  ``--per-cell-line-only`` (it does not touch the four resampling TSVs, which are
  expensive to regenerate).

Each output row also records, per iteration:

- ``b0_method`` — how ``b0`` was found (empirical KDE crossing / analytic
  Gaussian fallback / interval midpoint), parsed from the module's own stdout.
- ``gaussian_fallback`` / ``band_fallback`` — booleans flagging that ``b0`` fell
  back to the analytic Gaussian crossing, or the band fell back to the midpoint.
- ``boundary_log`` — the full captured diagnostic text for that iteration.
- the resampled units (``essential_genes`` / ``non_essential_genes`` or
  ``cell_lines``) so an interesting result can be traced back to its sample.

All randomness is seeded per iteration (reproducible run-to-run regardless of
worker scheduling), per the repo's determinism contract.

Run from the repo root with ``PYTHONPATH=.``:
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/bootstrap_boundaries.py
"""

import argparse
import contextlib
import io
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

# Handle paths robustly from script location
root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, require_release_data
from apps.DepMapVariablyEssential.modules.decision_boundaries import (
    calculate_boundaries,
    resolve_control_symbols,
)

try:
    from joblib import Parallel, delayed
except ImportError:
    print("joblib not found. Please install it (e.g. pip install joblib) for parallel processing.")
    sys.exit(1)


# --- Resampling parameters ---------------------------------------------------
GENE_SUBSAMPLE_SIZE = 2000       # genes drawn (no replacement) for the legacy gene subsampling
CL_SUBSAMPLE_SIZE = 40           # cell lines drawn (no replacement) for cell-line subsampling
POP_CAP = 100_000                # mixture-prior population size (matches the module's _subsample cap)
POP_OVERSAMPLE = 2 * POP_CAP     # draw extra cells so enough survive the NaN drop

# Distinct base seeds keep the four schemes' random streams independent while
# staying fully reproducible (each iteration i seeds default_rng([BASE, i])).
SEED_GENE_SUB = 101
SEED_GENE_BOOT = 202
SEED_CL_SUB = 303
SEED_CL_BOOT = 404
SEED_GENE_POP = 909

OUT_SUBDIR = "outputs/tables/DepMapVariablyEssential"


# --- Boundary scoring + diagnostic capture -----------------------------------
def _parse_b0_method(log: str) -> str:
    """Which strategy produced ``b0``, read from the module's stdout."""
    if "empirical KDE" in log:
        return "empirical_kde"
    if "analytic Gaussian" in log:
        return "analytic_gaussian"
    if "interval midpoint" in log:
        return "interval_midpoint"
    return "unknown"


def _clean_log(log: str) -> str:
    """Flatten captured stdout to a single TSV-safe cell."""
    return log.strip().replace("\t", " ").replace("\n", " | ")


def score_boundaries(df_noness, df_ess, population):
    """Run the ``Posterior (mixture, KDE)`` boundaries and capture diagnostics.

    Returns ``(b0, b1, b2, b0_method, gaussian_fallback, band_fallback, log)``.
    The module's own print statements (which report the b0 strategy and any
    midpoint/Gaussian fallback) are captured per call instead of flooding the
    console, so each iteration keeps a record without modifying the module.
    """
    buf = io.StringIO()
    try:
        with contextlib.redirect_stdout(buf):
            b0, b1, b2 = calculate_boundaries(
                df_noness,
                df_ess,
                method="posterior",
                posterior_prior="mixture",
                posterior_model="kde",
                population=population,
            )
    except Exception as exc:  # a single bad draw must not abort the whole run
        log = buf.getvalue() + f"\nERROR: {exc}"
        return np.nan, np.nan, np.nan, "error", "analytic Gaussian" in log, "Returning midpoint" in log, _clean_log(log)

    log = buf.getvalue()
    return (
        float(b0),
        float(b1),
        float(b2),
        _parse_b0_method(log),
        "analytic Gaussian" in log,
        "Returning midpoint boundaries" in log,
        _clean_log(log),
    )


def _sample_population(effect_vals, row_idx, rng):
    """Draw ~POP_CAP finite gene-effect values from the given rows.

    Samples individual (row, col) cells rather than materializing the whole
    (rows x genes) block, so it stays cheap even when ``row_idx`` is the full
    resampled cohort. Deterministic given ``rng``.
    """
    n_rows = len(row_idx)
    n_cols = effect_vals.shape[1]
    rr = rng.integers(0, n_rows, size=POP_OVERSAMPLE)
    cc = rng.integers(0, n_cols, size=POP_OVERSAMPLE)
    pop = effect_vals[row_idx[rr], cc]
    pop = pop[np.isfinite(pop)]
    return pop[:POP_CAP]


def _write(df, filename):
    out_dir = root_dir / OUT_SUBDIR
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / filename
    df.to_csv(path, sep="\t", index=False)
    print(f"  saved {len(df)} rows -> {path}")
    return path


# --- Gene axis ---------------------------------------------------------------
def run_gene_subsampling(effect_vals, genes, gene_pop, n_iterations, n_jobs):
    """Legacy degenerate scheme: random 2-way split of subsampled genes."""
    print(f"Gene SUBSAMPLING (legacy, degenerate null) — {n_iterations} iterations...")
    n_genes = len(genes)
    n_draw = min(GENE_SUBSAMPLE_SIZE, n_genes)
    half = n_draw // 2

    def iteration(i):
        rng = np.random.default_rng([SEED_GENE_SUB, i])
        idx = rng.choice(n_genes, size=n_draw, replace=False)
        set1, set2 = idx[:half], idx[half:]

        vals1 = effect_vals[:, set1].flatten()
        vals1 = vals1[~np.isnan(vals1)]
        vals2 = effect_vals[:, set2].flatten()
        vals2 = vals2[~np.isnan(vals2)]

        # Label the more-negative-median half "essential" (as in the legacy code).
        if np.median(vals1) > np.median(vals2):
            pseudo_noness, pseudo_ess = vals1, vals2
            noness_idx, ess_idx = set1, set2
        else:
            pseudo_noness, pseudo_ess = vals2, vals1
            noness_idx, ess_idx = set2, set1

        b0, b1, b2, method, gfb, bfb, log = score_boundaries(pseudo_noness, pseudo_ess, gene_pop)
        return {
            "iteration": i, "b0": b0, "b1": b1, "b2": b2,
            "b0_method": method, "gaussian_fallback": gfb, "band_fallback": bfb,
            "boundary_log": log,
            "essential_genes": ",".join(genes[j] for j in ess_idx),
            "non_essential_genes": ",".join(genes[j] for j in noness_idx),
        }

    rows = Parallel(n_jobs=n_jobs)(delayed(iteration)(i) for i in range(n_iterations))
    return _write(pd.DataFrame(rows), "boundary_gene_subsampling.tsv")


def run_gene_bootstrap(effect_vals, ess_col_idx, noness_col_idx, ess_symbols, noness_symbols,
                       gene_pop, n_iterations, n_jobs):
    """Proper bootstrap: resample the control gene sets WITH replacement."""
    print(f"Gene BOOTSTRAP (resample control sets with replacement) — {n_iterations} iterations...")
    n_ess, n_noness = len(ess_col_idx), len(noness_col_idx)

    def iteration(i):
        rng = np.random.default_rng([SEED_GENE_BOOT, i])
        be = rng.choice(n_ess, size=n_ess, replace=True)
        bn = rng.choice(n_noness, size=n_noness, replace=True)
        ess_cols = ess_col_idx[be]
        noness_cols = noness_col_idx[bn]

        df_ess = effect_vals[:, ess_cols].flatten()
        df_ess = df_ess[~np.isnan(df_ess)]
        df_noness = effect_vals[:, noness_cols].flatten()
        df_noness = df_noness[~np.isnan(df_noness)]

        b0, b1, b2, method, gfb, bfb, log = score_boundaries(df_noness, df_ess, gene_pop)
        return {
            "iteration": i, "b0": b0, "b1": b1, "b2": b2,
            "b0_method": method, "gaussian_fallback": gfb, "band_fallback": bfb,
            "boundary_log": log,
            "essential_genes": ",".join(ess_symbols[k] for k in be),
            "non_essential_genes": ",".join(noness_symbols[k] for k in bn),
        }

    rows = Parallel(n_jobs=n_jobs)(delayed(iteration)(i) for i in range(n_iterations))
    return _write(pd.DataFrame(rows), "boundary_gene_bootstrap.tsv")


# --- Cell-line axis ----------------------------------------------------------
def run_cell_line_subsampling(effect_vals, cell_lines, ess_col_idx, noness_col_idx,
                              n_iterations, n_jobs):
    """m-of-n subsampling: draw a small cohort of cell lines WITHOUT replacement."""
    n_rows = len(cell_lines)
    n_sub = min(CL_SUBSAMPLE_SIZE, n_rows)
    if n_sub < CL_SUBSAMPLE_SIZE:
        print(f"  note: only {n_rows} cell lines available; subsampling {n_sub} instead of {CL_SUBSAMPLE_SIZE}.")
    print(f"Cell-line SUBSAMPLING ({n_sub} of {n_rows}, no replacement) — {n_iterations} iterations...")

    def iteration(i):
        rng = np.random.default_rng([SEED_CL_SUB, i])
        rows_idx = rng.choice(n_rows, size=n_sub, replace=False)

        df_ess = effect_vals[np.ix_(rows_idx, ess_col_idx)].flatten()
        df_ess = df_ess[~np.isnan(df_ess)]
        df_noness = effect_vals[np.ix_(rows_idx, noness_col_idx)].flatten()
        df_noness = df_noness[~np.isnan(df_noness)]

        population = _sample_population(effect_vals, rows_idx, rng)
        b0, b1, b2, method, gfb, bfb, log = score_boundaries(df_noness, df_ess, population)
        return {
            "iteration": i, "b0": b0, "b1": b1, "b2": b2,
            "b0_method": method, "gaussian_fallback": gfb, "band_fallback": bfb,
            "boundary_log": log,
            "cell_lines": ",".join(cell_lines[r] for r in rows_idx),
        }

    rows = Parallel(n_jobs=n_jobs)(delayed(iteration)(i) for i in range(n_iterations))
    return _write(pd.DataFrame(rows), "boundary_cell_line_subsampling.tsv")


def run_cell_line_bootstrap(effect_vals, cell_lines, ess_col_idx, noness_col_idx,
                            n_iterations, n_jobs):
    """Proper bootstrap: resample the full cohort of cell lines WITH replacement."""
    n_rows = len(cell_lines)
    print(f"Cell-line BOOTSTRAP ({n_rows} of {n_rows}, with replacement) — {n_iterations} iterations...")

    def iteration(i):
        rng = np.random.default_rng([SEED_CL_BOOT, i])
        rows_idx = rng.choice(n_rows, size=n_rows, replace=True)

        df_ess = effect_vals[np.ix_(rows_idx, ess_col_idx)].flatten()
        df_ess = df_ess[~np.isnan(df_ess)]
        df_noness = effect_vals[np.ix_(rows_idx, noness_col_idx)].flatten()
        df_noness = df_noness[~np.isnan(df_noness)]

        population = _sample_population(effect_vals, rows_idx, rng)
        b0, b1, b2, method, gfb, bfb, log = score_boundaries(df_noness, df_ess, population)
        return {
            "iteration": i, "b0": b0, "b1": b1, "b2": b2,
            "b0_method": method, "gaussian_fallback": gfb, "band_fallback": bfb,
            "boundary_log": log,
            "cell_lines": ",".join(cell_lines[r] for r in rows_idx),
        }

    rows = Parallel(n_jobs=n_jobs)(delayed(iteration)(i) for i in range(n_iterations))
    return _write(pd.DataFrame(rows), "boundary_cell_line_bootstrap.tsv")


# --- Per-cell-line axis ------------------------------------------------------
def run_per_cell_line(effect_vals, cell_lines, ess_col_idx, noness_col_idx, n_jobs, limit=None):
    """Compute ``b0`` / ``b1`` / ``b2`` **independently for every cell line**.

    Unlike the four resampling schemes above, this is *not* a resampling estimate
    of one pooled boundary: it computes a separate boundary triple **per cell
    line**, using only that line's own control gene-effect scores (the essential /
    non-essential controls read out in that single line) with that line's own
    gene-effect vector as the mixture ``population``. The spread across the
    resulting rows is therefore genuine **cell-line-to-cell-line biological
    heterogeneity** in where the essentiality boundary sits — a different quantity
    from the bootstrap/subsampling *sampling* spread of the pooled boundary.

    The boundary setting is identical to the resampling schemes
    (``Posterior (mixture, KDE)``, via ``score_boundaries``), so the per-line
    distribution and the resampling distributions are directly comparable. This is
    deterministic (no resampling), so there are no seeds — one row per cell line.
    It uses the same boundary *setting* as the per-cell-line ``b0`` pass in
    ``compare_pca_algorithms_all_cells.py`` (which omits the >300-NaN gene filter
    ``main`` applies here, so the two agree only to ≈0.003) but records the full
    ``b0``/``b1``/``b2`` triple and the same diagnostics as the resampling schemes.
    """
    idx = np.arange(len(cell_lines))
    if limit is not None:
        idx = idx[:limit]
    print(f"PER-CELL-LINE boundaries ({len(idx)} of {len(cell_lines)} cell lines, "
          f"mixture-KDE, own controls + own population)...")

    def iteration(r):
        row = effect_vals[r]
        df_ess = row[ess_col_idx]
        df_ess = df_ess[~np.isnan(df_ess)]
        df_noness = row[noness_col_idx]
        df_noness = df_noness[~np.isnan(df_noness)]
        population = row[np.isfinite(row)]

        b0, b1, b2, method, gfb, bfb, log = score_boundaries(df_noness, df_ess, population)
        return {
            "cell_line": cell_lines[r],
            "b0": b0, "b1": b1, "b2": b2,
            "b0_method": method, "gaussian_fallback": gfb, "band_fallback": bfb,
            "boundary_log": log,
            "n_essential": int(df_ess.size),
            "n_non_essential": int(df_noness.size),
            "n_population": int(population.size),
        }

    rows = Parallel(n_jobs=n_jobs)(delayed(iteration)(r) for r in idx)
    return _write(pd.DataFrame(rows), "boundary_per_cell_line.tsv")


def main():
    parser = argparse.ArgumentParser(description="Resampling analysis of decision boundaries.")
    parser.add_argument("--dry-run", action="store_true", help="Run 10 iterations per scheme for testing")
    parser.add_argument("--n-jobs", type=int, default=-1, help="Parallel jobs (default: all cores)")
    # Per-scheme iteration counts. The cell-line BOOTSTRAP defaults low because the
    # full-cohort bootstrap converges fast (b0 SD ~0.003 by 100 iters) yet is the
    # most expensive scheme (~10 s/iter); the 40-line subsampling has real variance
    # and is cheap, so it gets more iterations.
    parser.add_argument("--gene-sub-iter",  type=int, default=1000,  help="Iterations: gene subsampling (default 1000)")
    parser.add_argument("--gene-boot-iter", type=int, default=1000,  help="Iterations: gene bootstrap (default 1000)")
    parser.add_argument("--cell-sub-iter",  type=int, default=10000, help="Iterations: cell-line subsampling (default 10000)")
    parser.add_argument("--cell-boot-iter", type=int, default=1000,  help="Iterations: cell-line bootstrap (default 1000)")
    parser.add_argument("--n-iter", type=int, default=None,
                        help="Override ALL four scheme iteration counts with one value")
    parser.add_argument("--per-cell-line-only", action="store_true",
                        help="Compute ONLY the per-cell-line b0/b1/b2 (skip the four resampling "
                             "schemes, so the expensive bootstrap/subsampling TSVs are left untouched)")
    args = parser.parse_args()

    # Per-cell-line pass: capped to a handful of lines under --dry-run for a quick smoke test.
    per_cell_limit = 20 if args.dry_run else None

    if args.dry_run:
        gs_iter = gb_iter = cs_iter = cb_iter = 10
    elif args.n_iter is not None:
        gs_iter = gb_iter = cs_iter = cb_iter = args.n_iter
    else:
        gs_iter, gb_iter = args.gene_sub_iter, args.gene_boot_iter
        cs_iter, cb_iter = args.cell_sub_iter, args.cell_boot_iter

    cfg = load_config()
    require_release_data("DEPMAP25Q3", cfg)
    files = cfg["DATASETS"]["DEPMAP25Q3"]["FILES"]
    raw_dir = root_dir / cfg["DIRECTORIES"]["DATA_RAW_DEPMAP25Q3"]

    print(f"Loading gene effect dataset from {raw_dir / files['CRISPR_GENE_EFFECT']}...")
    effect_df = pd.read_csv(raw_dir / files["CRISPR_GENE_EFFECT"], index_col=0)
    effect_df = effect_df[~effect_df.index.duplicated()]
    effect_df.columns = [col.split()[0] for col in effect_df.columns]
    effect_df = effect_df.loc[:, ~effect_df.columns.duplicated()]
    # Match the notebook / pipeline: drop genes missing in > 300 cell lines.
    na_counts = effect_df.isna().sum(axis=0)
    effect_df = effect_df[na_counts[na_counts <= 300].index]

    print("Loading gold-standard controls...")
    ess_df = pd.read_csv(raw_dir / files["COMMON_ESSENTIAL_CONTROLS"])
    noness_df = pd.read_csv(raw_dir / files["NONESSENTIAL_CONTROLS"])
    gene_df = pd.read_csv(raw_dir / files["GENE_METADATA"], low_memory=False)

    # Resolve controls the same way the notebook / module do, and sort the
    # intersections (determinism contract).
    ess_symbols = sorted(set(resolve_control_symbols(ess_df, gene_df)) & set(effect_df.columns))
    noness_symbols = sorted(set(resolve_control_symbols(noness_df, gene_df)) & set(effect_df.columns))

    effect_vals = np.ascontiguousarray(effect_df.values, dtype=float)
    genes = list(effect_df.columns)
    cell_lines = list(effect_df.index)
    col_pos = {g: i for i, g in enumerate(genes)}
    ess_col_idx = np.array([col_pos[g] for g in ess_symbols])
    noness_col_idx = np.array([col_pos[g] for g in noness_symbols])

    print(f"Effect matrix: {effect_vals.shape[0]} cell lines x {effect_vals.shape[1]} genes")
    print(f"Controls -> essential: {len(ess_symbols)}, non-essential: {len(noness_symbols)}")

    # Per-cell-line-only mode: compute just the new per-cell-line boundaries and stop,
    # so the four expensive resampling TSVs on disk are left untouched.
    if args.per_cell_line_only:
        print("\nPer-cell-line-only mode: skipping the four resampling schemes.\n")
        t0 = time.time()
        run_per_cell_line(effect_vals, cell_lines, ess_col_idx, noness_col_idx,
                          args.n_jobs, per_cell_limit)
        print(f"\nTotal time elapsed: {time.time() - t0:.2f} seconds")
        return

    # Mixture-prior population for the gene schemes: a seeded sample of the whole
    # matrix (does not depend on which genes are resampled), computed once.
    all_rows = np.arange(effect_vals.shape[0])
    gene_pop = _sample_population(effect_vals, all_rows, np.random.default_rng(SEED_GENE_POP))
    print(f"Mixture population (gene schemes): {len(gene_pop)} values")
    print(f"Iterations -> gene_sub:{gs_iter} gene_boot:{gb_iter} "
          f"cell_sub:{cs_iter} cell_boot:{cb_iter}\n")

    t0 = time.time()

    run_gene_subsampling(effect_vals, genes, gene_pop, gs_iter, args.n_jobs)
    print("-" * 60)
    run_gene_bootstrap(effect_vals, ess_col_idx, noness_col_idx, ess_symbols, noness_symbols,
                       gene_pop, gb_iter, args.n_jobs)
    print("-" * 60)
    run_cell_line_subsampling(effect_vals, cell_lines, ess_col_idx, noness_col_idx, cs_iter, args.n_jobs)
    print("-" * 60)
    run_cell_line_bootstrap(effect_vals, cell_lines, ess_col_idx, noness_col_idx, cb_iter, args.n_jobs)
    print("-" * 60)
    run_per_cell_line(effect_vals, cell_lines, ess_col_idx, noness_col_idx, args.n_jobs, per_cell_limit)

    print(f"\nTotal time elapsed: {time.time() - t0:.2f} seconds")


if __name__ == "__main__":
    main()
