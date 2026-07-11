"""
Transform CRISPRGeneEffect -> mixture-KDE posterior essentiality  ``P(essential | x)``
=====================================================================================

Calibrate the project's mixture-KDE posterior from the gold-standard Achilles
control gene sets and apply it to a full DepMap gene-effect matrix, producing a
cell-lines x genes matrix of ``P(essential | x)`` aligned cell-for-cell /
gene-for-gene with DepMap's released ``CRISPRGeneDependency.csv`` so the two can be
compared directly.

Method (see ``modules/mixture_kde_posterior.py`` and ``docs/boundary_methods.md``):

- ``posterior_model="kde"``  -- Silverman-bandwidth Gaussian KDE class likelihoods
  ``f_E`` / ``f_N`` fit to the pooled essential / non-essential control scores.
- ``posterior_prior="mixture"`` -- the data-driven essential mixing weight ``pi_E``
  fit under those KDE class densities (the coherent "mixture-KDE" prior).
- ``P(essential | x) = pi_E f_E(x) / (pi_E f_E(x) + (1 - pi_E) f_N(x))``.

Controls: ``AchillesCommonEssentialControls.csv`` (essential) and
``AchillesNonessentialControls.csv`` (non-essential).

Outputs (to ``data/processed/DepMapVariablyEssential/``):

- ``posterior_essential_mixture_kde_<release>.csv`` -- the posterior matrix.
- ``posterior_essential_mixture_kde_<release>.meta.json`` -- fit diagnostics
  (``pi_E``, ``b0``, control sizes, config).

``--per-line`` fits an **independent** posterior for every cell line (each calibrated
from its own controls / population; line-relative, closer to how DepMap derives
``CRISPRGeneDependency``), writing instead:

- ``posterior_essential_mixture_kde_perline_<release>.csv`` -- the per-line matrix.
- ``posterior_essential_mixture_kde_perline_<release>.params.tsv`` -- per-line
  ``pi_E`` / ``b0`` / control counts / status.
- ``posterior_essential_mixture_kde_perline_<release>.meta.json`` -- run metadata.

Run from the repo root:

    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py --dry-run
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py --per-line
    PYTHONPATH=. python apps/DepMapVariablyEssential/scripts/transform_geneeffect_to_posterior.py --release DEPMAP26Q1
"""

import argparse
import json
import os
import sys
import time
from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd

root_dir = Path(__file__).resolve().parent.parent.parent.parent
sys.path.append(str(root_dir))

from shared_utils.python.config_loader import load_config, get_default_release, require_release_data
from apps.DepMapVariablyEssential.modules.mixture_kde_posterior import (
    fit_posterior_transform,
    fit_posterior_transform_per_line,
    resolve_control_genes,
    transform_effect_matrix,
)


def _resolve_paths(cfg, release):
    """Absolute paths for the effect matrix and the two Achilles control tables."""
    raw_dir = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
    files = cfg["DATASETS"][release]["FILES"]
    return {
        "effect": raw_dir / files["CRISPR_GENE_EFFECT"],
        "ess_controls": raw_dir / files["COMMON_ESSENTIAL_CONTROLS"],
        "non_controls": raw_dir / files["NONESSENTIAL_CONTROLS"],
        "model": raw_dir / files["MODEL"],
    }


def _myeloid_cell_lines(model_path, effect_index):
    """Cancer-Myeloid ModelIDs present in the effect matrix (matches data_loader)."""
    model_df = pd.read_csv(model_path)
    myeloid = model_df[
        (model_df["OncotreeLineage"] == "Myeloid")
        & (model_df["OncotreePrimaryDisease"] != "Non-Cancerous")
    ]["ModelID"].tolist()
    return sorted(set(myeloid) & set(effect_index))


def _run_per_line(args, effect_df, ess_genes, non_ess_genes, release, paths, out_dir, t0):
    """Per-cell-line variant: fit an independent mixture-KDE posterior for each line.

    Writes the per-line posterior matrix, the per-line ``pi_E`` / ``b0`` diagnostics
    table, and a metadata JSON. The transform is line-relative (each line calibrated
    from its own controls); thin lines follow ``--thin-line``.
    """
    print(f"[3/5] Fitting per-cell-line mixture-KDE posteriors "
          f"(model={args.posterior_model}, prior={args.posterior_prior}, "
          f"min_controls={args.min_controls}, thin_line={args.thin_line}, n_jobs={args.n_jobs})...")
    plf = fit_posterior_transform_per_line(
        effect_df, ess_genes, non_ess_genes,
        posterior_model=args.posterior_model, posterior_prior=args.posterior_prior,
        min_controls=args.min_controls, thin_line=args.thin_line,
        n_jobs=args.n_jobs, verbose=True,
    )
    params = plf.params_table()
    n_thin = int((params["status"] == "thin").sum())
    print(f"      fit {plf.n_fit}/{effect_df.shape[0]} lines ({n_thin} thin).")
    fit_rows = params[params["status"] == "fit"]
    if len(fit_rows):
        print(f"      per-line pi_E: median={fit_rows['pi_e'].median():.4f} "
              f"[{fit_rows['pi_e'].min():.4f}, {fit_rows['pi_e'].max():.4f}]")
        print(f"      per-line b0  : median={fit_rows['b0'].median():.4f} "
              f"[{fit_rows['b0'].min():.4f}, {fit_rows['b0'].max():.4f}]")

    stem = f"posterior_essential_mixture_kde_perline_{release}"
    if args.nrows:
        stem += f"_first{args.nrows}"
    csv_path = out_dir / f"{stem}.csv"
    params_path = out_dir / f"{stem}.params.tsv"
    meta_path = out_dir / f"{stem}.meta.json"

    meta = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "release": release,
        "method": "mixture_kde_posterior_per_line",
        "posterior_model": args.posterior_model,
        "posterior_prior": args.posterior_prior,
        "min_controls": args.min_controls,
        "thin_line": args.thin_line,
        "n_lines": int(effect_df.shape[0]),
        "n_genes": int(effect_df.shape[1]),
        "n_fit": int(plf.n_fit),
        "n_thin": n_thin,
        "n_ess_control_genes": len(ess_genes),
        "n_non_control_genes": len(non_ess_genes),
        "effect_source": str(paths["effect"]),
        "output_csv": str(csv_path),
        "params_table": str(params_path),
    }
    if len(fit_rows):
        meta["pi_e_median"] = float(fit_rows["pi_e"].median())
        meta["b0_median"] = float(fit_rows["b0"].median())

    if args.dry_run:
        print("[4/5] --dry-run: skipping transform/write.")
        print(json.dumps(meta, indent=2))
        print(f"[5/5] Done (dry run) in {time.time() - t0:.1f}s")
        return

    print("[4/5] Transforming per line -> P(essential | x)...")
    posterior_df = plf.transform(effect_df)
    vals = posterior_df.to_numpy()
    finite = np.isfinite(vals)
    frac_ess = (float((vals[finite] >= 0.5).sum()) / float(finite.sum())) if finite.sum() else float("nan")
    print(f"      posterior matrix: {posterior_df.shape[0]} x {posterior_df.shape[1]}; "
          f"fraction of measured entries with P>=0.5: {frac_ess:.3f}")

    print(f"[5/5] Writing:\n        {csv_path}\n        {params_path}\n        {meta_path}")
    tmp_csv = csv_path.with_name(f".{csv_path.name}.partial")
    posterior_df.to_csv(tmp_csv, float_format=args.float_format)
    os.replace(tmp_csv, csv_path)
    params.to_csv(params_path, sep="\t")
    with open(meta_path, "w") as f:
        json.dump(meta, f, indent=2)
    print(f"Done in {time.time() - t0:.1f}s")


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--release", default=None,
                        help="DepMap release key (default: GLOBAL_VARS.DEFAULT_DEPMAP_RELEASE).")
    parser.add_argument("--fit-cohort", choices=["all", "myeloid"], default="all",
                        help="Cell lines used to CALIBRATE the densities/prior. The transform is "
                             "always applied to the full matrix. Default: all.")
    parser.add_argument("--posterior-model", default="kde",
                        help="Density family for f_E/f_N (default: kde).")
    parser.add_argument("--posterior-prior", default="mixture",
                        help="Prior strategy for pi_E (default: mixture -> the KDE-mixture prior).")
    parser.add_argument("--control-cap", type=int, default=None,
                        help="Optional cap on pooled control scores before the KDE fit (speed; "
                             "deterministic subsample). Default: use all.")
    parser.add_argument("--float-format", default="%.5f",
                        help="Float format for the output CSV (default: %%.5f).")
    parser.add_argument("--output-dir", default=None,
                        help="Override the output directory (default: data/processed/DepMapVariablyEssential).")
    parser.add_argument("--nrows", type=int, default=None,
                        help="Debug: read only the first N cell lines of the effect matrix.")
    parser.add_argument("--dry-run", action="store_true",
                        help="Fit and report diagnostics, but do not transform/write the full matrix.")
    parser.add_argument("--per-line", action="store_true",
                        help="Fit an INDEPENDENT posterior per cell line (line-relative), instead of "
                             "one global fit. Ignores --fit-cohort / --control-cap.")
    parser.add_argument("--min-controls", type=int, default=30,
                        help="Per-line mode: min finite controls per side to fit a line (default: 30).")
    parser.add_argument("--thin-line", choices=["nan", "global"], default="nan",
                        help="Per-line mode: policy for lines below --min-controls: 'nan' row "
                             "(default) or 'global' pooled-fit fallback.")
    parser.add_argument("--n-jobs", type=int, default=1,
                        help="Per-line mode: parallelism for per-line fits (joblib; default: 1).")
    args = parser.parse_args()

    t0 = time.time()
    cfg = load_config()
    release = (args.release or get_default_release(cfg)).upper()
    require_release_data(release, cfg)
    paths = _resolve_paths(cfg, release)

    print(f"[1/5] Loading gene-effect matrix: {paths['effect'].name}")
    effect_df = pd.read_csv(paths["effect"], index_col=0, nrows=args.nrows)
    print(f"      effect matrix: {effect_df.shape[0]} cell lines x {effect_df.shape[1]} genes")

    print(f"[2/5] Loading Achilles controls: {paths['ess_controls'].name}, {paths['non_controls'].name}")
    ess_control_df = pd.read_csv(paths["ess_controls"])
    non_control_df = pd.read_csv(paths["non_controls"])
    ess_genes, non_ess_genes = resolve_control_genes(effect_df, ess_control_df, non_control_df)
    print(f"      controls matched in effect matrix: {len(ess_genes)} essential, {len(non_ess_genes)} non-essential")

    out_dir = Path(args.output_dir) if args.output_dir else (
        root_dir / "data" / "processed" / "DepMapVariablyEssential"
    )
    out_dir.mkdir(parents=True, exist_ok=True)

    # Per-cell-line variant: independent fit per line (ignores --fit-cohort / --control-cap).
    if args.per_line:
        _run_per_line(args, effect_df, ess_genes, non_ess_genes, release, paths, out_dir, t0)
        return

    cohort = None
    if args.fit_cohort == "myeloid":
        cohort = _myeloid_cell_lines(paths["model"], effect_df.index)
        print(f"      calibrating on {len(cohort)} cancer-Myeloid cell lines")
    else:
        print(f"      calibrating on all {effect_df.shape[0]} cell lines")

    print(f"[3/5] Fitting mixture-KDE posterior "
          f"(model={args.posterior_model}, prior={args.posterior_prior})...")
    fit = fit_posterior_transform(
        effect_df, ess_genes, non_ess_genes, cohort=cohort,
        posterior_model=args.posterior_model, posterior_prior=args.posterior_prior,
        control_cap=args.control_cap,
    )
    print(f"      pi_E={fit.pi_e:.4f}  b0={fit.b0:.4f}  "
          f"n_ess_scores={fit.n_ess}  n_non_scores={fit.n_non}")
    print(f"      control medians: essential={fit.meta['median_ess']:.3f}, "
          f"non-essential={fit.meta['median_non']:.3f}")

    stem = f"posterior_essential_mixture_kde_{release}"
    if args.nrows:
        stem += f"_first{args.nrows}"
    csv_path = out_dir / f"{stem}.csv"
    meta_path = out_dir / f"{stem}.meta.json"

    meta = {
        "generated_at": datetime.now().isoformat(timespec="seconds"),
        "release": release,
        "method": "mixture_kde_posterior",
        "posterior_model": fit.posterior_model,
        "posterior_prior": fit.posterior_prior,
        "pi_e": fit.pi_e,
        "b0": fit.b0,
        "fit_cohort": args.fit_cohort,
        "cohort_size": fit.cohort_size,
        "n_ess_scores": fit.n_ess,
        "n_non_scores": fit.n_non,
        "control_cap": args.control_cap,
        "effect_source": str(paths["effect"]),
        "ess_controls_source": str(paths["ess_controls"]),
        "non_controls_source": str(paths["non_controls"]),
        "output_csv": str(csv_path),
        "n_cell_lines": int(effect_df.shape[0]),
        "n_genes": int(effect_df.shape[1]),
        **{f"meta_{k}": v for k, v in fit.meta.items()},
    }

    if args.dry_run:
        print("[4/5] --dry-run: skipping transform/write.")
        print(json.dumps(meta, indent=2))
        print(f"[5/5] Done (dry run) in {time.time() - t0:.1f}s")
        return

    print("[4/5] Transforming full effect matrix -> P(essential | x)...")
    posterior_df = transform_effect_matrix(effect_df, fit)
    frac_ess = float((posterior_df.to_numpy() >= 0.5).sum()) / float(np.isfinite(posterior_df.to_numpy()).sum())
    print(f"      posterior matrix: {posterior_df.shape[0]} x {posterior_df.shape[1]}; "
          f"fraction of measured entries with P>=0.5: {frac_ess:.3f}")

    print(f"[5/5] Writing:\n        {csv_path}\n        {meta_path}")
    # Atomic-ish write: temp file + replace so a kill mid-write leaves no truncated CSV.
    tmp_csv = csv_path.with_name(f".{csv_path.name}.partial")
    posterior_df.to_csv(tmp_csv, float_format=args.float_format)
    os.replace(tmp_csv, csv_path)
    with open(meta_path, "w") as f:
        json.dump(meta, f, indent=2)

    print(f"Done in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
