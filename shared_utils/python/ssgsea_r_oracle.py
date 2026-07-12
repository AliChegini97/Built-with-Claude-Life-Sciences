"""Gold-standard oracle: run the real Broad ssGSEA2.0 R CLI via subprocess.

This is **not** a production scorer — it is a validation oracle. It writes the
expression matrix (GCT) and gene sets (GMT), invokes ``ssgsea-cli.R`` (the exact
Broad ssGSEA2.0 pipeline, https://github.com/broadinstitute/ssGSEA2.0) as a
subprocess, and parses the ``<prefix>-scores.gct`` output back into a
gene-sets × samples :class:`pandas.DataFrame`. Use it to (a) settle the ES-vs-NES
question definitively, (b) certify the pure-Python backends in
``shared_utils.python.ssgsea`` to high precision, and (c) produce authoritative
scores for gene sets that have no DepMap ground truth (MitoCarta3.0, AML-LSC).

Why subprocess (not rpy2): ``ssgsea-cli.R`` is file-in/file-out and built for
pipeline integration, so a subprocess gives process isolation, no rpy2 build/ABI
pain, and no marshalling a huge matrix through an in-process bridge.

Requirements (R-gated — :func:`oracle_available` reports what's missing):
* ``Rscript`` on PATH;
* the ssGSEA2.0 repo checked out (``git clone https://github.com/broadinstitute/ssGSEA2.0``),
  path passed as ``rscript_dir``;
* R packages: ``cmapR`` (Bioconductor), ``optparse``, ``doParallel``, ``foreach``,
  ``magrittr``, ``gtools``, ``verification``, ``RColorBrewer``, ``pacman``. Install:
  ``Rscript -e 'install.packages(c("optparse","doParallel","foreach","magrittr","gtools","verification","RColorBrewer","pacman")); if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager"); BiocManager::install("cmapR")'``

This module keeps the core repo Python-first (GEMINI.md §3): nothing here runs
unless you explicitly call it and the R toolchain is present.
"""
from __future__ import annotations

import logging
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from shared_utils.python.ssgsea import (
    DEFAULT_MAX_SIZE, DEFAULT_MIN_OVERLAP, DEFAULT_WEIGHT, coerce_gene_sets)

logger = logging.getLogger(__name__)

_R_PACKAGES = ("cmapR", "optparse", "doParallel", "foreach", "magrittr",
               "gtools", "verification", "RColorBrewer", "pacman")


# --------------------------------------------------------------------------- #
# Availability / gating
# --------------------------------------------------------------------------- #
def oracle_available(rscript_dir: str | Path | None = None) -> tuple[bool, str]:
    """Return ``(ok, message)`` describing whether the R oracle can run.

    Checks ``Rscript`` on PATH, the installed R packages, and (if given) that
    ``rscript_dir`` contains ``ssgsea-cli.R``.
    """
    if shutil.which("Rscript") is None:
        return False, "Rscript not found on PATH (install R)."
    chk = subprocess.run(
        ["Rscript", "-e",
         f'cat(paste(setdiff(c({",".join(repr(p) for p in _R_PACKAGES)}), '
         'rownames(installed.packages())), collapse=","))'],
        capture_output=True, text=True)
    missing = [m for m in chk.stdout.strip().split(",") if m]
    if missing:
        return False, f"missing R packages: {', '.join(missing)}"
    if rscript_dir is not None:
        cli = Path(rscript_dir) / "ssgsea-cli.R"
        if not cli.is_file():
            return False, f"ssgsea-cli.R not found under {rscript_dir}"
    return True, "ok"


# --------------------------------------------------------------------------- #
# GCT / GMT writers + GCT reader
# --------------------------------------------------------------------------- #
def write_gct(expr: pd.DataFrame, path: str | Path) -> Path:
    """Write a **genes × samples** frame as a GCT v1.2 text file (cmapR-readable)."""
    path = Path(path)
    n_row, n_col = expr.shape
    with path.open("w") as fh:
        fh.write("#1.2\n")
        fh.write(f"{n_row}\t{n_col}\n")
        fh.write("Name\tDescription\t" + "\t".join(map(str, expr.columns)) + "\n")
        vals = expr.to_numpy()
        for gene, row in zip(expr.index, vals):
            fh.write(f"{gene}\tna\t" + "\t".join(f"{v:.6g}" for v in row) + "\n")
    return path


def write_gmt(gene_sets, path: str | Path) -> Path:
    """Write ``{name: [genes]}`` (or a GeneSetCollection) as a GMT file."""
    path = Path(path)
    sets = coerce_gene_sets(gene_sets)
    with path.open("w") as fh:
        for name, genes in sets.items():
            fh.write("\t".join([str(name), "na", *map(str, genes)]) + "\n")
    return path


def read_scores_gct(path: str | Path) -> pd.DataFrame:
    """Parse a ssGSEA2.0 ``-scores.gct`` into a **gene-sets × samples** frame.

    GCT v1.3 has ``#1.3`` then ``nrow ncol nrow_meta ncol_meta``; the score matrix
    starts after the row-metadata columns. This reads it generically (works for
    v1.2 and v1.3) by locating the data columns from the declared metadata counts.
    """
    lines = Path(path).read_text().splitlines()
    ver = lines[0].strip()
    dims = lines[1].split("\t")
    n_row, n_col = int(dims[0]), int(dims[1])
    n_rmeta = int(dims[2]) if len(dims) > 2 else 0
    header = lines[2].split("\t")
    sample_cols = header[1 + n_rmeta:]              # skip id col + row-meta cols
    assert len(sample_cols) == n_col, (len(sample_cols), n_col)
    ids, data = [], []
    for ln in lines[3: 3 + n_row]:
        parts = ln.split("\t")
        ids.append(parts[0])
        data.append([float(x) if x not in ("", "NA", "NaN") else np.nan
                     for x in parts[1 + n_rmeta:]])
    df = pd.DataFrame(data, index=pd.Index(ids, name="gene_set"), columns=sample_cols)
    return df.astype(np.float64)


# --------------------------------------------------------------------------- #
# Run the CLI
# --------------------------------------------------------------------------- #
def run_ssgsea2_cli(
    expr: pd.DataFrame,
    gene_sets,
    rscript_dir: str | Path,
    work_dir: str | Path,
    *,
    weight: float = DEFAULT_WEIGHT,
    sample_norm: str = "rank",
    correl_type: str = "z.score",
    statistic: str = "area.under.RES",
    score_type: str = "NES",
    nperm: int = 1000,
    min_overlap: int = DEFAULT_MIN_OVERLAP,
    max_size: int | None = DEFAULT_MAX_SIZE,
    timeout: int | None = None,
) -> pd.DataFrame:
    """Run the real Broad ssGSEA2.0 CLI and return a gene-sets × samples frame.

    ``expr`` is genes × samples (z-scored if reproducing DepMap). ``rscript_dir``
    is the checked-out ssGSEA2.0 repo. Gene sets whose raw size exceeds
    ``max_size`` are dropped up front to mirror the Python backends (the CLI keeps
    a min-overlap floor of ``min_overlap``). Raises with a clear message if the R
    toolchain is unavailable or the CLI fails.
    """
    ok, msg = oracle_available(rscript_dir)
    if not ok:
        raise RuntimeError(f"ssGSEA2.0 R oracle unavailable: {msg}")

    work = Path(work_dir)
    work.mkdir(parents=True, exist_ok=True)
    sets = coerce_gene_sets(gene_sets)
    if max_size is not None:
        sets = {k: v for k, v in sets.items() if len(set(v)) <= max_size}

    gct = write_gct(expr, work / "input.gct")
    gmt = write_gmt(sets, work / "sets.gmt")
    prefix = str(work / "oracle")

    cmd = [
        "Rscript", str(Path(rscript_dir) / "ssgsea-cli.R"),
        "-i", str(gct), "-d", str(gmt), "-o", prefix,
        "-n", sample_norm, "-w", str(weight), "-c", correl_type,
        "-t", statistic, "-s", score_type, "-p", str(nperm),
        "-m", str(min_overlap),
        "-e", "FALSE",          # no per-signature GCT export
        "-x", "FALSE",          # no extended row annotations
        "-l", "TRUE",           # parallelize across gene sets
        "-z", str(rscript_dir),
    ]
    logger.info("Running ssGSEA2.0 CLI: score=%s nperm=%s sets=%d samples=%d",
                score_type, nperm, len(sets), expr.shape[1])
    proc = subprocess.run(cmd, capture_output=True, text=True, cwd=work, timeout=timeout)
    scores_gct = Path(f"{prefix}-scores.gct")
    if proc.returncode != 0 or not scores_gct.is_file():
        tail = "\n".join((proc.stderr or proc.stdout).splitlines()[-25:])
        raise RuntimeError(f"ssgsea-cli.R failed (rc={proc.returncode}):\n{tail}")
    return read_scores_gct(scores_gct)
