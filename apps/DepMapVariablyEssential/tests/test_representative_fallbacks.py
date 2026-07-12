"""
Parity regression for the compute-fallbacks in
``scripts/compare_representative_variants_all_cells.py``.

The representative comparison is *read-else-compute*: each variability representative's
per-gene score is normally **read** from its family output table, and only recomputed from
the underlying engine if that table is missing. One fallback is registered per family (its
highest-SSD rep); this test exercises those otherwise-dormant **compute** paths and asserts
each reproduces the canonical read score (rank correlation ~ 1.0), so the "compute if not
available" fallback can be trusted.

Data-guarded: skips cleanly when ``data/raw`` (the effect matrix / global posterior) or a
family output table is absent. It is deliberately heavyweight (runs the real PCA / boundary /
posterior engines over the full cohort), so expect a few minutes when it does run.
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from shared_utils.python.config_loader import load_config, get_default_release  # noqa: E402
import apps.DepMapVariablyEssential.scripts.compare_representative_variants_all_cells as C  # noqa: E402

_FAM = {f["key"]: f for f in C.FAMILIES}
# (family, variant, compute fn) for every registered fallback -> its family table+column.
CASES = [(fam, var, fn) for (fam, var), fn in C.FALLBACKS.items()]


@pytest.fixture(scope="module")
def ctx():
    cfg = load_config()
    release = get_default_release(cfg)
    try:
        raw = Path(cfg["DIRECTORIES"][f"DATA_RAW_{release}"])
        files = cfg["DATASETS"][release]["FILES"]
    except KeyError:
        pytest.skip(f"release {release} not configured")
    effect_path = raw / files["CRISPR_GENE_EFFECT"]
    if not effect_path.exists():
        pytest.skip(f"effect matrix missing: {effect_path}")
    effect = C._load_matrix(effect_path)
    gene_sets = C.load_control_sets(effect.columns)
    return dict(effect=effect, cohort=effect.index.tolist(), release=release,
                ess=gene_sets["essential"], non=gene_sets["non_essential"],
                global_posterior_path=C.PROC / f"posterior_essential_mixture_kde_{release}.csv")


@pytest.mark.parametrize("family,variant,fn", CASES, ids=[f"{f}:{v}" for f, v, _ in CASES])
def test_fallback_matches_read(ctx, family, variant, fn):
    fam = _FAM[family]
    read = C._read_column(fam["table"], fam["col"](variant))
    if read is None:
        pytest.skip(f"family output {fam['table']} not available")
    if "posterior" in fam["table"].lower() and not ctx["global_posterior_path"].exists():
        pytest.skip("global posterior matrix not available")

    computed = fn(ctx).groupby(level=0).first()
    read = read.groupby(level=0).first()
    common = sorted(set(computed.dropna().index) & set(read.dropna().index))
    assert len(common) > 1000, f"too few overlapping genes ({len(common)})"
    rho = computed.reindex(common).rank().corr(read.reindex(common).rank())
    assert rho > 0.99, f"{family}:{variant} compute-fallback diverged from the read (Spearman {rho:.4f})"
