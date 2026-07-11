"""
Tests for the section-4 boundary-sensitivity analysis of
``notebooks/visualize_boundary_methods.ipynb`` — the balanced-factorial η²
variance decomposition that quantifies which ``decision_boundaries.py`` setting
(``posterior_model`` / ``posterior_prior`` / ``posterior_tail`` / cohort) moves
``b0`` / ``b1`` / ``b2`` the most.

The math lives in the shipped module; these tests re-derive the factorial with the
real ``calculate_boundaries`` on small synthetic Gaussian controls (fast, data-free),
plus one data-guarded check on the real DepMap matrix that skips when ``data/raw`` is
absent. They mirror the analyses/tests the section-4 round table converged on:

- determinism: the factorial is bit-identical run-to-run (seeded module),
- ordering: ``b2 < b0 < b1`` in every cell,
- η² partition: main effects + all 2-way + residual sum to exactly 100 % per metric,
- prior dominance is *level-dependent*: the data-driven ``mixture`` level (π_E≈0.12,
  the biologically-correct base rate, far in log-odds from the two naive defaults)
  drives most of the prior's share, so the η² is reported both with and without it
  (no presupposed direction, and the drop is read as level-dependence, not as the
  mixture level being an artifact),
- tail is the rank-stable #1 driver of band width across ≥6 tail levels,
- (guarded) on real data: prior tops ``b0``, tail tops the band, partition holds,
  ordering holds, and ``n_Myeloid < n_All``.
"""

import sys
import itertools
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

# Mirror the README's PYTHONPATH=. convention so the app package imports work.
sys.path.insert(0, str(Path(__file__).resolve().parents[3]))

from apps.DepMapVariablyEssential.modules.decision_boundaries import (  # noqa: E402
    calculate_boundaries,
    resolve_control_symbols,
)

FACTORS = ["Cohort", "posterior_model", "posterior_prior", "posterior_tail"]
TARGETS = ["b0", "b1", "b2", "band"]


# --------------------------------------------------------------------------- helpers
def eta2_decomposition(frame, targets, factors):
    """Balanced-factorial η² = SS(effect)/SS(total): main effects + all 2-way
    interactions + a ``_residual`` term (unshown 3-way+ structure). Each target's
    column sums to exactly 1.0 by construction. Identical to the notebook helper."""
    out = {}
    for y in targets:
        yv = frame[y].astype(float).values
        grand = yv.mean()
        ss_tot = ((yv - grand) ** 2).sum()
        codes = {f: frame[f].values for f in factors}
        ss, main_eff = {}, {}
        for f in factors:
            eff = np.zeros_like(yv)
            for lev in np.unique(codes[f]):
                eff[codes[f] == lev] = yv[codes[f] == lev].mean() - grand
            ss[f] = (eff ** 2).sum()
            main_eff[f] = eff
        for f1, f2 in itertools.combinations(factors, 2):
            inter = np.zeros_like(yv)
            key = np.array([f"{a}|{b}" for a, b in zip(codes[f1], codes[f2])])
            for lev in np.unique(key):
                inter[key == lev] = yv[key == lev].mean() - grand
            inter = inter - main_eff[f1] - main_eff[f2]
            ss[f"{f1}x{f2}"] = (inter ** 2).sum()
        eta = {k: (v / ss_tot if ss_tot > 0 else 0.0) for k, v in ss.items()}
        eta["_residual"] = 1.0 - sum(eta.values())
        out[y] = pd.Series(eta)
    return pd.DataFrame(out)


def _toy_controls(seed, mu_n=0.0, mu_e=-1.0, sigma=0.25, n=3000):
    """Two synthetic Gaussian control sets + a bimodal population for the mixture prior."""
    rng = np.random.default_rng(seed)
    dn = rng.normal(mu_n, sigma, n)
    de = rng.normal(mu_e, sigma, n)
    population = np.concatenate([rng.normal(mu_e, sigma, 3000), rng.normal(mu_n, sigma, 7000)])
    return dn, de, population


def _toy_controls_big(seed, mu_n=0.0, mu_e=-1.0, sigma=0.25, n=3000):
    """Like ``_toy_controls`` but with a >100k population so the mixture prior's ONLY
    stochastic path — ``_subsample`` -> seeded ``np.random.default_rng(42).choice`` above
    the 100k cap — actually fires (the small-population toy never reaches it)."""
    rng = np.random.default_rng(seed)
    dn = rng.normal(mu_n, sigma, n)
    de = rng.normal(mu_e, sigma, n)
    population = np.concatenate([rng.normal(mu_e, sigma, 45_000), rng.normal(mu_n, sigma, 105_000)])
    return dn, de, population


def _all_order_ss(frame, y, factors):
    """The COMPLETE orthogonal SS decomposition (every 1-, 2-, 3-, 4-way effect) via
    Möbius inversion of the cell means. Returns (SS_total, {subset: SS}). For a balanced
    full factorial the effect SS sum to SS_total exactly — used to prove the reported
    ``_residual`` is genuine higher-order structure, not a silently reabsorbed dropped term."""
    yv = frame[y].astype(float).values
    grand = yv.mean()
    ss_tot = ((yv - grand) ** 2).sum()
    codes = {f: frame[f].values for f in factors}
    contained, ss = {}, {}
    for k in range(1, len(factors) + 1):
        for S in itertools.combinations(factors, k):
            key = np.array(["|".join(str(codes[f][i]) for f in S) for i in range(len(yv))])
            eff = np.zeros_like(yv)
            for lev in np.unique(key):
                eff[key == lev] = yv[key == lev].mean() - grand
            for j in range(1, k):
                for T in itertools.combinations(S, j):
                    eff = eff - contained[T]
            contained[S] = eff
            ss[S] = (eff ** 2).sum()
    return ss_tot, ss


# Two synthetic "cohorts" (the 2-level cohort factor).
_TOY_COHORTS = {"A": _toy_controls(1), "B": _toy_controls(2, mu_n=-0.05, mu_e=-1.1)}


def _build_toy_factorial(models, priors, tails, cohorts=_TOY_COHORTS):
    """A balanced posterior factorial computed only through the shipped
    ``calculate_boundaries`` (no re-implemented boundary math)."""
    rows = []
    for cname, (dn, de, population) in cohorts.items():
        for model in models:
            for prior in priors:
                for tail in tails:
                    b0, b1, b2 = calculate_boundaries(
                        dn, de, method="posterior", posterior_model=model,
                        posterior_prior=prior, posterior_tail=tail, population=population,
                    )
                    rows.append(dict(Cohort=cname, posterior_model=model,
                                     posterior_prior=prior, posterior_tail=f"{tail:.2f}",
                                     b0=b0, b1=b1, b2=b2, band=b1 - b2))
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------- tests
def test_factorial_determinism_synthetic():
    """The toy factorial is bit-identical across two independent builds — the seeded
    module makes every eta-squared number reproducible. Includes a >100k-population
    cohort AND the mixture prior so the module's only stochastic path (the seeded
    ``_subsample`` above the 100k cap) is actually exercised, not just asserted."""
    cohorts = {"A": _toy_controls(1), "BIG": _toy_controls_big(9)}
    kw = dict(models=["gaussian", "kde"], priors=["equal", "controls", "mixture"],
              tails=[0.05, 0.20], cohorts=cohorts)
    f1 = _build_toy_factorial(**kw)
    f2 = _build_toy_factorial(**kw)
    assert len(f1) == 2 * 2 * 3 * 2  # cohort x model x prior x tail
    for col in TARGETS:
        assert np.array_equal(f1[col].values, f2[col].values), f"{col} not bit-identical"


def test_ordering_invariant_synthetic():
    """b2 < b0 < b1 holds in every cell of the toy factorial (structural, not incidental)."""
    f = _build_toy_factorial(["gaussian", "kde", "skewnorm", "t"],
                             ["equal", "controls", "mixture"], [0.05, 0.10, 0.20])
    assert ((f.b2 < f.b0) & (f.b0 < f.b1)).all()


def test_eta2_full_partition_synthetic():
    """The full SS partition (main effects + all 2-way + residual) sums to exactly
    100 % per metric — no silently dropped terms, and the residual is real 3-way+
    structure rather than error."""
    f = _build_toy_factorial(["gaussian", "kde"], ["equal", "controls", "mixture"],
                             [0.05, 0.10, 0.20])
    eta = eta2_decomposition(f, TARGETS, FACTORS)
    # every main effect + interaction present (nothing dropped)
    n_terms = len(FACTORS) + len(list(itertools.combinations(FACTORS, 2))) + 1  # +_residual
    assert len(eta.index) == n_terms
    for t in TARGETS:
        # summing to 1.0 is true by construction (_residual = 1 - sum), so it is NOT the
        # real check. The real check: the FULL orthogonal decomposition (main+2-way+3-way+
        # 4-way) reconstructs SS_total exactly, and the reported _residual equals the true
        # 3-way+4-way SS — i.e. no lower-order term was silently reabsorbed into _residual.
        assert eta[t].sum() == pytest.approx(1.0, abs=1e-9)
        assert np.isfinite(eta[t].values).all()
        ss_tot, ss = _all_order_ss(f, t, FACTORS)
        assert sum(ss.values()) == pytest.approx(ss_tot, abs=1e-9 * max(ss_tot, 1.0))
        higher = sum(v for S, v in ss.items() if len(S) >= 3)
        residual_ss = eta.loc["_residual", t] * ss_tot
        assert residual_ss == pytest.approx(higher, abs=1e-9 * max(ss_tot, 1.0))


def test_prior_dominance_conditional_on_mixture():
    """Both the with-mixture (3-level) and defaults-only ({equal,controls}) prior
    eta-squared are computed and finite for b0/b1/b2 — and they differ, proving the
    prior's η² share is *level-dependent*: it is carried mostly by the data-driven
    mixture level (the biologically-correct low base rate), which sits far from the two
    naive defaults in log-odds (no presupposed collapse direction)."""
    f = _build_toy_factorial(["gaussian", "kde"], ["equal", "controls", "mixture"],
                             [0.05, 0.10, 0.20])
    eta_with = eta2_decomposition(f, ["b0", "b1", "b2"], FACTORS)
    eta_drop = eta2_decomposition(f[f.posterior_prior.isin(["equal", "controls"])],
                                  ["b0", "b1", "b2"], FACTORS)
    for t in ["b0", "b1", "b2"]:
        pw = eta_with.loc["posterior_prior", t]
        pd_ = eta_drop.loc["posterior_prior", t]
        assert np.isfinite(pw) and 0.0 <= pw <= 1.0
        assert np.isfinite(pd_) and 0.0 <= pd_ <= 1.0
    # the two decompositions are not identical: removing a level changes the η².
    assert eta_with.loc["posterior_prior", "b0"] != pytest.approx(
        eta_drop.loc["posterior_prior", "b0"], abs=1e-6)
    # directional AND level-dependent: because η² scales with how far apart the levels sit,
    # keeping the data-driven mixture level (far from 0.5 in log-odds) gives the prior a
    # larger b0 share than the two near-redundant defaults alone. On the balanced toy, equal
    # and controls give the same pi_E (0.5) so dropping mixture collapses the prior's b0
    # variance toward 0 — mirroring the real-data 96% -> 55% fall. This is level-dependence,
    # NOT evidence the mixture level is an artifact (it is the biologically-correct base rate).
    assert eta_with.loc["posterior_prior", "b0"] > eta_drop.loc["posterior_prior", "b0"]


def test_tail_rank_stable_across_grid():
    """Band's η² keeps ``posterior_tail`` as its #1 driver at every tail-grid density
    from 2 up to 6 levels (two of them outside the canonical [0.05, 0.20]). Pins the
    'tail dominates band width' claim to an actually-stable rank."""
    tails = [0.05, 0.10, 0.15, 0.20, 0.25, 0.30]
    f = _build_toy_factorial(["gaussian", "kde"], ["equal"], tails)
    grids = [["0.05", "0.20"],
             ["0.05", "0.10", "0.20"],
             ["0.05", "0.10", "0.15", "0.20"],
             ["0.05", "0.10", "0.15", "0.20", "0.25"],
             ["0.05", "0.10", "0.15", "0.20", "0.25", "0.30"]]
    ranks = []
    for gl in grids:
        sub = f[f.posterior_tail.isin(gl)]
        eta = eta2_decomposition(sub, ["band"], FACTORS)["band"]
        order = eta.loc[FACTORS].sort_values(ascending=False)
        ranks.append(order.index[0])
    assert all(r == "posterior_tail" for r in ranks), f"tail not #1 at every density: {ranks}"


# --------------------------------------------------------------------------- data-guarded
def _load_real():
    """Load the DepMap 25Q3 matrix + control sets exactly as the notebook does.
    Returns None if the config or any raw file is missing (test then skips)."""
    try:
        from shared_utils.python.config_loader import load_config
    except Exception:
        return None
    try:
        root = Path(__file__).resolve().parents[3]
        cfg = load_config()
        raw = root / cfg["DIRECTORIES"]["DATA_RAW_DEPMAP25Q3"]
        files = cfg["DATASETS"]["DEPMAP25Q3"]["FILES"]
        needed = ["CRISPR_GENE_EFFECT", "MODEL", "GENE_METADATA",
                  "COMMON_ESSENTIAL_CONTROLS", "NONESSENTIAL_CONTROLS"]
        if not all((raw / files[k]).exists() for k in needed):
            return None
        eff = pd.read_csv(raw / files["CRISPR_GENE_EFFECT"], index_col=0)
        eff.columns = [c.split()[0] for c in eff.columns]
        na = eff.isna().sum(axis=0)
        eff = eff[na[na <= 300].index].astype("float32")
        mdf = pd.read_csv(raw / files["MODEL"])
        gdf = pd.read_csv(raw / files["GENE_METADATA"], low_memory=False)
        cc = pd.read_csv(raw / files["COMMON_ESSENTIAL_CONTROLS"])
        nc = pd.read_csv(raw / files["NONESSENTIAL_CONTROLS"])
        eg = sorted(set(resolve_control_symbols(cc, gdf)) & set(eff.columns))
        ng = sorted(set(resolve_control_symbols(nc, gdf)) & set(eff.columns))
        allc = sorted(eff.index)
        mye = sorted(set(mdf[(mdf.OncotreeLineage == "Myeloid") &
                            (mdf.OncotreePrimaryDisease != "Non-Cancerous")]["ModelID"]) & set(eff.index))
        return eff, eg, ng, {"All cell lines": allc, "Myeloid": mye}
    except Exception:
        return None


def _prop_subsample(dn, de, total=100_000, seed_n=2, seed_e=1):
    nn, ne = len(dn), len(de)
    if nn + ne <= total:
        return dn, de
    frac = total / (nn + ne)
    kn, ke = int(round(nn * frac)), int(round(ne * frac))
    dn_s = np.random.default_rng(seed_n).choice(dn, kn, replace=False) if kn < nn else dn
    de_s = np.random.default_rng(seed_e).choice(de, ke, replace=False) if ke < ne else de
    return dn_s, de_s


def test_real_factorial_guarded():
    """On the real DepMap matrix (skipped if data/raw is absent): a reduced
    gaussian+kde canonical factorial reproduces the section-4 conclusions — the
    η² partition is exact, ``prior`` tops ``b0``, ``tail`` tops the band, the
    ordering holds, and ``n_Myeloid < n_All``. Fast (~1 min): only the cheap
    families, on the ratio-preserving 100k control subsample."""
    loaded = _load_real()
    if loaded is None:
        pytest.skip("DepMap 25Q3 raw data not available")
    eff, eg, ng, cohorts = loaded
    rows, cohort_n = [], {}
    for name, cl in cohorts.items():
        vc = sorted(set(cl) & set(eff.index))
        ec = sorted(set(eg) & set(eff.columns))
        nnc = sorted(set(ng) & set(eff.columns))
        de = eff.loc[vc, ec].values.flatten(); de = de[~np.isnan(de)].astype(float)
        dn = eff.loc[vc, nnc].values.flatten(); dn = dn[~np.isnan(dn)].astype(float)
        popu = eff.loc[vc].values.flatten(); popu = popu[~np.isnan(popu)].astype(float)
        cohort_n[name] = len(vc)
        dn_s, de_s = _prop_subsample(dn, de)
        for model in ["gaussian", "kde"]:
            for prior in ["equal", "controls", "mixture"]:
                for tail in [0.05, 0.10, 0.20]:
                    b0, b1, b2 = calculate_boundaries(
                        dn_s, de_s, method="posterior", posterior_model=model,
                        posterior_prior=prior, posterior_tail=tail, population=popu)
                    rows.append(dict(Cohort=name, posterior_model=model, posterior_prior=prior,
                                     posterior_tail=f"{tail:.2f}", b0=b0, b1=b1, b2=b2, band=b1 - b2))
    df = pd.DataFrame(rows)
    assert cohort_n["Myeloid"] < cohort_n["All cell lines"]
    assert ((df.b2 < df.b0) & (df.b0 < df.b1)).all(), "ordering b2<b0<b1 violated on real data"
    eta = eta2_decomposition(df, TARGETS, FACTORS)
    for t in TARGETS:
        assert eta[t].sum() == pytest.approx(1.0, abs=1e-9)
    main = eta.loc[FACTORS]
    assert main["b0"].idxmax() == "posterior_prior", "prior is not the top driver of b0"
    assert main["band"].idxmax() == "posterior_tail", "tail is not the top driver of band width"
