"""Tests for the ssGSEA2.0 R-oracle I/O helpers (no R required).

The actual CLI run needs R + cmapR and is exercised by
``apps/DepMapOmicsSSGSEA/scripts/compare_normalization.py``; here we test the
GCT/GMT writers and the scores-GCT parser, which are pure Python.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from shared_utils.python import ssgsea_r_oracle as RO


def test_write_gct_roundtrip(tmp_path):
    expr = pd.DataFrame(
        [[1.5, 2.0], [3.25, 4.0], [0.0, -1.0]],
        index=["GENE_A", "GENE_B", "GENE_C"], columns=["S1", "S2"])
    gct = RO.write_gct(expr, tmp_path / "x.gct")
    lines = gct.read_text().splitlines()
    assert lines[0] == "#1.2"
    assert lines[1] == "3\t2"
    assert lines[2].split("\t") == ["Name", "Description", "S1", "S2"]
    assert lines[3].startswith("GENE_A\tna\t")
    assert len(lines) == 3 + 3


def test_write_gmt(tmp_path):
    gmt = RO.write_gmt({"SET1": ["A", "B", "C"], "SET2": ["D"]}, tmp_path / "s.gmt")
    rows = [ln.split("\t") for ln in gmt.read_text().splitlines()]
    assert rows[0][0] == "SET1" and rows[0][2:] == ["A", "B", "C"]
    assert rows[1][0] == "SET2" and rows[1][2:] == ["D"]


def test_read_scores_gct_v13(tmp_path):
    """Parse a v1.3 scores GCT (id col + 1 row-meta col + sample cols)."""
    p = tmp_path / "oracle-scores.gct"
    p.write_text(
        "#1.3\n"
        "2\t2\t1\t0\n"
        "id\tdesc\tS1\tS2\n"
        "GO_SET_A\tsomething\t0.11\t0.22\n"
        "GO_SET_B\tother\t-0.30\tNA\n")
    df = RO.read_scores_gct(p)
    assert list(df.index) == ["GO_SET_A", "GO_SET_B"]
    assert list(df.columns) == ["S1", "S2"]
    assert df.loc["GO_SET_A", "S2"] == 0.22
    assert np.isnan(df.loc["GO_SET_B", "S2"])


def test_oracle_available_without_rscript(monkeypatch):
    monkeypatch.setattr(RO.shutil, "which", lambda name: None)
    ok, msg = RO.oracle_available()
    assert ok is False and "Rscript" in msg
