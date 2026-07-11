"""Tests for roe_cell_proportion_L1_L2_L3_20260609 core functions.

Tests cover: roe_to_symbol, build_contingency, compute_roe.
Uses synthetic DataFrames — no external data dependencies.
"""

import numpy as np
import pandas as pd
import pytest
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent.parent))
from roe_cell_proportion_L1_L2_L3_20260609 import (
    roe_to_symbol,
    build_contingency,
    compute_roe,
    TISSUE_ORDER,
)


# ── roe_to_symbol ──────────────────────────────────────────────────────────────

def test_roe_to_symbol_strong_enrichment():
    """Ro/e >= 2.0 → '+++' """
    assert roe_to_symbol(2.0) == "+++"
    assert roe_to_symbol(5.0) == "+++"
    assert roe_to_symbol(100.0) == "+++"


def test_roe_to_symbol_moderate_enrichment():
    """1.2 <= Ro/e < 2.0 → '+' """
    assert roe_to_symbol(1.2) == "+"
    assert roe_to_symbol(1.5) == "+"
    assert roe_to_symbol(1.99) == "+"


def test_roe_to_symbol_near_expected():
    """0.8 < Ro/e < 1.2 → '+/-' """
    assert roe_to_symbol(1.0) == "+/-"
    assert roe_to_symbol(1.19) == "+/-"
    assert roe_to_symbol(0.81) == "+/-"


def test_roe_to_symbol_moderate_depletion():
    """0.5 <= Ro/e <= 0.8 → '-' """
    assert roe_to_symbol(0.5) == "-"
    assert roe_to_symbol(0.6) == "-"
    assert roe_to_symbol(0.8) == "-"


def test_roe_to_symbol_strong_depletion():
    """Ro/e < 0.5 → '---' """
    assert roe_to_symbol(0.49) == "---"
    assert roe_to_symbol(0.1) == "---"
    assert roe_to_symbol(0.0) == "---"


def test_roe_to_symbol_non_finite():
    """NaN and inf map to '-' (fallback)."""
    assert roe_to_symbol(float("nan")) == "-"
    assert roe_to_symbol(float("inf")) == "-"


# ── build_contingency ──────────────────────────────────────────────────────────

def test_build_contingency_basic():
    """Build contingency table from long-format data."""
    df = pd.DataFrame({
        "cell_type": ["Basal", "Basal", "Ciliated", "Ciliated", "Ciliated"],
        "tissue": ["nose", "sinus", "nose", "sinus", "lung parenchyma"],
        "n_cells": [100, 50, 30, 40, 60],
        "level": ["L2"] * 5,
    })
    ct = build_contingency(df)
    assert ct.shape == (2, 4)  # 2 cell types × 4 tissues
    assert list(ct.columns) == TISSUE_ORDER
    assert ct.loc["Basal", "nose"] == 100
    assert ct.loc["Basal", "lung parenchyma"] == 0  # not present → zero
    assert ct.loc["Ciliated", "lung parenchyma"] == 60


def test_build_contingency_missing_tissues():
    """Missing tissues get filled with 0."""
    df = pd.DataFrame({
        "cell_type": ["X"],
        "tissue": ["nose"],
        "n_cells": [10],
        "level": ["L1"],
    })
    ct = build_contingency(df)
    assert ct.shape == (1, 4)  # all 4 tissue columns present
    assert ct.loc["X", "nose"] == 10
    assert ct.loc["X", "sinus"] == 0


def test_build_contingency_all_zero_row_removed():
    """A cell type with zero cells in ALL tissues is dropped."""
    df = pd.DataFrame({
        "cell_type": ["Ghost", "Basal"],
        "tissue": ["nose", "nose"],
        "n_cells": [0, 50],
        "level": ["L2"] * 2,
    })
    ct = build_contingency(df)
    assert "Ghost" not in ct.index
    assert "Basal" in ct.index


# ── compute_roe ────────────────────────────────────────────────────────────────

def test_compute_roe_uniform_distribution():
    """With equal cells in all tissues, Ro/e ≈ 1 for all entries."""
    observed = pd.DataFrame(
        [[25, 25, 25, 25], [25, 25, 25, 25]],
        index=["TypeA", "TypeB"],
        columns=TISSUE_ORDER,
    )
    result = compute_roe(observed)
    roe = result["roe"]
    # All Ro/e values should be exactly 1.0 (or very close)
    np.testing.assert_allclose(roe.values, 1.0, atol=1e-10)


def test_compute_roe_enrichment():
    """A cell type concentrated in one tissue should have Ro/e > 1 there."""
    observed = pd.DataFrame(
        [[0, 0, 0, 100], [25, 25, 25, 25]],
        index=["LungOnly", "Uniform"],
        columns=TISSUE_ORDER,
    )
    result = compute_roe(observed)
    roe = result["roe"]
    # LungOnly in lung parenchyma should be enriched (Ro/e = 100/62.5 = 1.6)
    assert roe.loc["LungOnly", "lung parenchyma"] > 1.5
    # LungOnly elsewhere should be depleted (observed=0)
    for t in ["nose", "sinus", "respiratory airway"]:
        assert roe.loc["LungOnly", t] == 0.0


def test_compute_roe_output_structure():
    """Verify all expected keys and shapes in compute_roe output."""
    observed = pd.DataFrame(
        [[100, 50, 30, 20]],
        index=["Basal"],
        columns=TISSUE_ORDER,
    )
    result = compute_roe(observed)

    assert "observed" in result
    assert "expected" in result
    assert "fraction" in result
    assert "row_fraction" in result
    assert "roe" in result
    assert "symbol" in result
    assert "summary" in result
    assert "chi_contribution" in result
    assert "grand_total" in result

    assert result["grand_total"] == 200
    assert result["observed"].shape == (1, 4)
    assert result["expected"].shape == (1, 4)
    assert len(result["summary"]) == 1
    assert result["summary"]["total_cells"].iloc[0] == 200


def test_compute_roe_summary_fields():
    """Summary table has expected columns."""
    observed = pd.DataFrame(
        [[10, 90], [50, 50]],
        index=["NoseDominant", "Uniform"],
        columns=["nose", "lung parenchyma"],
    )
    result = compute_roe(observed)
    s = result["summary"]

    assert "dominant_tissue" in s.columns
    assert "max_roe" in s.columns
    assert "min_roe" in s.columns
    assert s.loc[0, "dominant_tissue"] == "lung parenchyma"
    assert s.loc[1, "dominant_tissue"] == "nose"  # ties break to first col...
    # Actually with 50/50 split, idxmax returns first, which is nose
    # Both types have max roe > 0
    assert s["max_roe"].iloc[0] > 1.0  # NoseDominant concentrated in lung


def test_compute_roe_symbol_mapping():
    """Verify symbol mapping correctly classifies Ro/e values."""
    observed = pd.DataFrame(
        [[100, 0], [0, 100], [50, 50]],
        index=["OnlyNose", "OnlyLung", "Uniform"],
        columns=["nose", "lung parenchyma"],
    )
    result = compute_roe(observed)
    symbols = result["symbol"]

    # OnlyNose in nose: 100/(100*100/200) = 2.0 → "+++"
    assert symbols.loc["OnlyNose", "nose"] == "+++"
    # OnlyNose in lung: 0 → "---"
    assert symbols.loc["OnlyNose", "lung parenchyma"] == "---"
    # Uniform: 1.0 → "+/-"
    assert symbols.loc["Uniform", "nose"] == "+/-"
    assert symbols.loc["Uniform", "lung parenchyma"] == "+/-"


def test_compute_roe_fraction_sums_to_one():
    """Row fractions (within cell type across tissues) should sum to 1."""
    observed = pd.DataFrame(
        [[30, 50, 10, 10]],
        index=["Basal"],
        columns=TISSUE_ORDER,
    )
    result = compute_roe(observed)
    row_frac = result["row_fraction"]
    assert abs(row_frac.sum(axis=1).iloc[0] - 1.0) < 1e-10
