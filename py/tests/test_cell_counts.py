"""Tests for compute_tissue_proportions from cross_lineage_cell_counts_20260608."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))
from cross_lineage_cell_counts_20260608 import compute_tissue_proportions


# ── compute_tissue_proportions ──────────────────────────────────────────────────

def make_fixture_df():
    """Create a minimal cell-counts dataframe mimicking the real pipeline output."""
    return pd.DataFrame({
        "lineage": ["B_cell", "B_cell", "B_cell", "B_cell",
                    "Epithelial", "Epithelial"],
        "level":   ["L2", "L2", "L2", "L2",
                    "L2", "L2"],
        "cell_type": ["Naive_B", "Naive_B", "Memory_B", "Memory_B",
                      "Basal", "Basal"],
        "tissue":   ["nose", "lung parenchyma", "nose", "lung parenchyma",
                     "nose", "sinus"],
        "n_cells":  [100, 50, 80, 120, 200, 100],
    })


def test_compute_tissue_proportions_structure():
    """Output has expected columns."""
    df = make_fixture_df()
    props = compute_tissue_proportions(df)

    expected_cols = ["lineage", "level", "cell_type", "tissue",
                     "n_cells", "total_cells", "frac_of_celltype"]
    for col in expected_cols:
        assert col in props.columns


def test_compute_tissue_proportions_row_count():
    """Number of output rows equals number of input rows."""
    df = make_fixture_df()
    props = compute_tissue_proportions(df)
    assert len(props) == len(df)


def test_compute_tissue_proportions_fractions_sum_to_one():
    """For each cell type, fractions across tissues should sum to 1."""
    df = make_fixture_df()
    props = compute_tissue_proportions(df)

    for (lin, lvl, ct), group in props.groupby(["lineage", "level", "cell_type"]):
        total_frac = group["frac_of_celltype"].sum()
        assert abs(total_frac - 1.0) < 1e-10, f"{ct}: fractions sum to {total_frac}"


def test_compute_tissue_proportions_total_cells_correct():
    """total_cells should be the sum of n_cells across all tissues for that cell type."""
    df = make_fixture_df()
    props = compute_tissue_proportions(df)

    naive_b = props[props["cell_type"] == "Naive_B"]
    assert naive_b["total_cells"].iloc[0] == 150  # 100+50
    mem_b = props[props["cell_type"] == "Memory_B"]
    assert mem_b["total_cells"].iloc[0] == 200  # 80+120


def test_compute_tissue_proportions_single_cell_type():
    """Single-row input should produce fraction=1.0."""
    df = pd.DataFrame({
        "lineage": ["X"], "level": ["L1"], "cell_type": ["Only"],
        "tissue": ["nose"], "n_cells": [42],
    })
    props = compute_tissue_proportions(df)
    assert len(props) == 1
    assert props["frac_of_celltype"].iloc[0] == 1.0
    assert props["total_cells"].iloc[0] == 42


def test_compute_tissue_proportions_zero_cells():
    """Zero-total cell type should have fraction=0 (division guard)."""
    df = pd.DataFrame({
        "lineage": ["X"], "level": ["L1"], "cell_type": ["Ghost"],
        "tissue": ["nose"], "n_cells": [0],
    })
    props = compute_tissue_proportions(df)
    assert props["frac_of_celltype"].iloc[0] == 0.0
    assert props["total_cells"].iloc[0] == 0


def test_compute_tissue_proportions_multiple_levels():
    """Should handle L1/L2/L3 mixed levels."""
    df = pd.DataFrame({
        "lineage": ["TNK", "TNK"],
        "level":   ["L1", "L2"],
        "cell_type": ["TNK", "CD8_T"],
        "tissue":   ["nose", "lung parenchyma"],
        "n_cells":  [500, 200],
    })
    props = compute_tissue_proportions(df)
    assert len(props) == 2
    assert props[props["level"] == "L1"]["total_cells"].iloc[0] == 500
    assert props[props["level"] == "L2"]["total_cells"].iloc[0] == 200
