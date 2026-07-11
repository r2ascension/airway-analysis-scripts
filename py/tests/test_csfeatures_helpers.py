"""Tests for helper functions used across CSFeatures analysis scripts.

Covers: is_blacklisted_gene (from csfeatures_tissue_stratified_20260609_v2),
        match_ct_name (from csfeatures_cross_analysis_20260609).
"""

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).parent.parent))

# ── is_blacklisted_gene ─────────────────────────────────────────────────────────

from csfeatures_tissue_stratified_20260609_v2 import is_blacklisted_gene


def test_blacklisted_mt_genes():
    """Mitochondrial genes should be blacklisted."""
    assert is_blacklisted_gene("MT-CO1")
    assert is_blacklisted_gene("MT-ND1")
    assert is_blacklisted_gene("MT-RNR1")
    assert is_blacklisted_gene("MTRNR2L1")


def test_blacklisted_ribosomal_genes():
    """Ribosomal protein genes should be blacklisted."""
    assert is_blacklisted_gene("RPS3")
    assert is_blacklisted_gene("RPL5")
    assert is_blacklisted_gene("MRPS12")
    assert is_blacklisted_gene("MRPL15")


def test_blacklisted_ensembl_ids():
    """ENSEMBL IDs should be blacklisted."""
    assert is_blacklisted_gene("ENSG00000123456")


def test_blacklisted_unannotated():
    """Unannotated prefixes should be blacklisted."""
    assert is_blacklisted_gene("AC123456.1")
    assert is_blacklisted_gene("AL654321.2")
    assert is_blacklisted_gene("RP11-123A4.5")
    assert is_blacklisted_gene("CTD-1234B5.6")
    assert is_blacklisted_gene("CTB-789C1.2")
    assert is_blacklisted_gene("LINC01234")


def test_blacklisted_mt_atp_co():
    """MT-ATP and MT-CO genes should be blacklisted."""
    assert is_blacklisted_gene("MTATP6")
    assert is_blacklisted_gene("MTCO3")
    assert is_blacklisted_gene("MTCYB")


def test_valid_genes_not_blacklisted():
    """Real gene symbols should NOT be blacklisted."""
    assert not is_blacklisted_gene("KRT5")
    assert not is_blacklisted_gene("CD3D")
    assert not is_blacklisted_gene("PECAM1")
    assert not is_blacklisted_gene("TP53")
    assert not is_blacklisted_gene("IL6")
    assert not is_blacklisted_gene("FOXP3")


def test_blacklisted_case_insensitive():
    """Blacklist check should be case-insensitive."""
    assert is_blacklisted_gene("mt-co1")  # lowercase
    assert is_blacklisted_gene("Rps3")    # mixed case
    assert is_blacklisted_gene("Mt-Atp6")  # mixed case


def test_blacklisted_edge_cases():
    """Edge cases — empty string, single char."""
    assert not is_blacklisted_gene("")
    assert not is_blacklisted_gene("A")


# ── match_ct_name ───────────────────────────────────────────────────────────────

from csfeatures_cross_analysis_20260609 import match_ct_name


def test_match_ct_name_exact():
    """Exact name matches should return the matched name."""
    ct_list = ["B_cell", "T_NK", "Myeloid"]
    assert match_ct_name("B_cell", ct_list) == "B_cell"
    assert match_ct_name("T_NK", ct_list) == "T_NK"


def test_match_ct_name_case_insensitive():
    """Matching should be case-insensitive via str.lower()."""
    ct_list = ["Basal_Cells", "Ciliated"]
    assert match_ct_name("basal_cells", ct_list) == "Basal_Cells"
    assert match_ct_name("CILIATED", ct_list) == "Ciliated"


def test_match_ct_name_underscore_space():
    """Underscores and spaces should be interchangeable."""
    ct_list = ["Basal Cells", "CD8 T cells"]
    assert match_ct_name("Basal_Cells", ct_list) == "Basal Cells"
    assert match_ct_name("CD8_T_cells", ct_list) == "CD8 T cells"


def test_match_ct_name_substring_fallback():
    """When exact match fails, substring matching should work."""
    ct_list = ["GC_B_Light_Zone_Centrocyte", "Plasma_IgA"]
    assert match_ct_name("GC B Light Zone", ct_list) == "GC_B_Light_Zone_Centrocyte"
    assert match_ct_name("Plasma", ct_list) == "Plasma_IgA"


def test_match_ct_name_no_match():
    """When no match at all, return None."""
    ct_list = ["Basal", "Ciliated", "Secretory"]
    assert match_ct_name("XYZ_Macrophage", ct_list) is None


def test_match_ct_name_empty_list():
    """Empty list should return None."""
    assert match_ct_name("Anything", []) is None
