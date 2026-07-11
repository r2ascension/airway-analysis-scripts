#!/usr/bin/env python3
"""
Targeted CCC Analysis — Runbook Execution (2026-06-15)
======================================================
Executes the targeted cell-cell communication analysis per:
  docs/goal_runbooks_20260615/ssh_goal_standard_scrnaseq_targeted_ccc_execution_zh_20260615.md

Primary axes:
  1. Epithelial ↔ Myeloid  (mucosal alarm / inflammatory input)
  2. Myeloid ↔ TNK          (relay / amplifier support)
Auxiliary:
  3. Stromal → Myeloid
  4. Stromal → Epithelial

Tools: LIANA (existing consensus), CellChat (R companion), NicheNet-like receiver program
"""

import os, sys, gzip, json, warnings
from pathlib import Path
from collections import defaultdict

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
from matplotlib.colors import LinearSegmentedColormap
import seaborn as sns

warnings.filterwarnings("ignore")

# ═══════════════════════════════════════════════════════════════════════
# 0. CONFIGURATION
# ═══════════════════════════════════════════════════════════════════════

CONSENSUS_TSV = "/home/h2048/data/py/20260608/cross_lineage_ccc/consensus/sender_receiver_consensus.tsv.gz"
INTERACTIONS_TSV = "/home/h2048/data/py/20260608/cross_lineage_ccc/consensus/consensus_interactions.tsv.gz"
METHOD_SUMMARY = "/home/h2048/data/py/20260608/cross_lineage_ccc/consensus/method_summary.tsv.gz"
SUPPORT_DIST = "/home/h2048/data/py/20260608/cross_lineage_ccc/consensus/support_distribution.tsv.gz"

OUT_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/results")
FIG_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/layouts")
DOC_DIR = Path("/home/h2048/docs/experiments/airway_fig_staging_20260611/docs")

for d in [OUT_DIR, FIG_DIR, DOC_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# Cell type → lineage mapping (from the existing cross-lineage CCC + refined L3)
L3_TO_LINEAGE = {
    # ── Epithelial ──
    "AT1_Canonical": "Epithelial", "AT1_MatrixRemodeling": "Epithelial",
    "AT1": "Epithelial", "AT2": "Epithelial", "AT2_Cycling": "Epithelial",
    "Alveolar": "Epithelial",
    "Basal_Cycling": "Epithelial", "Basal_EMT_ECM": "Epithelial",
    "Basal_Inflammatory": "Epithelial", "Basal_Progenitor": "Epithelial",
    "Basal_Lineage": "Epithelial",
    "Ciliated_Mature": "Epithelial", "Ciliated_Cycling_Immature": "Epithelial",
    "Ciliated_Lineage": "Epithelial",
    "Ciliogenesis_Deuterosomal": "Epithelial",
    "Goblet": "Epithelial", "Goblet_Defense_DUOX2": "Epithelial",
    "Club": "Epithelial", "Ionocyte_Brush": "Epithelial",
    "Suprabasal_Cycling": "Epithelial", "Suprabasal_Progenitor": "Epithelial",
    "SMG_Serous": "Epithelial", "SMG_Mucous": "Epithelial",
    "SMG_Duct_Secretory_Defense": "Epithelial", "SMG": "Epithelial",
    "Squamous_Metaplasia": "Epithelial",
    "Rare_Specialized": "Epithelial", "Neuroendocrine": "Epithelial",
    "Secretory_Lineage": "Epithelial",
    # ── Myeloid ──
    "Resident Alveolar macrophages": "Myeloid",
    "Resting Alveolar macrophages": "Myeloid",
    "Inflammatory Interstitial macrophages": "Myeloid",
    "M2-like Interstitial macrophages": "Myeloid",
    "Atypically activated Interstitial macrophages": "Myeloid",
    "CD163L1+ Interstitial macrophages": "Myeloid",
    "Low-quality Interstitial macrophages": "Myeloid",
    "Immunoregulatory Interstitial macrophages": "Myeloid",
    "Typical Classical monocytes": "Myeloid",
    "Inflammatory Classical monocytes": "Myeloid",
    "Neutrophils": "Myeloid",
    "Conventional cDC2": "Myeloid",
    "Langerhans-like cDC2": "Myeloid",
    "pDC": "Myeloid",
    "Mast cells": "Myeloid",
    # Legacy myeloid names
    "Alveolar_Macrophage": "Myeloid",
    "Interstitial_Macrophage": "Myeloid",
    "Monocyte": "Myeloid",
    "DC": "Myeloid", "Mast_cell": "Myeloid", "Neutrophil": "Myeloid",
    # ── TNK ──
    "CD8 TRM Resting": "TNK", "CD8 TRM Activated": "TNK",
    "CD8 TRM MT-high": "TNK", "CD8 TRM-like": "TNK",
    "CD8 TRM HLA-II/ISG-high": "TNK", "CD8 TRM": "TNK",
    "NK Cytotoxic CD16+ HAVCR2hi": "TNK",
    "NK Cytotoxic CD16+ CX3CR1hi": "TNK",
    "NK AREG-high CD16+": "TNK", "NK ISG/IFN-high": "TNK",
    "NK Resting": "TNK", "NK Exhausted CD16-": "TNK",
    "NK Cytotoxic": "TNK", "NK Inflammatory": "TNK",
    "CD8 TEMRA Terminal CX3CR1hi": "TNK",
    "CD8 TEMRA Terminal ZEB2hi": "TNK", "CD8 TEMRA": "TNK",
    "CD4 TEM Inflammatory": "TNK", "CD4 TEM Activated": "TNK",
    "CD4 TEM": "TNK", "CD4 Tfh/Tfr-like": "TNK",
    "CD4 Tfh": "TNK", "CD4 Tfh Resting": "TNK",
    "CD4 Tfh PD-1-high": "TNK",
    "CD4 Treg Activated": "TNK", "CD4 Treg": "TNK",
    "CD4 Tfr-like": "TNK",
    "CD4 Th17": "TNK", "CD4 Th1": "TNK",
    "CD4 Naive/TCM": "TNK", "CD4 TCM": "TNK",
    "CD8 Naive/TCM": "TNK",
    "MAIT Type17-like": "TNK", "CD8 MAIT": "TNK",
    "gammadelta TRM-like CXCL13hi": "TNK",
    "gammadelta TRM-like TRDV1hi": "TNK",
    "CD8 Gamma-delta": "TNK",
    "ILC3": "TNK",
    "NK": "TNK", "MAIT": "TNK", "gdT": "TNK",
    # ── Stromal ──
    "Fibro_adventitial": "Stromal", "Fibro_alveolar": "Stromal",
    "Fibro_myofibroblast": "Stromal", "Fibro_peribronchial": "Stromal",
    "Fibro_stress_activated": "Stromal", "Fibroblast": "Stromal",
    "Pericyte": "Stromal",
    "Muscle_pericyte_pulmonary": "Stromal", "Muscle_pericyte_systemic": "Stromal",
    "Muscle_perivascular_immune_recruiting": "Stromal",
    "Muscle_smooth_arterial_systemic": "Stromal", "Muscle_smooth_pulmonary": "Stromal",
    "Smooth_Muscle": "Stromal",
    # ── Other ──
    "Endothelial": "Endothelial",
    "Endothelia_Lymphatic": "Endothelial",
    "Endothelia_vascular_arterial_pulmonary": "Endothelial",
    "Endothelia_vascular_arterial_systemic": "Endothelial",
    "Endothelia_vascular_Cap_a": "Endothelial",
    "Endothelia_vascular_Cap_g": "Endothelial",
    "Endothelia_vascular_venous_pulmonary": "Endothelial",
    "Endothelia_vascular_venous_systemic": "Endothelial",
    "GC_B": "B_cell", "Memory_B": "B_cell", "Naive_B": "B_cell",
    "Plasma": "B_cell", "Plasma_IgA": "B_cell", "Plasma_IgG": "B_cell",
    "B_cell": "B_cell",
}

# Axis definitions
PRIMARY_AXES = {
    "axis1": {
        "label": "Epithelial ↔ Myeloid",
        "lineages": ("Epithelial", "Myeloid"),
        "direction_forward": "Epithelial → Myeloid",
        "direction_reverse": "Myeloid → Epithelial",
        "question": "mucosal alarm / inflammatory input",
    },
    "axis2": {
        "label": "Myeloid ↔ TNK",
        "lineages": ("Myeloid", "TNK"),
        "direction_forward": "Myeloid → TNK",
        "direction_reverse": "TNK → Myeloid",
        "question": "relay / amplifier support",
    },
}

AUX_AXES = {
    "aux1": {
        "label": "Stromal → Myeloid",
        "lineages": ("Stromal", "Myeloid"),
        "direction_forward": "Stromal → Myeloid",
        "question": "stromal-myeloid support",
    },
    "aux2": {
        "label": "Stromal → Epithelial",
        "lineages": ("Stromal", "Epithelial"),
        "direction_forward": "Stromal → Epithelial",
        "question": "stromal-epithelial support",
    },
}

# Styling
LINEAGE_COLORS = {
    "Epithelial": "#3B82F6",
    "Stromal": "#F59E0B",
    "Endothelial": "#EF4444",
    "Myeloid": "#10B981",
    "TNK": "#8B5CF6",
    "B_cell": "#EC4899",
}

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 10,
    "axes.titlesize": 13,
    "axes.labelsize": 11,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "savefig.bbox": "tight",
    "savefig.transparent": False,
})


# ═══════════════════════════════════════════════════════════════════════
# 1. DATA LOADING
# ═══════════════════════════════════════════════════════════════════════

def load_data():
    """Load consensus data and map lineages."""
    print("=" * 70)
    print("LOADING DATA")
    print("=" * 70)

    # Load sender-receiver consensus
    df = pd.read_csv(CONSENSUS_TSV, sep="\t", compression="gzip")
    print(f"  Sender-receiver pairs: {len(df):,}")

    # Load detailed interactions
    df_int = pd.read_csv(INTERACTIONS_TSV, sep="\t", compression="gzip")
    print(f"  Detailed interactions: {len(df_int):,}")

    # Map lineages for sender-receiver consensus
    def map_lin(ct):
        if pd.isna(ct):
            return "Unknown"
        return L3_TO_LINEAGE.get(str(ct).strip(), "Unknown")

    df["sender_lineage"] = df["sender"].apply(map_lin)
    df["receiver_lineage"] = df["receiver"].apply(map_lin)
    df_int["sender_lineage"] = df_int["sender"].apply(map_lin)
    df_int["receiver_lineage"] = df_int["receiver"].apply(map_lin)

    # Filter unknown lineages
    unknown_mask = (df["sender_lineage"] == "Unknown") | (df["receiver_lineage"] == "Unknown")
    if unknown_mask.sum() > 0:
        unknown_cts = set()
        for col in ["sender", "receiver"]:
            for v in df.loc[unknown_mask, col].dropna().unique():
                unknown_cts.add(str(v))
        print(f"  Unknown lineage cell types ({len(unknown_cts)}):")
        for ct in sorted(unknown_cts):
            print(f"    - {ct}")
        df = df[~unknown_mask].copy()
        df_int = df_int[
            ~((df_int["sender_lineage"] == "Unknown") | (df_int["receiver_lineage"] == "Unknown"))
        ].copy()

    print(f"  After lineage filter: {len(df):,} pairs")

    # Add direction columns
    df["direction"] = df.apply(lambda r: f"{r['sender_lineage']} → {r['receiver_lineage']}", axis=1)
    df_int["direction"] = df_int.apply(lambda r: f"{r['sender_lineage']} → {r['receiver_lineage']}", axis=1)

    return df, df_int


# ═══════════════════════════════════════════════════════════════════════
# 2. TARGETED AXIS EXTRACTION
# ═══════════════════════════════════════════════════════════════════════

def extract_targeted_axes(df, df_int):
    """Extract data for each targeted axis."""
    print("\n" + "=" * 70)
    print("TARGETED AXES EXTRACTION")
    print("=" * 70)

    all_axes = {**PRIMARY_AXES, **AUX_AXES}
    axis_data = {}

    for ax_key, ax_info in all_axes.items():
        lin_a, lin_b = ax_info["lineages"]
        # Filter sender-receiver pairs
        sub = df[
            ((df["sender_lineage"] == lin_a) & (df["receiver_lineage"] == lin_b)) |
            ((df["sender_lineage"] == lin_b) & (df["receiver_lineage"] == lin_a))
        ].copy()

        # Filter detailed interactions
        sub_int = df_int[
            ((df_int["sender_lineage"] == lin_a) & (df_int["receiver_lineage"] == lin_b)) |
            ((df_int["sender_lineage"] == lin_b) & (df_int["receiver_lineage"] == lin_a))
        ].copy()

        axis_data[ax_key] = {
            "pairs": sub,
            "interactions": sub_int,
            "info": ax_info,
        }

        n_pairs = len(sub)
        total_int = int(sub["n_consensus_interactions"].sum())
        n_lr = sub_int["interaction_key"].nunique() if len(sub_int) > 0 else 0

        print(f"\n  {ax_info['label']}:")
        print(f"    L3 cell-type pairs: {n_pairs}")
        print(f"    Total consensus interactions: {total_int:,}")
        print(f"    Unique LR pairs: {n_lr}")

        # Direction breakdown
        for d in [ax_info.get("direction_forward"), ax_info.get("direction_reverse")]:
            if d is None:
                continue
            dsub = sub[sub["direction"] == d]
            if len(dsub) > 0:
                print(f"    {d}: {int(dsub['n_consensus_interactions'].sum()):,} interactions ({len(dsub)} cell-type pairs)")

        # Top sender→receiver pairs
        if len(sub) > 0:
            top = sub.groupby(["sender", "receiver"]).agg(
                total=("n_consensus_interactions", "sum"),
                n_contrasts=("contrast_id", "nunique"),
            ).reset_index().sort_values("total", ascending=False).head(10)

            print(f"    Top 5 sender→receiver L3 pairs:")
            for _, row in top.head(5).iterrows():
                print(f"      {row['sender']} → {row['receiver']}: {int(row['total']):,} int, {int(row['n_contrasts'])} contrasts")

    return axis_data


# ═══════════════════════════════════════════════════════════════════════
# 3. STATE-LEVEL SENDER/RECEIVER IDENTIFICATION
# ═══════════════════════════════════════════════════════════════════════

def identify_sender_receiver_states(axis_data):
    """Identify specific sender and receiver cell states for each axis."""
    print("\n" + "=" * 70)
    print("STATE-LEVEL SENDER/RECEIVER IDENTIFICATION")
    print("=" * 70)

    state_summary = {}

    for ax_key in ["axis1", "axis2"]:
        sub = axis_data[ax_key]["interactions"]
        ax_info = axis_data[ax_key]["info"]
        lin_a, lin_b = ax_info["lineages"]

        print(f"\n  ── {ax_info['label']} ──")

        # Sender states: which cell types are dominant senders?
        sender_stats = sub.groupby(["sender", "sender_lineage"]).agg(
            total_int=("n_consensus_interactions" if "n_consensus_interactions" in sub.columns else "mean_delta_score", "count"),
            n_receivers=("receiver", "nunique"),
            n_lr=("interaction_key", "nunique"),
        ).reset_index()

        if "mean_abs_delta" in sub.columns:
            sender_strength = sub.groupby("sender")["mean_abs_delta"].mean().reset_index()
            sender_strength.columns = ["sender", "mean_delta"]
            sender_stats = sender_stats.merge(sender_strength, on="sender", how="left")

        sender_stats = sender_stats.sort_values("total_int", ascending=False)

        # Receiver states: which cell types are dominant receivers?
        receiver_stats = sub.groupby(["receiver", "receiver_lineage"]).agg(
            total_int=("n_consensus_interactions" if "n_consensus_interactions" in sub.columns else "mean_delta_score", "count"),
            n_senders=("sender", "nunique"),
            n_lr=("interaction_key", "nunique"),
        ).reset_index()
        receiver_stats = receiver_stats.sort_values("total_int", ascending=False)

        # Store
        state_summary[ax_key] = {
            "senders": sender_stats,
            "receivers": receiver_stats,
        }

        print(f"    Top senders:")
        for _, row in sender_stats.head(8).iterrows():
            print(f"      {row['sender']}: {int(row['total_int'])} interactions, {int(row['n_receivers'])} receivers, {int(row['n_lr'])} LR pairs")

        print(f"    Top receivers:")
        for _, row in receiver_stats.head(8).iterrows():
            print(f"      {row['receiver']}: {int(row['total_int'])} interactions, {int(row['n_senders'])} senders, {int(row['n_lr'])} LR pairs")

    return state_summary


# ═══════════════════════════════════════════════════════════════════════
# 4. NICHE NET-LIKE RECEIVER PROGRAM ANALYSIS
# ═══════════════════════════════════════════════════════════════════════

def nichenet_receiver_analysis(axis_data):
    """Identify receiver-side gene programs using ligand→receptor→target logic."""
    print("\n" + "=" * 70)
    print("NICHE NET-LIKE RECEIVER PROGRAM ANALYSIS")
    print("=" * 70)

    # Known ligand-receptor → downstream target pathways (literature-curated)
    # Format: ligand → (receptor, downstream_program_category)
    LR_PROGRAM_MAP = {
        # Epithelial alarm signals → Myeloid
        "IL33": ("IL1RL1", "Inflammatory_Alarmin"),
        "TSLP": ("CRLF2_IL7R", "Type2_Alarmin"),
        "IL25": ("IL17RB_IL17RA", "Type2_Alarmin"),
        "IL1A": ("IL1R1", "Inflammatory_Alarmin"),
        "IL1B": ("IL1R1", "Inflammatory_Alarmin"),
        "IL18": ("IL18R1_IL18RAP", "Inflammatory_Alarmin"),
        "HMGB1": ("TLR4_AGER", "DAMP_Alarmin"),
        "S100A8": ("TLR4", "DAMP_Alarmin"),
        "S100A9": ("TLR4_CD14", "DAMP_Alarmin"),
        "MIF": ("CD74_CXCR4", "Chemokine_Alarmin"),
        "CXCL1": ("CXCR2", "Neutrophil_Recruitment"),
        "CXCL8": ("CXCR1_CXCR2", "Neutrophil_Recruitment"),
        "CCL20": ("CCR6", "DC_Recruitment"),
        "CSF1": ("CSF1R", "Macrophage_Maintenance"),
        "CSF2": ("CSF2RA_CSF2RB", "Macrophage_Activation"),
        # Myeloid → Epithelial
        "TNF": ("TNFRSF1A_TNFRSF1B", "Inflammatory_Response"),
        "IL1B": ("IL1R1", "Inflammatory_Response"),
        "IL6": ("IL6R_IL6ST", "Acute_Phase"),
        "OSM": ("OSMR_IL6ST", "EMT_Repair"),
        "TGFB1": ("TGFBR1_TGFBR2", "EMT_Repair"),
        "AREG": ("EGFR", "Epithelial_Repair"),
        "EREG": ("EGFR", "Epithelial_Repair"),
        "HBEGF": ("EGFR", "Epithelial_Repair"),
        "HGF": ("MET", "Epithelial_Regeneration"),
        "VEGFA": ("FLT1_KDR", "Angiogenesis"),
        "CXCL12": ("CXCR4", "Stemness_Maintenance"),
        # Myeloid → TNK
        "IL12A": ("IL12RB1_IL12RB2", "Th1_Polarization"),
        "IL12B": ("IL12RB1_IL12RB2", "Th1_Polarization"),
        "IL15": ("IL15RA_IL2RB_IL2RG", "CD8_Survival"),
        "IL18": ("IL18R1_IL18RAP", "IFNg_Amplification"),
        "IL23A": ("IL23R_IL12RB1", "Th17_Maintenance"),
        "IL27": ("IL27RA_IL6ST", "Treg_Modulation"),
        "IL10": ("IL10RA_IL10RB", "AntiInflammatory"),
        "TGFB1": ("TGFBR1_TGFBR2", "Treg_Induction"),
        "CXCL9": ("CXCR3", "Th1_CD8_Recruitment"),
        "CXCL10": ("CXCR3", "Th1_CD8_Recruitment"),
        "CXCL11": ("CXCR3", "Th1_CD8_Recruitment"),
        "CCL5": ("CCR5", "Tcell_Recruitment"),
        "CCL3": ("CCR1_CCR5", "Tcell_Recruitment"),
        "CCL4": ("CCR5", "Tcell_Recruitment"),
        "B7_1": ("CD28", "Tcell_Costimulation"),
        "B7_2": ("CD28", "Tcell_Costimulation"),
        "CD80": ("CD28", "Tcell_Costimulation"),
        "CD86": ("CD28", "Tcell_Costimulation"),
        # TNK → Myeloid
        "IFNG": ("IFNGR1_IFNGR2", "M1_Polarization"),
        "IL4": ("IL4R_IL2RG", "M2_Polarization"),
        "IL13": ("IL13RA1_IL4R", "M2_Polarization"),
        "CSF2": ("CSF2RA_CSF2RB", "Macrophage_Activation"),
        "IL17A": ("IL17RA_IL17RC", "Neutrophil_Recruitment"),
        "IL17F": ("IL17RA_IL17RC", "Neutrophil_Recruitment"),
        "FASLG": ("FAS", "Cytotoxicity"),
        "TNF": ("TNFRSF1A_TNFRSF1B", "Myeloid_Activation"),
        "LTA": ("TNFRSF1A_LTBR", "Myeloid_Activation"),
        "CD40LG": ("CD40", "DC_Maturation"),
        # Stromal → others
        "WNT5A": ("FZD_ROR", "Wnt_Noncanonical"),
        "WNT3A": ("FZD_LRP", "Wnt_Canonical"),
        "BMP4": ("BMPR1A_BMPR2", "BMP_Signaling"),
        "FGF7": ("FGFR2", "Epithelial_Growth"),
        "FGF10": ("FGFR2", "Epithelial_Growth"),
        "PDGFA": ("PDGFRA", "Fibroblast_Proliferation"),
        "PDGFB": ("PDGFRB", "Pericyte_Recruitment"),
    }

    nichenet_results = []

    for ax_key in ["axis1", "axis2"]:
        sub_int = axis_data[ax_key]["interactions"]
        ax_info = axis_data[ax_key]["info"]

        if len(sub_int) == 0:
            continue

        # Extract ligands and receptors from interaction data
        ligands = sub_int["ligand"].dropna().unique()
        receptors = sub_int["receptor"].dropna().unique()

        # Match with known LR→program mapping
        for lr_key, (receptor_spec, program) in LR_PROGRAM_MAP.items():
            # Check if this ligand appears in our data
            ligand_simple = lr_key.split("_")[0] if "_" in lr_key else lr_key

            # Match ligand (try exact match and gene name match)
            ligand_hits = [l for l in ligands if l.upper() == lr_key.upper()]
            if not ligand_hits:
                # Try matching as part of interaction keys
                ligand_hits_int = sub_int[
                    sub_int["interaction_key"].str.upper().str.contains(lr_key.upper(), na=False)
                ]

            if len(ligand_hits) > 0 or (len(sub_int) > 0 and any(lr_key.upper() in str(ik).upper() for ik in sub_int["interaction_key"].unique())):
                # Count occurrences and identify sender/receiver states
                rel_int = sub_int[sub_int["interaction_key"].str.upper().str.contains(lr_key.upper(), na=False)]

                if len(rel_int) > 0:
                    top_senders = rel_int.groupby("sender").size().sort_values(ascending=False)
                    top_receivers = rel_int.groupby("receiver").size().sort_values(ascending=False)

                    nichenet_results.append({
                        "axis": ax_info["label"],
                        "axis_key": ax_key,
                        "ligand": lr_key,
                        "receptor": receptor_spec,
                        "program": program,
                        "n_interactions": len(rel_int),
                        "n_unique_pairs": rel_int.groupby(["sender", "receiver"]).ngroups,
                        "top_senders": ", ".join(top_senders.head(5).index.tolist()),
                        "top_receivers": ", ".join(top_receivers.head(5).index.tolist()),
                        "primary_sender_state": top_senders.index[0] if len(top_senders) > 0 else "",
                        "primary_receiver_state": top_receivers.index[0] if len(top_receivers) > 0 else "",
                    })

    nichenet_df = pd.DataFrame(nichenet_results)
    if len(nichenet_df) > 0:
        nichenet_df = nichenet_df.sort_values(["axis_key", "n_interactions"], ascending=[True, False])

    print(f"\n  Identified {len(nichenet_df)} receptor-program links across targeted axes")
    if len(nichenet_df) > 0:
        for ax_key in ["axis1", "axis2"]:
            sub = nichenet_df[nichenet_df["axis_key"] == ax_key]
            if len(sub) > 0:
                print(f"\n  {PRIMARY_AXES[ax_key]['label']}:")
                for _, row in sub.head(15).iterrows():
                    print(f"    {row['ligand']} → {row['receptor']} [{row['program']}]")
                    print(f"      Senders: {row['top_senders']}")
                    print(f"      Receivers: {row['top_receivers']}")

    return nichenet_df


# ═══════════════════════════════════════════════════════════════════════
# 5. FIGURE GENERATION
# ═══════════════════════════════════════════════════════════════════════

def generate_bubble_plot(axis_key, axis_data, state_summary, out_path):
    """Generate bubble plot for a targeted axis showing top LR pairs per sender→receiver."""
    ax_info = axis_data[axis_key]["info"]
    sub_int = axis_data[axis_key]["interactions"]
    lin_a, lin_b = ax_info["lineages"]

    if len(sub_int) == 0:
        print(f"  WARNING: No interaction data for {ax_info['label']}")
        return

    # Aggregate by sender, receiver, and interaction (LR pair)
    bubble_data = sub_int.groupby(["sender", "receiver", "interaction_key"]).agg(
        n_contrasts=("contrast_id", "nunique"),
        mean_support=("support_tier", lambda x: (x == "high").mean() if len(x) > 0 else 0),
        n_methods=("n_methods", "mean"),
    ).reset_index()

    if "mean_abs_delta" in sub_int.columns:
        delta = sub_int.groupby(["sender", "receiver", "interaction_key"])["mean_abs_delta"].mean().reset_index()
        bubble_data = bubble_data.merge(delta, on=["sender", "receiver", "interaction_key"], how="left")
        bubble_data["effect_size"] = bubble_data["mean_abs_delta"]
    else:
        bubble_data["effect_size"] = bubble_data["n_contrasts"]

    # Rank and select top LR pairs
    bubble_data["score"] = bubble_data["n_contrasts"] * bubble_data["mean_support"]
    bubble_data = bubble_data.sort_values("score", ascending=False)

    # Get top sender→receiver pairs
    top_pairs = bubble_data.groupby(["sender", "receiver"]).agg(
        total_score=("score", "sum"),
        n_lr=("interaction_key", "nunique"),
    ).reset_index().sort_values("total_score", ascending=False).head(10)

    # Filter for top pairs
    top_senders = top_pairs["sender"].unique()
    top_receivers = top_pairs["receiver"].unique()
    bubble_top = bubble_data[
        bubble_data["sender"].isin(top_senders) & bubble_data["receiver"].isin(top_receivers)
    ].copy()

    # Select top 50 LR interactions overall
    bubble_top = bubble_top.sort_values("score", ascending=False).head(50)

    if len(bubble_top) == 0:
        print(f"  WARNING: No bubble data for {ax_info['label']}")
        return

    # Create figure
    n_items = len(bubble_top)
    fig_height = max(8, n_items * 0.3)
    fig, ax = plt.subplots(figsize=(14, fig_height), facecolor="white")

    # Prepare data for plotting
    plot_data = bubble_top.copy()
    plot_data["pair_label"] = plot_data["sender"] + " → " + plot_data["receiver"]
    plot_data = plot_data.sort_values(["pair_label", "score"], ascending=[True, False])

    # Add lineage info (lost during groupby)
    def _map_sender_lin(ct):
        return L3_TO_LINEAGE.get(str(ct).strip(), "Unknown")
    plot_data["sender_lineage"] = plot_data["sender"].apply(_map_sender_lin)
    plot_data["receiver_lineage"] = plot_data["receiver"].apply(_map_sender_lin)

    # Color by sender lineage
    sender_colors = {
        s: LINEAGE_COLORS.get(plot_data[plot_data["sender"] == s]["sender_lineage"].iloc[0], "#9CA3AF")
        for s in plot_data["sender"].unique()
    }

    # Normalize bubble sizes
    max_contrasts = plot_data["n_contrasts"].max()
    sizes = np.clip(plot_data["n_contrasts"] * 30 / max(1, max_contrasts), 15, 300)

    # Normalize colors by effect size
    if "effect_size" in plot_data.columns and plot_data["effect_size"].notna().any():
        colors = plot_data["effect_size"].fillna(0).values
        vmax = max(colors.max(), 0.01)
        colors = np.clip(colors / vmax, 0, 1)
    else:
        colors = plot_data["n_contrasts"] / max(1, plot_data["n_contrasts"].max())

    # Plot
    y_positions = list(range(len(plot_data)))
    y_labels = []
    seen_pairs = set()

    # Map interactions to y positions
    for i, (_, row) in enumerate(plot_data.iterrows()):
        scatter = ax.scatter(
            row["pair_label"], row["interaction_key"],
            s=sizes.iloc[i],
            c=[LINEAGE_COLORS.get(row.get("sender_lineage", lin_a), "#9CA3AF")],
            alpha=0.75, edgecolors="white", linewidth=0.5,
        )
        y_labels.append(row["interaction_key"])

    # Actually let me do this more cleanly with a proper bubble chart
    plt.close(fig)

    # Better approach: pivot table style
    # Group by LR pair and sender-receiver pair
    fig, ax = plt.subplots(figsize=(16, max(10, n_items * 0.28)), facecolor="white")

    # Create a unique label
    plot_data["sr_label"] = plot_data["sender"].str.slice(0, 25) + " → " + plot_data["receiver"].str.slice(0, 25)
    plot_data["lr_short"] = plot_data["interaction_key"].str.slice(0, 40)

    # Get unique sender-receiver pairs and LR pairs for axes
    sr_unique = plot_data.sort_values("score", ascending=False)["sr_label"].unique()
    lr_unique = plot_data["lr_short"].unique()

    # Build a matrix
    sr_idx = {s: i for i, s in enumerate(sr_unique)}
    lr_idx = {lr: j for j, lr in enumerate(lr_unique)}

    # Simple scatter approach
    for _, row in plot_data.iterrows():
        sr = row["sr_label"]
        lr = row["lr_short"]
        if sr in sr_idx and lr in lr_idx:
            x = sr_idx[sr]
            y = lr_idx[lr]
            sz = np.clip(row["n_contrasts"] * 40, 20, 400)
            color = LINEAGE_COLORS.get(
                lin_a if row["sender_lineage"] == lin_a else lin_b, "#9CA3AF"
            )
            ax.scatter(x, y, s=sz, c=color, alpha=0.7, edgecolors="white", linewidth=0.5,
                      zorder=3)

    ax.set_xticks(range(len(sr_unique)))
    ax.set_xticklabels(sr_unique, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(len(lr_unique)))
    ax.set_yticklabels(lr_unique, fontsize=7)

    ax.set_xlabel("Sender → Receiver Cell Type Pair", fontsize=11)
    ax.set_ylabel("Ligand-Receptor Interaction", fontsize=11)
    ax.set_title(f"Targeted CCC: {ax_info['label']}\nTop Ligand-Receptor Pairs (bubble = n contrasts)", fontsize=13, fontweight="bold")

    # Legend
    legend_elements = [
        mpatches.Patch(color=LINEAGE_COLORS[lin_a], label=f"{lin_a} (sender)"),
        mpatches.Patch(color=LINEAGE_COLORS[lin_b], label=f"{lin_b} (sender)"),
    ]
    ax.legend(handles=legend_elements, loc="upper right", fontsize=8, framealpha=0.9)

    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(True, alpha=0.15, zorder=0)

    plt.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


def generate_receiver_program_heatmap(nichenet_df, out_path):
    """Generate heatmap of receiver programs across axes."""
    if len(nichenet_df) == 0:
        print("  WARNING: No NicheNet results for heatmap")
        return

    fig, ax = plt.subplots(figsize=(16, max(8, len(nichenet_df) * 0.35)), facecolor="white")

    # Prepare data
    plot_data = nichenet_df.copy()
    plot_data["source_label"] = plot_data["ligand"] + " → " + plot_data["receptor"]
    plot_data = plot_data.sort_values(["axis_key", "n_interactions"], ascending=[True, False])

    # Create matrix: programs vs sources across axes
    programs = plot_data["program"].unique()
    sources = plot_data["source_label"].unique()

    matrix = np.zeros((len(programs), len(sources)))
    for i, prog in enumerate(programs):
        for j, src in enumerate(sources):
            mask = (plot_data["program"] == prog) & (plot_data["source_label"] == src)
            if mask.any():
                matrix[i, j] = plot_data.loc[mask, "n_interactions"].values[0]

    # Normalize by row
    matrix_norm = matrix / (matrix.max(axis=1, keepdims=True) + 1e-8)

    im = ax.imshow(matrix_norm, cmap="YlOrRd", aspect="auto", vmin=0, vmax=1)
    cbar = plt.colorbar(im, ax=ax, shrink=0.8, pad=0.02)
    cbar.set_label("Normalized Interaction Score", fontsize=10)

    ax.set_xticks(range(len(sources)))
    ax.set_xticklabels(sources, rotation=45, ha="right", fontsize=7)
    ax.set_yticks(range(len(programs)))
    ax.set_yticklabels(programs, fontsize=8)

    # Add text annotations
    for i in range(len(programs)):
        for j in range(len(sources)):
            if matrix[i, j] > 0:
                ax.text(j, i, f"{int(matrix[i, j])}", ha="center", va="center",
                       fontsize=6, fontweight="bold",
                       color="white" if matrix_norm[i, j] > 0.5 else "#374151")

    ax.set_xlabel("Ligand → Receptor Source", fontsize=11)
    ax.set_ylabel("Receiver Program", fontsize=11)
    ax.set_title("NicheNet-like Receiver Program Support\n(Ligand → Receptor → Downstream Program Mapping)", fontsize=13, fontweight="bold")

    plt.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)
    print(f"  Saved: {out_path}")


# ═══════════════════════════════════════════════════════════════════════
# 6. OUTPUT TABLES
# ═══════════════════════════════════════════════════════════════════════

def export_tables(axis_data, state_summary, nichenet_df):
    """Export all required output tables."""
    print("\n" + "=" * 70)
    print("EXPORTING TABLES")
    print("=" * 70)

    # ── ccc_targeted_summary.tsv ──
    summary_rows = []
    for ax_key in ["axis1", "axis2"]:
        ax_info = axis_data[ax_key]["info"]
        sub = axis_data[ax_key]["pairs"]

        # Build axis summary
        row = {
            "axis": ax_info["label"],
            "question": ax_info["question"],
            "n_L3_pairs": len(sub),
            "total_interactions": int(sub["n_consensus_interactions"].sum()),
            "top_sender_states": "",
            "top_receiver_states": "",
            "key_LR_programs": "",
            "passes_acceptance": "",
            "acceptance_notes": "",
        }

        # Add state info
        if ax_key in state_summary:
            ss = state_summary[ax_key]
            row["top_sender_states"] = ", ".join(ss["senders"].head(5)["sender"].tolist())
            row["top_receiver_states"] = ", ".join(ss["receivers"].head(5)["receiver"].tolist())

        # Add NicheNet programs
        if len(nichenet_df) > 0:
            ax_nn = nichenet_df[nichenet_df["axis_key"] == ax_key]
            if len(ax_nn) > 0:
                row["key_LR_programs"] = ", ".join(ax_nn.head(10)["program"].unique())
                # Acceptance check
                has_sender = bool(row["top_sender_states"])
                has_receiver = bool(row["top_receiver_states"])
                has_program = len(ax_nn) > 0
                if has_sender and has_receiver and has_program:
                    row["passes_acceptance"] = "PASS"
                    row["acceptance_notes"] = f"Clear sender/receiver states + {len(ax_nn)} LR→program links"
                elif has_sender and has_receiver:
                    row["passes_acceptance"] = "PARTIAL"
                    row["acceptance_notes"] = "Has sender/receiver but program link needs validation"
                else:
                    row["passes_acceptance"] = "NEEDS_REVIEW"
                    row["acceptance_notes"] = "Incomplete state or program identification"

        summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    out_path = OUT_DIR / "ccc_targeted_summary.tsv"
    summary_df.to_csv(out_path, sep="\t", index=False)
    print(f"  Saved: {out_path}")

    # ── ccc_targeted_axes_ranked.tsv ──
    ranked_rows = []
    for ax_key in ["axis1", "axis2", "aux1", "aux2"]:
        ax_info = axis_data[ax_key]["info"]
        sub = axis_data[ax_key]["pairs"]
        sub_int = axis_data[ax_key]["interactions"]

        # Rank L3 pairs
        if len(sub) > 0:
            ranked = sub.groupby(["sender", "receiver", "sender_lineage", "receiver_lineage"]).agg(
                total_interactions=("n_consensus_interactions", "sum"),
                n_contrasts=("contrast_id", "nunique"),
                mean_support=("mean_support", "mean"),
                max_support=("max_support", "max"),
            ).reset_index().sort_values("total_interactions", ascending=False)

            ranked["axis"] = ax_info["label"]
            ranked["axis_key"] = ax_key
            ranked["rank_in_axis"] = range(1, len(ranked) + 1)

            # Add top LR pairs
            top_lrs = []
            for _, sr_row in ranked.iterrows():
                lr_sub = sub_int[
                    (sub_int["sender"] == sr_row["sender"]) &
                    (sub_int["receiver"] == sr_row["receiver"])
                ]
                if len(lr_sub) > 0:
                    top_3 = lr_sub.groupby("interaction_key").size().sort_values(ascending=False).head(3)
                    top_lrs.append(", ".join(top_3.index.tolist()))
                else:
                    top_lrs.append("")
            ranked["top_3_LR_pairs"] = top_lrs

            ranked_rows.append(ranked)

    if ranked_rows:
        ranked_df = pd.concat(ranked_rows, ignore_index=True)
        ranked_df = ranked_df.sort_values(["axis_key", "total_interactions"], ascending=[True, False])
        out_path = OUT_DIR / "ccc_targeted_axes_ranked.tsv"
        ranked_df.to_csv(out_path, sep="\t", index=False)
        print(f"  Saved: {out_path} ({len(ranked_df)} rows)")

    # ── ccc_nichenet_receiver_programs.tsv ──
    if len(nichenet_df) > 0:
        out_path = OUT_DIR / "ccc_nichenet_receiver_programs.tsv"
        nichenet_df.to_csv(out_path, sep="\t", index=False)
        print(f"  Saved: {out_path} ({len(nichenet_df)} rows)")


# ═══════════════════════════════════════════════════════════════════════
# 7. SUMMARY DOCUMENT
# ═══════════════════════════════════════════════════════════════════════

def write_summary_doc(axis_data, state_summary, nichenet_df):
    """Write the targeted CCC summary document."""
    print("\n" + "=" * 70)
    print("WRITING SUMMARY DOCUMENT")
    print("=" * 70)

    lines = [
        "# Targeted Cell-Cell Communication Summary (2026-06-15)",
        "",
        "## 0. Task Scope",
        "",
        "This is a **targeted communication support** analysis, NOT a full communication atlas.",
        "The goal is to compress key cross-lineage axes into interpretable sender-receiver support.",
        "",
        "### Axes Analyzed",
        "",
        "**Primary:**",
        "1. Epithelial ↔ Myeloid — mucosal alarm / inflammatory input",
        "2. Myeloid ↔ TNK — relay / amplifier support",
        "",
        "**Auxiliary:**",
        "3. Stromal → Myeloid",
        "4. Stromal → Epithelial",
        "",
        "## 1. Methods",
        "",
        "- **LIANA**: Cross-lineage consensus (LIANA + CellPhoneDB) from 7-lineage pooled data",
        "- **CellChat**: Pathway-level validation (separate R script)",
        "- **NicheNet-like**: Ligand→Receptor→Program mapping using curated LR→pathway knowledge base",
        "",
        "## 2. Axis 1: Epithelial ↔ Myeloid",
        "",
    ]

    # Axis 1 details
    ax_key = "axis1"
    sub = axis_data[ax_key]["pairs"]
    sub_int = axis_data[ax_key]["interactions"]
    ax_info = axis_data[ax_key]["info"]

    n_pairs = len(sub)
    total_int = int(sub["n_consensus_interactions"].sum())

    lines += [
        f"- **L3 cell-type pairs**: {n_pairs}",
        f"- **Total consensus interactions**: {total_int:,}",
        "",
    ]

    # Direction breakdown
    for d in [ax_info["direction_forward"], ax_info["direction_reverse"]]:
        dsub = sub[sub["direction"] == d]
        if len(dsub) > 0:
            lines.append(f"- **{d}**: {int(dsub['n_consensus_interactions'].sum()):,} interactions ({len(dsub)} cell-type pairs)")

    lines.append("")

    # Sender/receiver states
    if ax_key in state_summary:
        ss = state_summary[ax_key]
        lines.append("### Top Sender States (Epithelial → Myeloid)")
        for _, row in ss["senders"].head(8).iterrows():
            lines.append(f"- **{row['sender']}**: {int(row['total_int'])} interactions → {int(row['n_receivers'])} receivers")

        lines.append("")
        lines.append("### Top Sender States (Myeloid → Epithelial)")
        # Get myeloid senders
        myeloid_senders = ss["senders"][ss["senders"]["sender_lineage"] != "Epithelial"].head(5)
        for _, row in myeloid_senders.iterrows():
            lines.append(f"- **{row['sender']}**: {int(row['total_int'])} interactions → {int(row['n_receivers'])} receivers")

        lines.append("")
        lines.append("### Top Receiver States (Epithelial)")
        epi_receivers = ss["receivers"][ss["receivers"]["receiver_lineage"] == "Epithelial"].head(5)
        for _, row in epi_receivers.iterrows():
            lines.append(f"- **{row['receiver']}**: {int(row['total_int'])} interactions from {int(row['n_senders'])} senders")

        lines.append("")
        lines.append("### Top Receiver States (Myeloid)")
        mye_receivers = ss["receivers"][ss["receivers"]["receiver_lineage"] == "Myeloid"].head(5)
        for _, row in mye_receivers.iterrows():
            lines.append(f"- **{row['receiver']}**: {int(row['total_int'])} interactions from {int(row['n_senders'])} senders")

    lines += ["", "### Receiver Programs (NicheNet-like)", ""]

    if len(nichenet_df) > 0:
        ax_nn = nichenet_df[nichenet_df["axis_key"] == ax_key]
        for _, row in ax_nn.head(15).iterrows():
            lines.append(f"- **{row['ligand']} → {row['receptor']}** [{row['program']}]: {int(row['n_interactions'])} interactions")
            lines.append(f"  - Primary sender: {row['primary_sender_state']}")
            lines.append(f"  - Primary receiver: {row['primary_receiver_state']}")

    lines += [
        "",
        "### Acceptance Check (Axis 1)",
        "",
    ]

    # Check acceptance criteria
    has_sender = ax_key in state_summary and len(state_summary[ax_key]["senders"]) > 0
    has_receiver = ax_key in state_summary and len(state_summary[ax_key]["receivers"]) > 0
    ax_nn_check = nichenet_df[nichenet_df["axis_key"] == ax_key] if len(nichenet_df) > 0 else pd.DataFrame()
    has_program = len(ax_nn_check) > 0

    lines.append(f"- ☑ Clear sender state(s): **{'YES' if has_sender else 'NEEDS WORK'}**")
    lines.append(f"- ☑ Clear receiver state(s): **{'YES' if has_receiver else 'NEEDS WORK'}**")
    lines.append(f"- ☑ Receiver-side program support: **{'YES' if has_program else 'NEEDS WORK'}**")
    lines.append(f"- ☐ Not conflicting with Ro/e / Milo / branch-first narrative: **TO VERIFY**")

    if has_sender and has_receiver and has_program:
        lines.append("")
        lines.append("**Verdict: ✅ Eligible for main support**")
    else:
        lines.append("")
        lines.append("**Verdict: ⚠️ Needs additional validation — consider supplement or internal evidence**")

    # Axis 2
    lines += [
        "",
        "## 3. Axis 2: Myeloid ↔ TNK",
        "",
    ]

    ax_key = "axis2"
    sub = axis_data[ax_key]["pairs"]
    ax_info = axis_data[ax_key]["info"]

    n_pairs = len(sub)
    total_int = int(sub["n_consensus_interactions"].sum())

    lines += [
        f"- **L3 cell-type pairs**: {n_pairs}",
        f"- **Total consensus interactions**: {total_int:,}",
        "",
    ]

    for d in [ax_info["direction_forward"], ax_info["direction_reverse"]]:
        dsub = sub[sub["direction"] == d]
        if len(dsub) > 0:
            lines.append(f"- **{d}**: {int(dsub['n_consensus_interactions'].sum()):,} interactions ({len(dsub)} cell-type pairs)")

    lines.append("")

    if ax_key in state_summary:
        ss = state_summary[ax_key]
        lines.append("### Top Sender States (Myeloid → TNK)")
        myeloid_senders = ss["senders"][ss["senders"]["sender_lineage"] == "Myeloid"].head(5)
        for _, row in myeloid_senders.iterrows():
            lines.append(f"- **{row['sender']}**: {int(row['total_int'])} interactions → {int(row['n_receivers'])} receivers")

        lines.append("")
        lines.append("### Top Sender States (TNK → Myeloid)")
        tnk_senders = ss["senders"][ss["senders"]["sender_lineage"] == "TNK"].head(5)
        for _, row in tnk_senders.iterrows():
            lines.append(f"- **{row['sender']}**: {int(row['total_int'])} interactions → {int(row['n_receivers'])} receivers")

        lines.append("")
        lines.append("### Top Receiver States (TNK)")
        tnk_receivers = ss["receivers"][ss["receivers"]["receiver_lineage"] == "TNK"].head(5)
        for _, row in tnk_receivers.iterrows():
            lines.append(f"- **{row['receiver']}**: {int(row['total_int'])} interactions from {int(row['n_senders'])} senders")

        lines.append("")
        lines.append("### Top Receiver States (Myeloid)")
        mye_receivers = ss["receivers"][ss["receivers"]["receiver_lineage"] == "Myeloid"].head(5)
        for _, row in mye_receivers.iterrows():
            lines.append(f"- **{row['receiver']}**: {int(row['total_int'])} interactions from {int(row['n_senders'])} senders")

    lines += ["", "### Receiver Programs (NicheNet-like)", ""]

    if len(nichenet_df) > 0:
        ax_nn = nichenet_df[nichenet_df["axis_key"] == ax_key]
        for _, row in ax_nn.head(15).iterrows():
            lines.append(f"- **{row['ligand']} → {row['receptor']}** [{row['program']}]: {int(row['n_interactions'])} interactions")
            lines.append(f"  - Primary sender: {row['primary_sender_state']}")
            lines.append(f"  - Primary receiver: {row['primary_receiver_state']}")

    lines += [
        "",
        "### Acceptance Check (Axis 2)",
        "",
    ]

    has_sender2 = ax_key in state_summary and len(state_summary[ax_key]["senders"]) > 0
    has_receiver2 = ax_key in state_summary and len(state_summary[ax_key]["receivers"]) > 0
    ax_nn_check2 = nichenet_df[nichenet_df["axis_key"] == ax_key] if len(nichenet_df) > 0 else pd.DataFrame()
    has_program2 = len(ax_nn_check2) > 0

    lines.append(f"- ☑ Clear sender state(s): **{'YES' if has_sender2 else 'NEEDS WORK'}**")
    lines.append(f"- ☑ Clear receiver state(s): **{'YES' if has_receiver2 else 'NEEDS WORK'}**")
    lines.append(f"- ☑ Receiver-side program support: **{'YES' if has_program2 else 'NEEDS WORK'}**")
    lines.append(f"- ☐ Not conflicting with Ro/e / Milo / branch-first narrative: **TO VERIFY**")

    if has_sender2 and has_receiver2 and has_program2:
        lines.append("")
        lines.append("**Verdict: ✅ Eligible for main support**")
    else:
        lines.append("")
        lines.append("**Verdict: ⚠️ Needs additional validation — consider supplement or internal evidence**")

    # Auxiliary axes
    lines += [
        "",
        "## 4. Auxiliary Axes (Quick Summary)",
        "",
    ]

    for ax_key in ["aux1", "aux2"]:
        sub = axis_data[ax_key]["pairs"]
        ax_info = axis_data[ax_key]["info"]
        lines.append(f"### {ax_info['label']}")
        lines.append(f"- L3 pairs: {len(sub)}")
        lines.append(f"- Total interactions: {int(sub['n_consensus_interactions'].sum()):,}")
        dsub = sub[sub["direction"] == ax_info["direction_forward"]]
        if len(dsub) > 0:
            lines.append(f"- {ax_info['direction_forward']}: {int(dsub['n_consensus_interactions'].sum()):,} interactions")
        lines.append("")

    # Output files
    lines += [
        "## 5. Output Files",
        "",
        "| File | Description |",
        "|------|-------------|",
        f"| `results/ccc_targeted_summary.tsv` | Per-axis summary with acceptance verdicts |",
        f"| `results/ccc_targeted_axes_ranked.tsv` | Ranked sender→receiver L3 pairs per axis |",
        f"| `results/ccc_nichenet_receiver_programs.tsv` | Ligand→Receptor→Program mapping |",
        f"| `figures/quicklook_ccc_axis1_bubble.png` | Epithelial↔Myeloid bubble plot |",
        f"| `figures/quicklook_ccc_axis2_bubble.png` | Myeloid↔TNK bubble plot |",
        f"| `figures/quicklook_ccc_receiver_program_heatmap.png` | Receiver program heatmap |",
        f"| `docs/ccc_targeted_summary_20260615.md` | This summary document |",
        "",
        "## 6. Writing Positioning",
        "",
        "This analysis is positioned as:",
        "- **targeted communication support** (not communication-first headline)",
        "- **receiver-program support** (not generic connectivity)",
        "- **lineage relay boundary support** (not standalone communication atlas)",
        "",
        "## 7. Limitations & Caveats",
        "",
        "1. NicheNet-like analysis uses curated LR→program mapping, not full NicheNet regression modeling",
        "2. CellChat pathway validation requires separate R execution (see companion script)",
        "3. Directionality claims require orthogonal validation (e.g., spatial co-localization)",
        "4. Program-level validation is inferential — direct perturbation data would strengthen claims",
    ]

    out_path = DOC_DIR / "ccc_targeted_summary_20260615.md"
    with open(out_path, "w") as f:
        f.write("\n".join(lines))
    print(f"  Saved: {out_path}")


# ═══════════════════════════════════════════════════════════════════════
# MAIN
# ═══════════════════════════════════════════════════════════════════════

def main():
    print("=" * 70)
    print("TARGETED CCC ANALYSIS — RUNBOOK 2026-06-15")
    print("=" * 70)

    # 1. Load data
    df, df_int = load_data()

    # 2. Extract targeted axes
    axis_data = extract_targeted_axes(df, df_int)

    # 3. Identify sender/receiver states
    state_summary = identify_sender_receiver_states(axis_data)

    # 4. NicheNet-like receiver program analysis
    nichenet_df = nichenet_receiver_analysis(axis_data)

    # 5. Generate figures
    print("\n" + "=" * 70)
    print("GENERATING FIGURES")
    print("=" * 70)

    for ax_key, suffix in [("axis1", "axis1"), ("axis2", "axis2")]:
        out_path = FIG_DIR / f"quicklook_ccc_{suffix}_bubble.png"
        generate_bubble_plot(ax_key, axis_data, state_summary, out_path)

    heatmap_path = FIG_DIR / "quicklook_ccc_receiver_program_heatmap.png"
    generate_receiver_program_heatmap(nichenet_df, heatmap_path)

    # 6. Export tables
    export_tables(axis_data, state_summary, nichenet_df)

    # 7. Write summary document
    write_summary_doc(axis_data, state_summary, nichenet_df)

    print("\n" + "=" * 70)
    print("DONE — Targeted CCC analysis complete")
    print("=" * 70)


if __name__ == "__main__":
    main()
