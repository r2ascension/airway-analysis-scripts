#!/usr/bin/env python3
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path


ROOT = Path("/home/h2048")
INPUT_PATH = ROOT / "docs/experiments/airway_gwas_sc_full_continue_20260701/results/fullscan_20260701/gwas_sc_integrated_priorities.tsv"
OUTPUT_ROOT = ROOT / "data/py/20260705/gwas_trait_lineage_bridge_digest_20260705"


CELLTYPE_TO_LINEAGE = {
    "Basal_Progenitor": "epithelial",
    "Ciliated_Lineage": "epithelial",
    "Ciliated_Mature": "epithelial",
    "Rare_Specialized": "epithelial",
    "Suprabasal_Cycling": "epithelial",
    "Fibro_adventitial": "fibroblast",
    "Fibro_stress_activated": "fibroblast",
    "Fibroblast": "fibroblast",
    "Inflammatory_Classical_monocytes": "myeloid",
    "Interstitial_Macrophage": "myeloid",
    "Interstitial_macrophages": "myeloid",
    "Typical_Classical_monocytes": "myeloid",
    "Memory_B": "bcell",
    "Endothelial": "endothelial",
    "Endothelia_vascular_Cap_g": "endothelial",
}


def split_semicolon(value: str) -> list[str]:
    return [item for item in value.split(";") if item]


def derive_lineages(celltypes: list[str]) -> list[str]:
    lineages = []
    for celltype in celltypes:
        lineage = CELLTYPE_TO_LINEAGE.get(celltype)
        if lineage and lineage not in lineages:
            lineages.append(lineage)
    return lineages


def derive_theme(gene: str, celltypes: list[str], lineages: list[str]) -> str:
    celltype_set = set(celltypes)
    lineage_set = set(lineages)
    if gene == "TSLP":
        return "epithelial_alarm_support"
    if gene in {"HLA-DQA1", "HLA-DRB1", "HCG17"}:
        if {"fibroblast", "myeloid"} & lineage_set:
            return "immune_stromal_support"
        if "endothelial" in lineage_set:
            return "immune_vascular_support"
    if gene in {"TMEM232", "DAB1"}:
        return "ciliated_epithelial_support"
    if gene == "RORA":
        if "Memory_B" in celltype_set:
            return "adaptive_bcell_support"
        return "vascular_adaptive_support"
    if gene == "VCAN":
        return "myeloid_matrix_support"
    return "exploratory_bridge_support"


def load_rows() -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with INPUT_PATH.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(row)
    return rows


def build_outputs(rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]]]:
    exploratory_rows = [row for row in rows if row["confidence_class"] == "exploratory"]

    digest_rows: list[dict[str, str]] = []
    trait_summary: defaultdict[str, dict[str, set[str] | Counter[str]]] = defaultdict(
        lambda: {
            "cohorts": set(),
            "genes": set(),
            "lineages": set(),
            "celltypes": set(),
            "themes": Counter(),
            "loci": set(),
        }
    )
    gene_summary: defaultdict[str, dict[str, set[str] | Counter[str]]] = defaultdict(
        lambda: {
            "traits": set(),
            "cohorts": set(),
            "lineages": set(),
            "celltypes": set(),
            "themes": Counter(),
            "loci": set(),
        }
    )

    for row in exploratory_rows:
        celltypes = split_semicolon(row["deg_celltypes"]) + split_semicolon(row["marker_celltypes"])
        deduped_celltypes: list[str] = []
        for celltype in celltypes:
            if celltype not in deduped_celltypes:
                deduped_celltypes.append(celltype)
        lineages = derive_lineages(deduped_celltypes)
        theme = derive_theme(row["mapped_gene"], deduped_celltypes, lineages)
        digest_rows.append(
            {
                "locus_id": row["locus_id"],
                "trait": row["trait"],
                "cohort": row["cohort"],
                "lead_snp": row["lead_snp"],
                "mapped_gene": row["mapped_gene"],
                "p_gwas": row["p_gwas"],
                "mapping_method": row["mapping_method"],
                "atlas_detectable_lineages": row["atlas_detectable_lineages"],
                "supporting_overlap_rows": row["supporting_overlap_rows"],
                "supporting_evidence_sources": row["supporting_evidence_sources"],
                "bridge_celltypes": ";".join(deduped_celltypes),
                "derived_lineages": ";".join(lineages),
                "bridge_theme": theme,
                "airway_biology_note": row["airway_biology_note"],
                "next_action": row["next_action"],
                "confidence_class": row["confidence_class"],
            }
        )

        trait_record = trait_summary[row["trait"]]
        trait_record["cohorts"].add(row["cohort"])
        trait_record["genes"].add(row["mapped_gene"])
        trait_record["lineages"].update(lineages)
        trait_record["celltypes"].update(deduped_celltypes)
        trait_record["themes"][theme] += 1
        trait_record["loci"].add(row["locus_id"])

        gene_record = gene_summary[row["mapped_gene"]]
        gene_record["traits"].add(row["trait"])
        gene_record["cohorts"].add(row["cohort"])
        gene_record["lineages"].update(lineages)
        gene_record["celltypes"].update(deduped_celltypes)
        gene_record["themes"][theme] += 1
        gene_record["loci"].add(row["locus_id"])

    trait_rows: list[dict[str, str]] = []
    for trait, record in sorted(trait_summary.items()):
        top_theme = record["themes"].most_common(1)[0][0] if record["themes"] else ""
        trait_rows.append(
            {
                "trait": trait,
                "exploratory_locus_n": str(len(record["loci"])),
                "cohorts": ";".join(sorted(record["cohorts"])),
                "genes": ";".join(sorted(record["genes"])),
                "derived_lineages": ";".join(sorted(record["lineages"])),
                "bridge_celltypes": ";".join(sorted(record["celltypes"])),
                "dominant_bridge_theme": top_theme,
            }
        )

    gene_rows: list[dict[str, str]] = []
    for gene, record in sorted(gene_summary.items()):
        top_theme = record["themes"].most_common(1)[0][0] if record["themes"] else ""
        gene_rows.append(
            {
                "mapped_gene": gene,
                "trait_n": str(len(record["traits"])),
                "traits": ";".join(sorted(record["traits"])),
                "cohorts": ";".join(sorted(record["cohorts"])),
                "derived_lineages": ";".join(sorted(record["lineages"])),
                "bridge_celltypes": ";".join(sorted(record["celltypes"])),
                "locus_n": str(len(record["loci"])),
                "dominant_bridge_theme": top_theme,
            }
        )

    return digest_rows, trait_rows, gene_rows


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def write_readme(rows: list[dict[str, str]], trait_rows: list[dict[str, str]], gene_rows: list[dict[str, str]]) -> None:
    confidence_counter = Counter(row["confidence_class"] for row in rows)
    trait_counter = Counter(row["trait"] for row in rows)
    theme_counter = Counter(row["bridge_theme"] for row in rows)
    lines = [
        "# GWAS Trait-Lineage Bridge Digest (2026-07-05)",
        "",
        "## Inputs",
        "",
        f"- `{INPUT_PATH}`",
        "",
        "## Outputs",
        "",
        "- `gwas_exploratory_bridge_rows.tsv`: one row per non-unsupported bridge signal with derived lineage/theme labels.",
        "- `gwas_trait_lineage_summary.tsv`: trait-level aggregation of exploratory loci, genes, lineages, and cell types.",
        "- `gwas_gene_reuse_summary.tsv`: gene-level reuse across traits/cohorts.",
        "",
        "## Counts",
        "",
        f"- exploratory rows: {sum(confidence_counter.values())}",
        f"- traits with exploratory bridge rows: {len(trait_rows)}",
        f"- genes with exploratory bridge rows: {len(gene_rows)}",
        "",
        "## Trait coverage",
        "",
    ]
    for trait, count in sorted(trait_counter.items()):
        lines.append(f"- `{trait}`: {count} exploratory rows")
    lines.extend(
        [
            "",
            "## Bridge themes",
            "",
        ]
    )
    for theme, count in sorted(theme_counter.items()):
        lines.append(f"- `{theme}`: {count}")
    (OUTPUT_ROOT / "README_RESULT_INDEX.md").write_text("\n".join(lines) + "\n", encoding="utf-8")


def main() -> None:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)
    all_rows = load_rows()
    digest_rows, trait_rows, gene_rows = build_outputs(all_rows)

    write_tsv(
        OUTPUT_ROOT / "gwas_exploratory_bridge_rows.tsv",
        digest_rows,
        [
            "locus_id",
            "trait",
            "cohort",
            "lead_snp",
            "mapped_gene",
            "p_gwas",
            "mapping_method",
            "atlas_detectable_lineages",
            "supporting_overlap_rows",
            "supporting_evidence_sources",
            "bridge_celltypes",
            "derived_lineages",
            "bridge_theme",
            "airway_biology_note",
            "next_action",
            "confidence_class",
        ],
    )
    write_tsv(
        OUTPUT_ROOT / "gwas_trait_lineage_summary.tsv",
        trait_rows,
        [
            "trait",
            "exploratory_locus_n",
            "cohorts",
            "genes",
            "derived_lineages",
            "bridge_celltypes",
            "dominant_bridge_theme",
        ],
    )
    write_tsv(
        OUTPUT_ROOT / "gwas_gene_reuse_summary.tsv",
        gene_rows,
        [
            "mapped_gene",
            "trait_n",
            "traits",
            "cohorts",
            "derived_lineages",
            "bridge_celltypes",
            "locus_n",
            "dominant_bridge_theme",
        ],
    )
    write_readme(digest_rows, trait_rows, gene_rows)


if __name__ == "__main__":
    main()
