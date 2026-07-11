#!/usr/bin/env python3
from __future__ import annotations

import csv
from collections import Counter, defaultdict
from pathlib import Path
from statistics import median


ROOT = Path("/home/h2048")
UPPER_RECOVERY_ROOT = ROOT / "docs/experiments/upper_lower_bayesprism_ecotyper_20260620/upper_airway_recovery/upper_airway_bulk_matrix_for_ecotyper_recovery_ready_20260630"
LOWER_RECOVERY_ROOT = ROOT / "docs/experiments/upper_lower_bayesprism_ecotyper_20260620/lower_airway_recovery/lower_airway_bulk_matrix_for_ecotyper_20260620"
UPPER_METADATA = ROOT / "docs/experiments/upper_airway_dual_deconv_20260619/tables/sample_group_mapping_repaired_20260620.tsv"
LOWER_METADATA = ROOT / "docs/experiments/lower_airway_dual_deconv_20260620/tables/gse4302_deconv_sample_metadata_20260620.tsv"
OUTPUT_ROOT = ROOT / "data/py/20260705/ecotyper_group_linked_state_summary_20260705"

REFERENCE_GROUPS = {
    "upper": ("Upper_Normal_Combined", {"Normal_Nasal", "Normal_Sinus"}),
    "lower": ("Normal_Bronchial_Brush", {"Normal_Bronchial_Brush"}),
}


def normalize_sample_id(sample_id: str) -> str:
    normalized = sample_id.strip().replace("|", ".").replace("-", ".")
    while ".." in normalized:
        normalized = normalized.replace("..", ".")
    return normalized


def format_float(value: float) -> str:
    return f"{value:.6f}"


def load_upper_metadata() -> dict[str, dict[str, str]]:
    metadata: dict[str, dict[str, str]] = {}
    with UPPER_METADATA.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_id = normalize_sample_id(row["sample_id"])
            metadata[sample_id] = {
                "group_normalized": row["group_normalized"],
                "dataset": row["dataset"],
                "source_path": str(UPPER_METADATA),
            }
    return metadata


def load_lower_metadata() -> dict[str, dict[str, str]]:
    metadata: dict[str, dict[str, str]] = {}
    with LOWER_METADATA.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            sample_id = normalize_sample_id(row["gsm"])
            metadata[sample_id] = {
                "group_normalized": row["group_normalized"],
                "dataset": row["accession"],
                "source_path": str(LOWER_METADATA),
            }
    return metadata


def list_celltypes(recovery_root: Path) -> list[str]:
    return sorted(
        path.name
        for path in recovery_root.iterdir()
        if path.is_dir() and path.name != "Ecotypes"
    )


def load_assignment_rows(path: Path) -> list[dict[str, str]]:
    rows: list[dict[str, str]] = []
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        for row in reader:
            rows.append(
                {
                    "sample_id": normalize_sample_id(row["ID"]),
                    "state": row["State"],
                    "initial_state": row.get("InitialState", ""),
                }
            )
    return rows


def load_abundance_matrix(path: Path) -> tuple[list[str], dict[str, list[float]]]:
    with path.open("r", encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        sample_ids = [normalize_sample_id(value) for value in header]
        state_to_values: dict[str, list[float]] = {}
        for row in reader:
            if not row:
                continue
            state_to_values[row[0]] = [float(value) for value in row[1:]]
    return sample_ids, state_to_values


def build_summary_tables(
    airway: str,
    recovery_root: Path,
    metadata: dict[str, dict[str, str]],
) -> tuple[list[dict[str, str]], list[dict[str, str]], list[dict[str, str]], dict[str, int]]:
    assignment_summary_rows: list[dict[str, str]] = []
    abundance_mean_rows: list[dict[str, str]] = []
    abundance_contrast_rows: list[dict[str, str]] = []
    unmatched_counter: Counter[str] = Counter()

    for celltype in list_celltypes(recovery_root):
        assignment_path = recovery_root / celltype / "state_assignment.txt"
        abundance_path = recovery_root / celltype / "state_abundances.txt"

        assignment_rows = load_assignment_rows(assignment_path)
        abundance_samples, state_to_values = load_abundance_matrix(abundance_path)

        sample_to_group: dict[str, str] = {}
        for sample_id in abundance_samples:
            meta = metadata.get(sample_id)
            if meta is None:
                unmatched_counter[sample_id] += 1
                continue
            sample_to_group[sample_id] = meta["group_normalized"]

        group_to_samples: defaultdict[str, list[str]] = defaultdict(list)
        for sample_id, group_name in sample_to_group.items():
            group_to_samples[group_name].append(sample_id)

        assignment_counter: defaultdict[str, Counter[str]] = defaultdict(Counter)
        assignment_samples: defaultdict[str, list[str]] = defaultdict(list)
        for row in assignment_rows:
            sample_id = row["sample_id"]
            group_name = sample_to_group.get(sample_id)
            if group_name is None:
                unmatched_counter[sample_id] += 1
                continue
            assignment_counter[group_name][row["state"]] += 1
            assignment_samples[group_name].append(sample_id)

        for group_name, samples in sorted(group_to_samples.items()):
            assigned_samples = assignment_samples.get(group_name, [])
            state_counter = assignment_counter.get(group_name, Counter())
            top_states = ",".join(
                f"{state}:{count}"
                for state, count in state_counter.most_common(3)
            )
            assignment_summary_rows.append(
                {
                    "airway": airway,
                    "celltype": celltype,
                    "group_normalized": group_name,
                    "total_samples": str(len(samples)),
                    "assigned_samples": str(len(assigned_samples)),
                    "assigned_fraction": format_float(
                        len(assigned_samples) / len(samples) if samples else 0.0
                    ),
                    "assigned_states_n": str(len(state_counter)),
                    "top_assigned_states": top_states,
                    "metadata_source": metadata[samples[0]]["source_path"],
                }
            )

        sample_index = {sample_id: idx for idx, sample_id in enumerate(abundance_samples)}
        group_state_values: defaultdict[str, dict[str, list[float]]] = defaultdict(dict)
        for group_name, samples in group_to_samples.items():
            indices = [sample_index[sample_id] for sample_id in samples]
            for state, values in state_to_values.items():
                selected = [values[index] for index in indices]
                group_state_values[group_name][state] = selected
                abundance_mean_rows.append(
                    {
                        "airway": airway,
                        "celltype": celltype,
                        "group_normalized": group_name,
                        "sample_n": str(len(selected)),
                        "state": state,
                        "mean_abundance": format_float(sum(selected) / len(selected)),
                        "median_abundance": format_float(median(selected)),
                    }
                )

        reference_name, reference_groups = REFERENCE_GROUPS[airway]
        if airway == "upper":
            reference_indices = [
                sample_index[sample_id]
                for sample_id, group_name in sample_to_group.items()
                if group_name in reference_groups
            ]
        else:
            reference_indices = [
                sample_index[sample_id]
                for sample_id, group_name in sample_to_group.items()
                if group_name in reference_groups
            ]
        if not reference_indices:
            continue

        reference_means = {
            state: sum(values[index] for index in reference_indices) / len(reference_indices)
            for state, values in state_to_values.items()
        }

        for group_name, samples in sorted(group_to_samples.items()):
            if group_name in reference_groups:
                continue
            indices = [sample_index[sample_id] for sample_id in samples]
            for state, values in state_to_values.items():
                group_mean = sum(values[index] for index in indices) / len(indices)
                ref_mean = reference_means[state]
                abundance_contrast_rows.append(
                    {
                        "airway": airway,
                        "celltype": celltype,
                        "group_normalized": group_name,
                        "reference_group": reference_name,
                        "state": state,
                        "group_mean_abundance": format_float(group_mean),
                        "reference_mean_abundance": format_float(ref_mean),
                        "delta_mean_abundance": format_float(group_mean - ref_mean),
                    }
                )

    return (
        assignment_summary_rows,
        abundance_mean_rows,
        abundance_contrast_rows,
        dict(unmatched_counter),
    )


def write_tsv(path: Path, rows: list[dict[str, str]], fieldnames: list[str]) -> None:
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)


def build_top_contrast_rows(
    contrast_rows: list[dict[str, str]]
) -> list[dict[str, str]]:
    grouped: defaultdict[tuple[str, str, str], list[dict[str, str]]] = defaultdict(list)
    for row in contrast_rows:
        key = (row["airway"], row["celltype"], row["group_normalized"])
        grouped[key].append(row)

    top_rows: list[dict[str, str]] = []
    for key, rows in sorted(grouped.items()):
        ranked = sorted(
            rows,
            key=lambda row: abs(float(row["delta_mean_abundance"])),
            reverse=True,
        )[:3]
        for rank, row in enumerate(ranked, start=1):
            top_rows.append(
                {
                    "airway": row["airway"],
                    "celltype": row["celltype"],
                    "group_normalized": row["group_normalized"],
                    "reference_group": row["reference_group"],
                    "rank_within_celltype_group": str(rank),
                    "state": row["state"],
                    "delta_mean_abundance": row["delta_mean_abundance"],
                    "group_mean_abundance": row["group_mean_abundance"],
                    "reference_mean_abundance": row["reference_mean_abundance"],
                }
            )
    return top_rows


def write_readme(
    output_root: Path,
    assignment_rows: list[dict[str, str]],
    contrast_rows: list[dict[str, str]],
    unmatched: dict[str, int],
) -> None:
    assignment_groups = Counter((row["airway"], row["group_normalized"]) for row in assignment_rows)
    contrast_counts = Counter((row["airway"], row["group_normalized"]) for row in contrast_rows)
    lines = [
        "# EcoTyper Group-Linked State Summary (2026-07-05)",
        "",
        "## Outputs",
        "",
        "- `state_assignment_group_summary.tsv`: group-linked assigned sample coverage and dominant assigned states.",
        "- `state_abundance_group_means.tsv`: per-group state mean/median abundance.",
        "- `state_abundance_group_contrasts.tsv`: descriptive group-minus-reference mean abundance deltas.",
        "- `state_abundance_group_top_contrasts.tsv`: top three absolute deltas per airway/cell type/group.",
        "",
        "## Group coverage",
        "",
    ]
    for (airway, group_name), count in sorted(assignment_groups.items()):
        lines.append(f"- `{airway}` / `{group_name}`: {count} cell types summarized")
    lines.extend(
        [
            "",
            "## Contrast coverage",
            "",
        ]
    )
    for (airway, group_name), count in sorted(contrast_counts.items()):
        lines.append(f"- `{airway}` / `{group_name}`: {count} state-level contrast rows")
    lines.extend(
        [
            "",
            "## Unmatched sample IDs",
            "",
        ]
    )
    if unmatched:
        for sample_id, hits in sorted(unmatched.items()):
            lines.append(f"- `{sample_id}`: {hits} unmatched touches")
    else:
        lines.append("- none")
    (output_root / "README_RESULT_INDEX.md").write_text(
        "\n".join(lines) + "\n",
        encoding="utf-8",
    )


def main() -> None:
    OUTPUT_ROOT.mkdir(parents=True, exist_ok=True)

    upper_assignment_rows, upper_mean_rows, upper_contrast_rows, upper_unmatched = build_summary_tables(
        airway="upper",
        recovery_root=UPPER_RECOVERY_ROOT,
        metadata=load_upper_metadata(),
    )
    lower_assignment_rows, lower_mean_rows, lower_contrast_rows, lower_unmatched = build_summary_tables(
        airway="lower",
        recovery_root=LOWER_RECOVERY_ROOT,
        metadata=load_lower_metadata(),
    )

    assignment_rows = upper_assignment_rows + lower_assignment_rows
    mean_rows = upper_mean_rows + lower_mean_rows
    contrast_rows = upper_contrast_rows + lower_contrast_rows
    top_contrast_rows = build_top_contrast_rows(contrast_rows)
    unmatched = upper_unmatched.copy()
    unmatched.update(lower_unmatched)

    write_tsv(
        OUTPUT_ROOT / "state_assignment_group_summary.tsv",
        assignment_rows,
        [
            "airway",
            "celltype",
            "group_normalized",
            "total_samples",
            "assigned_samples",
            "assigned_fraction",
            "assigned_states_n",
            "top_assigned_states",
            "metadata_source",
        ],
    )
    write_tsv(
        OUTPUT_ROOT / "state_abundance_group_means.tsv",
        mean_rows,
        [
            "airway",
            "celltype",
            "group_normalized",
            "sample_n",
            "state",
            "mean_abundance",
            "median_abundance",
        ],
    )
    write_tsv(
        OUTPUT_ROOT / "state_abundance_group_contrasts.tsv",
        contrast_rows,
        [
            "airway",
            "celltype",
            "group_normalized",
            "reference_group",
            "state",
            "group_mean_abundance",
            "reference_mean_abundance",
            "delta_mean_abundance",
        ],
    )
    write_tsv(
        OUTPUT_ROOT / "state_abundance_group_top_contrasts.tsv",
        top_contrast_rows,
        [
            "airway",
            "celltype",
            "group_normalized",
            "reference_group",
            "rank_within_celltype_group",
            "state",
            "delta_mean_abundance",
            "group_mean_abundance",
            "reference_mean_abundance",
        ],
    )
    write_readme(OUTPUT_ROOT, assignment_rows, contrast_rows, unmatched)


if __name__ == "__main__":
    main()
