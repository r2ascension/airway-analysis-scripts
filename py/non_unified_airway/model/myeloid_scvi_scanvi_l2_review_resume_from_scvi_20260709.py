#!/usr/bin/env python3
"""Resume myeloid L2 review rerun from existing scVI model.

This wrapper rebuilds the exact reviewed-input preprocessing path used by the
2026-07-08 myeloid rerun, then loads the already trained scVI model from the
existing 0708 output directory and continues with scANVI plus downstream
artifact writing.
"""

from __future__ import annotations

import os
from pathlib import Path

from myeloid_scvi_scanvi_l2_review_rerun_20260708 import (  # type: ignore
    BASE_SCRIPT,
    FINAL_H5AD,
    LINEAGE,
    OUTPUT_DIR,
    PRE_L2_COL,
    PRE_L3_COL,
    REVIEWED_L2_COL,
    REVIEWED_L3_COL,
    OVERRIDE_FLAG_COL,
    build_wrapped_source,
)
from nonstromal_l2_review_rerun_common_20260708 import (
    assert_match_audit_clean,
    load_resolved_input,
    render_review_qc,
)


SCVI_MODEL_DIR = OUTPUT_DIR / "scvi_model"


def build_resume_source(input_h5ad: Path) -> str:
    source = build_wrapped_source(input_h5ad)
    old_block = """print("Training scVI...")\nvae.train(max_epochs=MAX_EPOCHS_SCVI, batch_size=BATCH_SIZE, early_stopping=True)\nprint("  Training complete")\n\nvae.save(OUTPUT_DIR / "scvi_model", overwrite=True)\nprint("  Model saved")\n\n\n# %%\n# ========================================================================\n# P1-2 FIX (v2.4): scArches dry-run validation — scVI\n# QRM v2.8 Section 9.2: verify model artifact is query-compatible.\n# ========================================================================\nprint("[scArches validation] Dry-run prepare_query_anndata on scVI...")\ntry:\n    adata_check = adata_scvi[:100].copy()\n    scvi.model.SCVI.prepare_query_anndata(adata_check, str(OUTPUT_DIR / "scvi_model"))\n    del adata_check; gc.collect()\n    print("  scVI passes scArches dry-run")\nexcept Exception as e:\n    print(f"  [WARN] scVI dry-run FAILED: {e}")\n\n\n# %%\nadata.obsm['X_scvi'] = vae.get_latent_representation()\nprint("  Latent saved to .obsm['X_scvi']")\n"""
    new_block = """print("Loading existing scVI model...")\nif not (OUTPUT_DIR / "scvi_model" / "model.pt").exists():\n    raise FileNotFoundError(f"Existing scVI model not found: {OUTPUT_DIR / 'scvi_model' / 'model.pt'}")\nvae = scvi.model.SCVI.load(str(OUTPUT_DIR / "scvi_model"), adata=adata_scvi)\nprint("  Existing scVI loaded")\n\n\n# %%\nprint("[scArches validation] Dry-run prepare_query_anndata on scVI...")\ntry:\n    adata_check = adata_scvi[:100].copy()\n    scvi.model.SCVI.prepare_query_anndata(adata_check, str(OUTPUT_DIR / "scvi_model"))\n    del adata_check; gc.collect()\n    print("  scVI passes scArches dry-run")\nexcept Exception as e:\n    print(f"  [WARN] scVI dry-run FAILED: {e}")\n\n\n# %%\nadata.obsm['X_scvi'] = vae.get_latent_representation()\nprint("  Latent saved to .obsm['X_scvi']")\n"""
    if old_block not in source:
        raise RuntimeError("Could not find myeloid scVI training block to replace for resume")
    source = source.replace(old_block, new_block, 1)
    old_scanvi_block = """print("Training scANVI...")\nlvae = scvi.model.SCANVI.from_scvi_model(\n    vae, adata=adata_scvi, labels_key=REVIEWED_L2_COL, unlabeled_category="Unknown"\n)\nlvae.train(max_epochs=MAX_EPOCHS_SCANVI, batch_size=BATCH_SIZE, n_samples_per_label=2000)\nprint("  Training complete")\n\nlvae.save(OUTPUT_DIR / "scanvi_model", overwrite=True)\nprint("  Model saved")\n"""
    new_scanvi_block = """print("Training scANVI...")\nscanvi_model_path = OUTPUT_DIR / "scanvi_model" / "model.pt"\nif scanvi_model_path.exists():\n    print("  Loading existing scANVI model...")\n    lvae = scvi.model.SCANVI.load(str(OUTPUT_DIR / "scanvi_model"), adata=adata_scvi)\n    print("  Existing scANVI loaded")\nelse:\n    lvae = scvi.model.SCANVI.from_scvi_model(\n        vae, adata=adata_scvi, labels_key=CELLTYPE_L3_REFINED_COL, unlabeled_category="Unknown"\n    )\n    lvae.train(max_epochs=MAX_EPOCHS_SCANVI, batch_size=BATCH_SIZE, n_samples_per_label=2000, use_gpu=torch.cuda.is_available())\n    print("  Training complete")\n\n    lvae.save(OUTPUT_DIR / "scanvi_model", overwrite=True)\n    print("  Model saved")\n"""
    if old_scanvi_block not in source:
        raise RuntimeError("Could not find myeloid scANVI training block to replace for resume")
    source = source.replace(old_scanvi_block, new_scanvi_block, 1)
    return source


def main() -> None:
    assert_match_audit_clean(LINEAGE)
    input_h5ad = load_resolved_input(LINEAGE)
    os.environ.setdefault("JAX_PLATFORMS", "cpu")
    os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    source = build_resume_source(input_h5ad)
    exec_globals = {"__name__": "__main__", "__file__": str(BASE_SCRIPT)}
    exec(compile(source, str(BASE_SCRIPT), "exec"), exec_globals)
    render_review_qc(
        lineage=LINEAGE,
        final_h5ad=FINAL_H5AD,
        output_dir=OUTPUT_DIR,
        scanvi_latent_key="X_scanvi",
        reviewed_l2_col=REVIEWED_L2_COL,
        reviewed_l3_col=REVIEWED_L3_COL,
        pred_l2_col="scanvi_predictions",
        pred_prob_col="scanvi_confidence",
        override_flag_col=OVERRIDE_FLAG_COL,
        pre_l2_col=PRE_L2_COL,
        pre_l3_col=PRE_L3_COL,
        base_script_path=str(BASE_SCRIPT),
        base_input_h5ad=str(input_h5ad),
        base_output_reference="/home/h2048/data/py/0416/myeloid_validation_optimized_cpu_rerun",
    )


if __name__ == "__main__":
    main()
