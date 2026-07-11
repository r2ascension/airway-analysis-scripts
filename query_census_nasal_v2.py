#!/usr/bin/env python3
"""Query CELLxGENE Census for nasal/sinus datasets using get_obs() with tissue filters."""
import cellxgene_census
import pandas as pd
import numpy as np

print("Opening census...")
census = cellxgene_census.open_soma(census_version="2025-11-08")
print("Census opened successfully")

# Define nasal/sinus related tissue ontology terms
# UBERON ontology terms:
nasal_tissues = {
    "UBERON:0001705": "nasal cavity epithelium",
    "UBERON:0005384": "nasal cavity mucosa",
    "UBERON:0005386": "olfactory epithelium",
    "UBERON:0001764": "paranasal sinus",
    "UBERON:0001824": "ethmoid sinus",
    "UBERON:0001720": "nasal concha",
    "UBERON:0005385": "nasal mucosa",
    "UBERON:0001707": "nasal cavity",
    "UBERON:0001767": "maxillary sinus",
    "UBERON:0001885": "olfactory mucosa",
    "UBERON:0002278": "respiratory system epithelium",
    "UBERON:0001766": "frontal sinus",
    "UBERON:0001721": "sphenoidal sinus",
    "CL:0009081": "nasal epithelial cell",
    "CL:1001605": "nasal mucosa goblet cell",
}

# Build OR filter string for tissue ontology terms
tissue_filter = " || ".join([f"tissue_ontology_term_id == '{tid}'" for tid in nasal_tissues.keys()])
# Also add tissue_general filter
tissue_general_filter = " || ".join([f"tissue_general_ontology_term_id == '{tid}'" for tid in nasal_tissues.keys()])

full_filter = f"({tissue_filter}) || ({tissue_general_filter})"

print(f"\nTissue filter query string (partial): {full_filter[:200]}...")

try:
    # Use get_obs to query cells matching nasal/sinus tissues
    print("\nQuerying obs for matching cells...")
    obs_df = cellxgene_census.get_obs(
        census=census,
        organism="Homo sapiens",
        value_filter=full_filter,
        column_names=["dataset_id", "tissue_ontology_term_id", "tissue",
                       "tissue_general", "assay_ontology_term_id", "assay",
                       "cell_type_ontology_term_id", "cell_type",
                       "suspension_type", "disease_ontology_term_id", "disease",
                       "development_stage_ontology_term_id", "development_stage",
                       "donor_id", "sex"],
    )

    print(f"Found {len(obs_df)} cells matching nasal/sinus tissues")

    if len(obs_df) > 0:
        print(f"\nUnique dataset IDs: {obs_df['dataset_id'].nunique()}")
        print(f"\nUnique tissues: {obs_df['tissue'].unique()}")
        print(f"\nUnique tissue_general: {obs_df['tissue_general'].unique()}")
        print(f"\nUnique assays: {obs_df['assay'].unique()}")
        print(f"\nUnique suspension types: {obs_df['suspension_type'].unique()}")

        # Summarize by dataset
        print("\n=== Dataset Summary ===")
        for dataset_id, group in obs_df.groupby('dataset_id'):
            print(f"\nDataset: {dataset_id}")
            print(f"  Cells: {len(group)}")
            print(f"  Tissues: {group['tissue'].unique()}")
            print(f"  Tissue general: {group['tissue_general'].unique()}")
            print(f"  Assays: {group['assay'].unique()}")
            print(f"  Suspension types: {group['suspension_type'].unique()}")
            print(f"  Diseases: {group['disease'].unique()[:5]}")

    else:
        print("No cells found. Trying broader search with tissue_general text matching...")

        # Try text-based search in tissue_general
        text_filter = ("contains(tissue_general, 'nasal') || contains(tissue_general, 'sinus') || "
                       "contains(tissue_general, 'nose') || contains(tissue_general, 'olfactory') || "
                       "contains(tissue_general, 'turbinate') || contains(tissue_general, 'polyp')")

        obs_df2 = cellxgene_census.get_obs(
            census=census,
            organism="Homo sapiens",
            value_filter=text_filter,
            column_names=["dataset_id", "tissue", "tissue_general", "assay",
                          "cell_type", "suspension_type", "disease",
                          "donor_id"],
        )
        print(f"Found {len(obs_df2)} cells with text-matched nasal/sinus terms")

        if len(obs_df2) > 0:
            print(f"\nUnique tissues (general): {obs_df2['tissue_general'].unique()}")
            print(f"\nUnique assays: {obs_df2['assay'].unique()}")
            print(f"\nUnique dataset IDs: {obs_df2['dataset_id'].nunique()}")

        # Try using the uns lexicon
        print("\nTrying to identify tissue terms from uns metadata...")

except Exception as e:
    print(f"Error: {type(e).__name__}: {e}")
    import traceback
    traceback.print_exc()

census.close()
