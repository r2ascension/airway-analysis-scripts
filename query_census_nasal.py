#!/usr/bin/env python3
"""Query CELLxGENE Census for nasal/sinus human biopsy scRNA-seq datasets."""
import cellxgene_census
import pandas as pd
import tiledb
import numpy as np

# Custom config to handle S3 connectivity
config = {
    "vfs.s3.region": "us-west-2",
    "vfs.s3.connect_timeout_ms": "60000",
    "vfs.s3.request_timeout_ms": "120000",
    "vfs.s3.max_parallel_ops": "2",
    "vfs.s3.scheme": "https",
}

try:
    census = cellxgene_census.open_soma(
        census_version="2025-11-08",
        tiledb_config=config
    )
    print("Successfully opened census")

    # Get summary info (small tables, should work without S3 issues)
    summary = census['census_info']['summary']
    summary_df = summary.read().concat().to_pandas()
    print("\n=== Census Summary ===")
    print(summary_df.to_string())

    # Get organisms info
    organisms = census['census_info']['organisms']
    org_df = organisms.read().concat().to_pandas()
    print("\n=== Organisms ===")
    print(org_df.to_string())

except Exception as e:
    print(f"Error with TileDB config: {e}")

# Try alternative: just query the datasets table schema
try:
    census = cellxgene_census.open_soma(census_version="2025-11-08")
    datasets = census['census_info']['datasets']
    schema = datasets.schema
    print(f"\n=== Datasets Schema ===")
    print(schema)
except Exception as e:
    print(f"Error getting schema: {e}")
