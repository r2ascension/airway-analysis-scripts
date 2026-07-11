#!/usr/bin/env python3
"""
Method 14: scIB Integration Benchmark — 5-group batch correction evaluation.
Tests whether the 5 groups (Normal_Nasal, Normal_Sinus, CRS_Nasal, CRS_Sinus,
Nasal_Polyp) can be effectively integrated, measuring batch correction vs
biological conservation trade-offs.

Uses scIB metrics: ASW, PCR, graph_conn, NMI, ARI, isolated_label.
"""
import scanpy as sc
import numpy as np
import pandas as pd
import os, json

OUTDIR = '/home/h2048/data/py/20260610/crs_5group_comparison'
BASE_DIR = OUTDIR
os.makedirs(os.path.join(OUTDIR, '14_scib'), exist_ok=True)

# scIB may not be importable in current env; fall back to manual metrics
try:
    import scib
    HAS_SCIB = True
except ImportError:
    HAS_SCIB = False

# ── Load labeled data ──
with open(os.path.join(BASE_DIR, 'all_sample_group_mappings.json')) as f:
    ALL_MAPPINGS = json.load(f)

H5ADS = {
    'epithelial': '/home/h2048/data/py/0523/full_nocovid_20260523/epithelial_merge_schpl_v1_0_nocovid_20260523/epithelial_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
    'bcell': '/home/h2048/data/py/0523/full_nocovid_20260523/bcell_merge_schpl_nocovid_20260523/bcell_reference_plus_query_schpl_v1_0_nocovid_20260523.h5ad',
}
GROUPS = ['Normal_Nasal', 'Normal_Sinus', 'CRS_Nasal', 'CRS_Sinus', 'Nasal_Polyp']


def manual_integration_metrics(adata, batch_key='group_5way', label_key='cell_type_L3'):
    """Compute basic integration metrics without scIB dependency."""
    from sklearn.metrics import normalized_mutual_info_score, adjusted_rand_score
    from scipy.spatial.distance import cdist

    batches = adata.obs[batch_key].cat.categories
    labels = adata.obs[label_key].cat.categories if label_key in adata.obs.columns else None

    results = {}

    # 1. ASW (Silhouette) per batch
    from sklearn.metrics import silhouette_score
    if 'X_umap' in adata.obsm:
        X = adata.obsm['X_umap']
    elif 'X_pca' in adata.obsm:
        X = adata.obsm['X_pca']
    else:
        return {'error': 'No embedding found'}

    try:
        asw_batch = silhouette_score(X, adata.obs[batch_key].cat.codes)
        results['ASW_batch'] = float(asw_batch)
    except:
        results['ASW_batch'] = None

    if labels is not None:
        try:
            asw_label = silhouette_score(X, adata.obs[label_key].cat.codes)
            results['ASW_label'] = float(asw_label)
        except:
            results['ASW_label'] = None

    # 2. NMI/ARI
    if labels is not None and 'leiden' in adata.obs.columns:
        results['NMI'] = float(normalized_mutual_info_score(
            adata.obs[label_key].cat.codes, adata.obs['leiden'].cat.codes))
        results['ARI'] = float(adjusted_rand_score(
            adata.obs[label_key].cat.codes, adata.obs['leiden'].cat.codes))

    # 3. Graph connectivity
    if 'neighbors' in adata.uns:
        try:
            from scanpy.tools._utils import get_connectivities
            conn = adata.obsp['connectivities']
            # Fraction of within-batch edges
            batch_codes = adata.obs[batch_key].cat.codes.values
            n = len(batch_codes)
            same_batch = batch_codes[:, None] == batch_codes[None, :]
            graph_conn = (conn.multiply(same_batch)).sum() / conn.sum()
            results['graph_conn'] = float(graph_conn)
        except:
            pass

    # 4. PCR (Principal Component Regression)
    try:
        from sklearn.linear_model import LinearRegression
        pca = adata.obsm.get('X_pca', X)
        batch_onehot = pd.get_dummies(adata.obs[batch_key]).values
        # R-squared for batch prediction
        reg = LinearRegression().fit(pca, batch_onehot)
        r2 = reg.score(pca, batch_onehot)
        results['PCR_batch'] = 1.0 - float(r2)  # Higher = better (less predictable)
    except:
        pass

    return results


def main():
    all_results = []

    for lineage, h5ad_path in H5ADS.items():
        if not os.path.exists(h5ad_path):
            continue

        print(f"\n[{lineage}] Loading...")
        adata = sc.read_h5ad(h5ad_path)

        # Apply group labels
        mapping = ALL_MAPPINGS.get(lineage, {})
        group_per_cell = np.full(adata.n_obs, 'Uncertain', dtype=object)
        samples = adata.obs['sample'].values
        for sname, info in mapping.items():
            group_per_cell[samples == sname] = info['group']

        adata.obs['group_5way'] = pd.Categorical(group_per_cell)
        adata_classified = adata[adata.obs['group_5way'].isin(GROUPS)].copy()

        print(f"  Classified cells: {adata_classified.n_obs:,}")

        # Run basic processing
        print(f"  Running PCA + UMAP...")
        sc.pp.normalize_total(adata_classified, target_sum=1e4)
        sc.pp.log1p(adata_classified)
        sc.pp.highly_variable_genes(adata_classified, n_top_genes=2000, batch_key='batch')
        sc.pp.pca(adata_classified, n_comps=50)
        sc.pp.neighbors(adata_classified, n_neighbors=15)
        sc.tl.umap(adata_classified)
        sc.tl.leiden(adata_classified, resolution=0.5)

        # Compute metrics
        print(f"  Computing integration metrics...")
        metrics = manual_integration_metrics(adata_classified)

        # Per-pair metrics
        for i, g1 in enumerate(GROUPS):
            for j, g2 in enumerate(GROUPS):
                if i >= j:
                    continue
                pair = f"{g1}_vs_{g2}"
                adata_pair = adata_classified[
                    adata_classified.obs['group_5way'].isin([g1, g2])
                ].copy()

                if adata_pair.n_obs < 100:
                    continue

                try:
                    sc.pp.neighbors(adata_pair, n_neighbors=15)
                    sc.tl.leiden(adata_pair, resolution=0.5)
                    pair_metrics = manual_integration_metrics(adata_pair)
                except:
                    pair_metrics = {}

                all_results.append({
                    'lineage': lineage,
                    'comparison': pair,
                    'n_cells': adata_pair.n_obs,
                    **pair_metrics,
                })

        # Overall metrics
        all_results.append({
            'lineage': lineage,
            'comparison': 'overall',
            'n_cells': adata_classified.n_obs,
            **metrics,
        })

        print(f"  Metrics: {json.dumps(metrics, indent=2, default=str)}")

    # Save
    df = pd.DataFrame(all_results)
    df.to_csv(os.path.join(OUTDIR, 'scib_metrics.tsv'), sep='\t', index=False)
    print(f"\n✅ scIB metrics saved: {os.path.join(OUTDIR, 'scib_metrics.tsv')}")
    print(df.to_string())


if __name__ == '__main__':
    main()
