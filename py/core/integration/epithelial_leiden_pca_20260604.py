#!/usr/bin/env python3
"""Epithelial Leiden clustering with PCA pre-reduction for memory efficiency.

454K cells x 100-dim latent -> PCA to 30 dims -> neighbors(n=15) -> Leiden.
This avoids the O(n*d*k) neighbor computation on the full 100-dim space.
"""
import anndata as ad, scanpy as sc, pandas as pd, numpy as np
import sys, os, json, re, time, urllib.request
from pathlib import Path
from sklearn.decomposition import PCA

API_KEY = os.environ.get("DEEPSEEK_API_KEY", "")
H5AD = "data/py/20260604/legacy_h5ads/epithelial_legacy.h5ad"
OUT_DIR = Path("data/py/20260604/epithelial_query_cleaned_20260604/py_pipeline")
SCREEN_TSV = OUT_DIR / "reports" / "llm_choir_discovery_screen.tsv"

if SCREEN_TSV.exists():
    print("[skip] Already done"); sys.exit(0)

OUT_DIR.mkdir(parents=True, exist_ok=True)
(OUT_DIR / "reports" / "choir").mkdir(parents=True, exist_ok=True)

# 1. Load
sys.stdout.write(f"[load] {H5AD}\n"); sys.stdout.flush()
adata = ad.read_h5ad(H5AD)
sys.stdout.write(f"[load] {adata.n_obs} cells x {adata.n_vars} genes\n"); sys.stdout.flush()

# 2. PCA on latent
latent_key = "X_scanvi_fine"
X = adata.obsm[latent_key]
sys.stdout.write(f"[pca] {X.shape[1]} dims -> 30 PCs...\n"); sys.stdout.flush()
pca = PCA(n_components=30, random_state=42)
adata.obsm["X_pca30"] = pca.fit_transform(X)
sys.stdout.write(f"[pca] variance explained: {pca.explained_variance_ratio_.sum():.3f}\n"); sys.stdout.flush()

# 3. Neighbors (lighter: n_neighbors=15)
sys.stdout.write("[neighbors] computing (n_neighbors=15)...\n"); sys.stdout.flush()
sc.pp.neighbors(adata, use_rep="X_pca30", n_neighbors=15, random_state=42)
sys.stdout.write("[neighbors] done\n"); sys.stdout.flush()

# 4. Leiden
sys.stdout.write("[leiden] clustering resolution=0.8...\n"); sys.stdout.flush()
sc.tl.leiden(adata, resolution=0.8, random_state=42, key_added="leiden_query_0.8")
clusters = adata.obs["leiden_query_0.8"].astype(str)
n_clusters = clusters.nunique()
sys.stdout.write(f"[leiden] {n_clusters} clusters\n"); sys.stdout.flush()
for c in sorted(clusters.unique(), key=int):
    nc = (clusters == c).sum()
    sys.stdout.write(f"  c{c}: {nc} ({nc/len(clusters)*100:.1f}%)\n")
sys.stdout.flush()

# 5. Records
sys.stdout.write("[records] building...\n"); sys.stdout.flush()
records = []
for cid in sorted(clusters.unique(), key=int):
    nc = (clusters == cid).sum()
    mask = clusters == cid
    lines = [f"Cluster {cid}: {nc} cells"]
    for col in adata.obs.columns:
        lc = col.lower()
        if any(kw in lc for kw in ["cell_type", "annotation", "label", "l2", "l3", "scanvi"]):
            if col != "leiden_query_0.8" and str(adata.obs[col].dtype) in ("category", "object", "bool"):
                vc = adata.obs.loc[mask, col].value_counts().head(8)
                if len(vc) > 0:
                    lines.append(f"  {col}: {dict(vc)}")
    records.append(dict(
        record_id=f"query_{cid}", record_label=f"cluster_{cid}_vs_rest",
        annotation_label=f"Epithelial_Cluster_{cid}", lineage="epithelial",
        n_cells=nc, primary_text="\n".join(lines[:12]),
        supporting_text="", biological_signal_class="", outlier_flag="",
        discovery_flag="", confidence="", short_call="", evidence_summary="",
    ))
rec_df = pd.DataFrame(records)
sys.stdout.write(f"[records] {len(rec_df)}\n"); sys.stdout.flush()

# 6. LLM
sys.stdout.write("[llm] screening...\n"); sys.stdout.flush()
all_llm = []
for bs in range(0, len(rec_df), 10):
    batch = rec_df.iloc[bs:bs+10]
    prompt = (
        "你是单细胞转录组和细胞类型注释专家。对epithelial谱系的每个查询簇进行分类。\n\n"
        "对每个簇输出JSON: {record_id, biological_signal_class(aligned_state|potential_discovery|"
        "likely_outlier|mixed_or_uncertain), outlier_flag(yes|no), discovery_flag(yes|no), "
        "confidence(high|medium|low), short_call, evidence_summary}\n\n"
    )
    for _, row in batch.iterrows():
        prompt += f"=== {row['record_id']} | {row['annotation_label']} | {row['n_cells']} cells ===\n"
        prompt += f"{row['primary_text'][:2000]}\n\n"
    prompt += "为每个簇返回一个JSON对象，用换行分隔。只返回JSON。"

    data = json.dumps({"model": "deepseek-chat", "messages": [
        {"role": "system", "content": "You are a single-cell biologist. Return valid JSON only."},
        {"role": "user", "content": prompt},
    ], "temperature": 0.1, "max_tokens": 4096}).encode()

    for attempt in range(3):
        try:
            req = urllib.request.Request(
                "https://api.deepseek.com/v1/chat/completions", data=data,
                headers={"Content-Type": "application/json", "Authorization": f"Bearer {API_KEY}"})
            with urllib.request.urlopen(req, timeout=180) as resp:
                resp_text = json.loads(resp.read())["choices"][0]["message"]["content"]
            break
        except Exception as e:
            sys.stdout.write(f"[llm] retry {attempt+1}: {e}\n"); sys.stdout.flush()
            if attempt < 2: time.sleep(2)

    resp_text = re.sub(r"```json\s*", "", resp_text)
    resp_text = re.sub(r"```\s*", "", resp_text)
    recs = []
    try:
        parsed = json.loads(resp_text); recs = parsed if isinstance(parsed, list) else [parsed]
    except Exception:
        for line in resp_text.strip().split("\n"):
            line = line.strip()
            if line.startswith("{") and line.endswith("}"):
                try: recs.append(json.loads(line))
                except: pass
    all_llm.extend(recs)
    sys.stdout.write(f"[llm] batch {bs//10+1}: {len(recs)} records\n"); sys.stdout.flush()
    time.sleep(0.3)

# 7. Merge and write
llm_df = pd.DataFrame(all_llm)
if "record_id" in llm_df.columns:
    for col in llm_df.columns:
        if col in rec_df.columns and col != "record_id":
            rec_df[col] = rec_df["record_id"].map(
                dict(zip(llm_df["record_id"], llm_df[col]))
            ).fillna(rec_df[col])

pd.DataFrame({
    "cell": adata.obs_names.astype(str),
    "cluster_id": clusters.astype(str).values,
}).to_csv(OUT_DIR / "reports" / "choir" / "choir_clusters.csv", index=False)

rec_df.to_csv(SCREEN_TSV, sep="\t", index=False)

n_outliers = (rec_df["outlier_flag"] == "yes").sum()
n_disc = (rec_df["discovery_flag"] == "yes").sum()
sys.stdout.write(f"[done] {SCREEN_TSV}\n"); sys.stdout.flush()
sys.stdout.write(f"[summary] {n_clusters} clusters, {n_outliers} outliers, {n_disc} discoveries\n"); sys.stdout.flush()
