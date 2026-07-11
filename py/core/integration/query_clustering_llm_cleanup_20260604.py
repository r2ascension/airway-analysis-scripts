#!/usr/bin/env python3
"""Python-native clustering + LLM screening pipeline for query/merged h5ad files.

Usage:
    python query_clustering_llm_cleanup_20260604.py \
        --input-h5ad /path/to/merged.h5ad --output-dir /path/to/output \
        --lineage-name bcell --latent-key X_scANVI_L2
"""

from __future__ import annotations
import argparse, json, os, re, sys, time
from pathlib import Path
import anndata as ad, numpy as np, pandas as pd, scanpy as sc

LLM_MODEL = os.environ.get("STANDARDIZE_LLM_MODEL", "deepseek-chat")

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--input-h5ad", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--lineage-name", required=True)
    p.add_argument("--latent-key", default="X_scANVI_L2")
    p.add_argument("--leiden-resolution", type=float, default=0.8)
    p.add_argument("--top-n-deg", type=int, default=30)
    p.add_argument("--min-cluster-size", type=int, default=50)
    p.add_argument("--skip-enrichment", action="store_true")
    p.add_argument("--skip-llm", action="store_true")
    p.add_argument("--fast", action="store_true", help="Use t-test instead of Wilcoxon for DEG (much faster)")
    p.add_argument("--annot-only", action="store_true", help="Skip DEG entirely, use only annotation profiles")
    p.add_argument("--force", action="store_true")
    return p.parse_args()

def run_leiden(adata, latent_key, resolution):
    col = f"leiden_query_{resolution}"
    if latent_key in adata.obsm:
        n_dims = adata.obsm[latent_key].shape[1]
        sys.stdout.write(f"[cluster] {latent_key} ({n_dims} dims)\n"); sys.stdout.flush()
        sc.pp.neighbors(adata, use_rep=latent_key, n_neighbors=30, random_state=42)
    else:
        sys.stdout.write(f"[cluster] {latent_key} not found, using PCA\n"); sys.stdout.flush()
        sc.pp.neighbors(adata, n_pcs=30, random_state=42)
    sc.tl.leiden(adata, resolution=resolution, random_state=42, key_added=col)
    clusters = adata.obs[col].astype(str)
    n = clusters.nunique()
    sys.stdout.write(f"[cluster] resolution={resolution}: {n} clusters\n"); sys.stdout.flush()
    for c in sorted(clusters.unique(), key=int):
        nc = (clusters == c).sum()
        sys.stdout.write(f"  c{c}: {nc} cells ({nc/len(clusters)*100:.1f}%)\n")
    sys.stdout.flush()
    return clusters

def run_deg(adata, clusters, cluster_col, top_n=30, min_size=50, fast=False):
    method = "t-test" if fast else "wilcoxon"
    results = {}
    for cid in sorted(clusters.unique(), key=int):
        nc = (clusters == cid).sum()
        if nc < min_size:
            sys.stdout.write(f"[deg] skip c{cid}: {nc} cells < {min_size}\n"); sys.stdout.flush()
            continue
        sys.stdout.write(f"[deg] c{cid} vs rest ({nc} cells)...\n"); sys.stdout.flush()
        adata.obs["_tmp"] = clusters.map(lambda x, c=cid: f"c{c}" if x == c else "rest").astype("category")
        sc.tl.rank_genes_groups(adata, groupby="_tmp", groups=[f"c{cid}"], reference="rest",
                                method=method, n_genes=min(top_n*3, adata.n_vars), pts=True)
        deg = sc.get.rank_genes_groups_df(adata, group=f"c{cid}")
        deg["cluster_id"] = cid; deg["n_focal"] = nc; deg["n_rest"] = adata.n_obs - nc
        results[cid] = deg[deg["pvals_adj"] < 0.05].head(top_n)
        del adata.obs["_tmp"]
    return results

def build_records(adata, clusters, deg_results, lineage_name):
    records = []
    for cid in sorted(clusters.unique(), key=int):
        nc = (clusters == cid).sum()
        deg = deg_results.get(cid)
        # Annotation summary
        anno_lines = [f"Cluster {cid}: {nc} cells"]
        for col in adata.obs.columns:
            lc = col.lower()
            if any(kw in lc for kw in ["cell_type", "annotation", "label", "l2", "l3", "schpl_pred", "scanvi"]):
                if col != clusters.name and str(adata.obs[col].dtype) in ("category", "object"):
                    vc = adata.obs.loc[clusters == cid, col].value_counts().head(6)
                    if len(vc) > 0:
                        anno_lines.append(f"  {col}: {dict(vc)}")
        anno_text = "\n".join(anno_lines[:10])
        # DEG text
        if deg is not None and len(deg) > 0:
            deg_sorted = deg.iloc[deg["logfoldchanges"].abs().argsort()[::-1]]
            deg_lines = ["Top DEGs:"]
            for _, row in deg_sorted.head(8).iterrows():
                d = "UP" if row["logfoldchanges"] > 0 else "DOWN"
                deg_lines.append(f"  {row['names']}: log2FC={row['logfoldchanges']:.2f} padj={row['pvals_adj']:.2e} {d}")
            deg_text = "\n".join(deg_lines)
        else:
            deg_text = "Insufficient cells for DEG."
        records.append({
            "record_id": f"query_{cid}", "record_label": f"cluster_{cid}_vs_rest",
            "annotation_label": f"Query_Cluster_{cid}", "lineage": lineage_name,
            "n_cells": nc, "primary_text": f"{anno_text}\n\n{deg_text}",
            "supporting_text": "", "biological_signal_class": "", "outlier_flag": "",
            "discovery_flag": "", "confidence": "", "short_call": "", "evidence_summary": "",
        })
    return pd.DataFrame(records)

def build_prompt(records_df, lineage_name):
    prompt = f"""你是单细胞转录组和细胞类型注释专家。对{lineage_name}谱系的每个查询簇进行分类。

对每个簇输出JSON: {{"record_id":"query_X","biological_signal_class":"aligned_state|potential_discovery|likely_outlier|mixed_or_uncertain","outlier_flag":"yes|no","discovery_flag":"yes|no","confidence":"high|medium|low","short_call":"简短中文判断","evidence_summary":"中文总结"}}

分类: aligned_state=与已知marker一致无异常, potential_discovery=有意义的候选新状态, likely_outlier=污染/双细胞/应激/噪音, mixed_or_uncertain=证据不足或矛盾

"""
    for _, row in records_df.iterrows():
        prompt += f"\n=== {row['record_id']} | {row['annotation_label']} | {row['n_cells']} cells ===\n{row['primary_text'][:2000]}\n"
    prompt += "\n为每个簇返回一个JSON对象，用换行分隔。只返回JSON。"
    return prompt

def call_llm(prompt):
    import urllib.request
    api_key = os.environ.get("DEEPSEEK_API_KEY", "")
    if not api_key:
        raise RuntimeError("DEEPSEEK_API_KEY not set")
    data = json.dumps({"model": LLM_MODEL, "messages": [
        {"role": "system", "content": "You are a single-cell biologist. Return only valid JSON."},
        {"role": "user", "content": prompt},
    ], "temperature": 0.1, "max_tokens": 4096}).encode()
    req = urllib.request.Request("https://api.deepseek.com/v1/chat/completions", data=data,
        headers={"Content-Type": "application/json", "Authorization": f"Bearer {api_key}"})
    for attempt in range(3):
        try:
            with urllib.request.urlopen(req, timeout=120) as resp:
                return json.loads(resp.read())["choices"][0]["message"]["content"]
        except Exception as e:
            sys.stdout.write(f"[llm] retry {attempt+1}/3: {e}\n"); sys.stdout.flush()
            if attempt < 2: time.sleep(2**attempt)
    raise RuntimeError("LLM failed after 3 attempts")

def parse_llm(text):
    text = re.sub(r"```json\s*", "", text); text = re.sub(r"```\s*", "", text)
    try:
        parsed = json.loads(text)
        return parsed if isinstance(parsed, list) else [parsed]
    except:
        pass
    records = []
    for line in text.strip().split("\n"):
        line = line.strip()
        if line.startswith("{") and line.endswith("}"):
            try: records.append(json.loads(line))
            except: pass
    return records

def run_llm(records_df, lineage_name, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    all_records = []
    for batch_start in range(0, len(records_df), 10):
        batch = records_df.iloc[batch_start:batch_start+10]
        batch_num = batch_start // 10
        sys.stdout.write(f"[llm] batch {batch_num+1}: {len(batch)} clusters ({batch_start}..{batch_start+len(batch)-1})\n"); sys.stdout.flush()
        prompt = build_prompt(batch, lineage_name)
        (output_dir / f"llm_prompt_batch_{batch_num}.txt").write_text(prompt)
        response = call_llm(prompt)
        (output_dir / f"llm_response_batch_{batch_num}.txt").write_text(response)
        recs = parse_llm(response)
        sys.stdout.write(f"[llm]   parsed {len(recs)} records\n"); sys.stdout.flush()
        all_records.extend(recs)
        time.sleep(0.5)
    llm_df = pd.DataFrame(all_records)
    if "record_id" in llm_df.columns:
        for col in llm_df.columns:
            if col in records_df.columns and col != "record_id":
                records_df[col] = records_df["record_id"].map(dict(zip(llm_df["record_id"], llm_df[col]))).fillna(records_df[col])
    return records_df

def write_outputs(output_dir, adata, clusters, cluster_col, deg_results, records_df):
    rdir = output_dir / "reports" / "choir"; rdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"cell": adata.obs_names.astype(str), "cluster_id": clusters.astype(str).values}).to_csv(rdir / "choir_clusters.csv", index=False)
    sys.stdout.write(f"[output] choir_clusters.csv ({len(clusters)} cells)\n"); sys.stdout.flush()
    for cid, deg in deg_results.items():
        d = rdir / f"ofa_{cid}"; d.mkdir(parents=True, exist_ok=True)
        deg.to_csv(d / "markers.csv", index=False)
    records_df.to_csv(output_dir / "reports" / "llm_choir_discovery_screen.tsv", sep="\t", index=False)
    sys.stdout.write(f"[output] llm_choir_discovery_screen.tsv ({len(records_df)} records)\n"); sys.stdout.flush()
    adata.obs[cluster_col] = clusters.astype(str).values
    adata.write_h5ad(output_dir / "query_clustered.h5ad")
    sys.stdout.write(f"[output] query_clustered.h5ad\n"); sys.stdout.flush()

def main():
    args = parse_args()
    input_h5ad = Path(args.input_h5ad); output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    cluster_col = f"leiden_query_{args.leiden_resolution}"
    screen_tsv = output_dir / "reports" / "llm_choir_discovery_screen.tsv"
    if screen_tsv.exists() and not args.force:
        sys.stdout.write(f"[pipeline] Already done: {output_dir}\n"); return

    sys.stdout.write(f"[pipeline] Loading {input_h5ad}\n"); sys.stdout.flush()
    adata = ad.read_h5ad(input_h5ad)
    sys.stdout.write(f"[pipeline] {adata.n_obs} cells x {adata.n_vars} genes, obsm={list(adata.obsm.keys())}\n"); sys.stdout.flush()

    sys.stdout.write("[pipeline] === Stage 1: Leiden ===\n"); sys.stdout.flush()
    clusters = run_leiden(adata, args.latent_key, args.leiden_resolution)

    if args.annot_only:
        sys.stdout.write("[pipeline] === Stage 2: DEG (SKIPPED --annot-only) ===\n"); sys.stdout.flush()
        deg_results = {}
    else:
        sys.stdout.write("[pipeline] === Stage 2: DEG ===\n"); sys.stdout.flush()
        deg_results = run_deg(adata, clusters, cluster_col, args.top_n_deg, args.min_cluster_size, fast=args.fast)
        sys.stdout.write(f"[pipeline] DEG done: {len(deg_results)} clusters\n"); sys.stdout.flush()

    sys.stdout.write("[pipeline] === Stage 3: Records ===\n"); sys.stdout.flush()
    records_df = build_records(adata, clusters, deg_results, args.lineage_name)
    sys.stdout.write(f"[pipeline] {len(records_df)} records\n"); sys.stdout.flush()

    if not args.skip_llm:
        sys.stdout.write("[pipeline] === Stage 4: LLM ===\n"); sys.stdout.flush()
        records_df = run_llm(records_df, args.lineage_name, output_dir)

    sys.stdout.write("[pipeline] === Stage 5: Outputs ===\n"); sys.stdout.flush()
    write_outputs(output_dir, adata, clusters, cluster_col, deg_results, records_df)
    sys.stdout.write(f"[pipeline] DONE: {output_dir}\n"); sys.stdout.flush()

if __name__ == "__main__":
    main()
