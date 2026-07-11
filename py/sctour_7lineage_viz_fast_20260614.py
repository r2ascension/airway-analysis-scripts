#!/usr/bin/env python3
"""scTour viz v2 — fast: boxplots + cross-tissue panels only (no UMAP compute)."""
import scanpy as sc, numpy as np, pandas as pd, json, pathlib, sys, time
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = pathlib.Path('/home/h2048/data/py/20260614/sctour_7lineage')
VIZ = BASE / 'viz'; VIZ.mkdir(parents=True, exist_ok=True)

TISSUES = ['nose','sinus','respiratory airway','lung parenchyma','all']
TS = {'nose':'Nose','sinus':'Sinus','respiratory airway':'Airway','lung parenchyma':'Lung','all':'All'}
LL = {'bcell':'B','endothelial':'Endo','epithelial':'Epi','fibroblast':'Fibro','myeloid':'Myel','smc':'SMC','tnk':'TNK'}
L7 = ['bcell','endothelial','epithelial','fibroblast','myeloid','smc','tnk']

def ct(adata):
    for k in ['cell_type_L4','cell_type_L3','cell_type_L2']:
        if k in adata.obs: return k
    return adata.obs.columns[0]

def load(p):
    try: return sc.read_h5ad(str(p))
    except: return None

def short(s,n): return s[:n] if len(s)>n else s

# ═══ PER-RUN BOXPLOT ONLY ═══
print("PHASE 1: per-run boxplots", flush=True)
for L in L7:
    (VIZ/L).mkdir(exist_ok=True)
    for T in TISSUES:
        h5 = BASE/L/T/f'{L}_{T.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        ad = load(h5)
        if ad is None or ad.n_obs<30: continue
        ck = ct(ad)
        n_ct = ad.obs[ck].nunique()
        if n_ct<2: continue

        order = ad.obs.groupby(ck,observed=False)['sctour_ptime'].median().sort_values().index
        ad.obs[ck] = pd.Categorical(ad.obs[ck],categories=order,ordered=True)

        fig,ax=plt.subplots(figsize=(max(5,n_ct*0.3),3.5))
        bp=ad.obs.boxplot(column='sctour_ptime',by=ck,ax=ax,rot=45,fontsize=5,grid=False,patch_artist=True,return_type='dict')
        for i,p in enumerate(bp['sctour_ptime']['boxes']): p.set_facecolor(plt.cm.tab20(i%20)); p.set_alpha(0.6)
        ax.set_title(f'{LL[L]} {TS[T]} (n={ad.n_obs})'); ax.set_xlabel(''); fig.suptitle('')
        fig.tight_layout()
        fig.savefig(str(VIZ/L/f'{T.replace(" ","_")}_boxplot.png'),dpi=100,bbox_inches='tight')
        plt.close(fig)
    print(f'  {L}: {len(list((VIZ/L).glob("*boxplot*")))} boxplots', flush=True)

# ═══ CROSS-TISSUE PER LINEAGE ═══
print("\nPHASE 2: cross-tissue per lineage", flush=True)
for L in L7:
    data = {}
    for T in TISSUES:
        h5 = BASE/L/T/f'{L}_{T.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        ad = load(h5)
        if ad is None: continue
        data[T] = ad
    if len(data)<2: continue

    # A: histogram overlay
    fig,ax=plt.subplots(figsize=(9,4))
    for i,(T,ad) in enumerate(data.items()):
        ax.hist(ad.obs.sctour_ptime,bins=40,alpha=0.35,density=True,color=plt.cm.Set2(i/len(data)),label=f'{TS[T]} (n={ad.n_obs:,})')
    ax.set_xlabel('Pseudotime'); ax.set_ylabel('Density')
    ax.set_title(f'{L}: Pseudotime by Tissue'); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(str(VIZ/L/'hist_by_tissue.png'),dpi=120,bbox_inches='tight'); plt.close(fig)

    # B: heatmap celltypes × tissues
    all_cts = set(); meds = {}
    for T,ad in data.items():
        ck = ct(ad)
        m = ad.obs.groupby(ck,observed=False)['sctour_ptime'].median()
        meds[T] = m; all_cts.update(m.index)
    all_cts = sorted(all_cts, key=lambda c: np.nanmean([meds[t].get(c,np.nan) for t in data]), reverse=True)
    tlist = [t for t in TISSUES if t in data]
    mat = np.full((len(all_cts),len(tlist)), np.nan)
    for j,t in enumerate(tlist):
        for i,c in enumerate(all_cts): mat[i,j] = meds[t].get(c,np.nan)

    fig,ax=plt.subplots(figsize=(max(5,len(tlist)*1.3), max(4,len(all_cts)*0.28)))
    im=ax.imshow(mat,aspect='auto',cmap='RdYlBu_r',vmin=0,vmax=1)
    ax.set_xticks(range(len(tlist))); ax.set_xticklabels([TS[t] for t in tlist],rotation=45,ha='right')
    ax.set_yticks(range(len(all_cts))); ax.set_yticklabels([short(c,35) for c in all_cts],fontsize=5.5)
    plt.colorbar(im,ax=ax,label='Median Ptime')
    for i in range(len(all_cts)):
        for j in range(len(tlist)):
            if not np.isnan(mat[i,j]):
                ax.text(j,i,f'{mat[i,j]:.2f}',ha='center',va='center',fontsize=4.5,color='white' if mat[i,j]<0.3 or mat[i,j]>0.7 else 'black')
    ax.set_title(f'{L}: Cell Type × Tissue Pseudotime')
    fig.tight_layout(); fig.savefig(str(VIZ/L/'heatmap_ct_tissue.png'),dpi=150,bbox_inches='tight'); plt.close(fig)
    print(f'  {L}: {len(data)} tissues, {len(all_cts)} CTs', flush=True)

# ═══ GLOBAL ═══
print("\nPHASE 3: global summary", flush=True)
rows=[]
for L in L7:
    for T in TISSUES:
        h5 = BASE/L/T/f'{L}_{T.replace(" ","_")}_sctour.h5ad'
        if not h5.exists(): continue
        ad = load(h5); 
        if ad is None: continue
        ck = ct(ad)
        for c in ad.obs[ck].unique():
            s=ad.obs[ad.obs[ck]==c]['sctour_ptime']
            rows.append({'lineage':L,'tissue':T,'cell_type':str(c),'n':int(len(s)),'median':round(float(s.median()),4),'mean':round(float(s.mean()),4)})
df=pd.DataFrame(rows)
df.to_csv(VIZ/'global_summary.csv',index=False)
print(f'  {len(df)} rows', flush=True)

# Lineage × Tissue mean heatmap
lm = df.groupby(['lineage','tissue'])['mean'].mean().unstack()
lm = lm.reindex(index=L7, columns=[t for t in TISSUES if t in lm.columns])
fig,ax=plt.subplots(figsize=(7,5))
im=ax.imshow(lm.values,aspect='auto',cmap='RdYlBu_r',vmin=0,vmax=1)
ax.set_xticks(range(len(lm.columns))); ax.set_xticklabels([TS.get(c,c) for c in lm.columns],rotation=45,ha='right')
ax.set_yticks(range(len(lm.index))); ax.set_yticklabels([LL[l] for l in lm.index])
for i in range(len(lm.index)):
    for j in range(len(lm.columns)):
        v=lm.values[i,j]
        if not np.isnan(v): ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=9,color='white' if v<0.3 or v>0.7 else 'black')
plt.colorbar(im,ax=ax,label='Mean Ptime')
ax.set_title('Global: Lineage × Tissue Mean Pseudotime')
fig.tight_layout(); fig.savefig(str(VIZ/'global_heatmap.png'),dpi=150,bbox_inches='tight'); plt.close(fig)

print(f"\nDONE — {VIZ}")
