#!/usr/bin/env python
# coding: utf-8

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import scrublet as scr
import scirpy as ir
#from vpolo.alevin import parser # to parse alevin output
import matplotlib.pyplot as plt
import seaborn as sns

import statsmodels.api as sm
import statsmodels.stats.multitest as multi

from scipy.stats import mannwhitneyu

seed = 0
np.random.seed(seed)

import matplotlib as mpl
mpl.rcParams['figure.facecolor'] = (1,1,1,1)
mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42

sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, color_map='viridis', transparent=False, frameon=False)  # low dpi (dots per inch) yields small inline figures

import matplotlib as mpl
# 2 lines below solved the facecolor problem.
# mpl.rcParams['figure.facecolor'] = 'white'
mpl.rcParams['figure.facecolor'] = (1,1,1,1)
sc.settings.autosave = True
sc.logging.print_header()

version = '250729_GSE173351_rev2'

results_file = '../scanpy/{}/res.h5ad'.format(version)
results_raw_file = '../scanpy/{}/res.raw.h5ad'.format(version)
results_Treg_file = '../scanpy/{}/res_Treg.h5ad'.format(version)
results_file_cellxgene = '../scanpy/{}/res.cxg.h5ad'.format(version)
results_Treg_file_cellxgene = '../scanpy/{}/res_Treg.cxg.h5ad'.format(version)

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)

sc.settings.figdir = '../scanpy/{}/graph'.format(version)
sc.settings.cachedir = '../scanpy/{}/cache'.format(version)
# %config InlineBackend.figure_format = 'retina'

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)
os.makedirs(sc.settings.figdir, exist_ok=True)

df_samples = pd.read_csv('../data/GSE173351/GSE176021_series_matrix.txt.gz', sep='\t', skiprows=32, index_col=0).T
df_samples.head()

d = df_samples['!Sample_characteristics_ch1']
d.columns = ['patientid', 'cell type', 'status']
for col in d.columns:
    d[col] = [x.split(': ')[1] for x in d[col]]
df_samples = pd.concat([df_samples, d], axis=1)
df_samples['site'] = df_samples['!Sample_source_name_ch1']
print(df_samples['site'].unique())

df_samples = df_samples[~df_samples.index.str.contains('MANA')]
df_samples = df_samples[~df_samples.index.str.contains('Flu')]

df_meta = pd.read_csv('/home/yy693/pi_hafler/Osaka/drSaito/data/GSE173351/GSE176021_CD3_annotations.csv')
df_meta.index = df_meta['barcode'].str.replace(':', '_').str.replace('-', '_')
df_meta = df_meta['CellType']

adata_ours = sc.read('../scanpy/230131/res.h5ad')
adata_ours = adata_ours.raw.to_adata()
adata_ours.obs['Site'] = adata_ours.obs['Site'].astype(str).str.replace('Tumor', 'tumor').str.replace('Meta', 'meta')

tissue = 'LN'

list_adata = []

for pos,row in df_samples[df_samples['site']==tissue].iterrows():
    a = sc.read_10x_mtx(f'../data/GSE173351/{pos}')
    a.obs['id'] = pos
    a.obs['site'] = row['site']
    a.obs['patientid'] = row['patientid']
    a.obs['status'] = row['status']
    a.obs.index = a.obs['id'] + '_' + a.obs.index
    a.obs.index = a.obs.index.str.replace('-', '_')

    list_adata.append(a)

adata_ex = sc.concat(list_adata, label='id', index_unique=None)
# Normalizing to median total counts
sc.pp.normalize_total(adata_ex, target_sum=1e4)
# Logarithmize the data
sc.pp.log1p(adata_ex)

a_o = adata_ours[adata_ours.obs['Site'] == tissue].copy()
a_o.obs['site'] = tissue
a_o.obs['patientid'] = a_o.obs['Sample']
a_o.obs['cluster'] = "ours:" + a_o.obs['leiden_R'].astype(str)

adata_ex.obs = pd.merge(adata_ex.obs, df_meta, left_index=True, right_index=True, how='left')
adata_ex = adata_ex[~adata_ex.obs['CellType'].isna()]
adata_ex.obs['cluster'] = 'GSE173351:' + adata_ex.obs['CellType'].astype(str)
adata = sc.concat([a_o, adata_ex], label='id', index_unique=None)

# Harmony batch correction and UMAP calculation for LN data
print("Starting harmony batch correction with patientid as batch key...")

# Check unique patient IDs
print("Unique patient IDs:", adata.obs['patientid'].unique())
print("Number of cells per patient:")
print(adata.obs['patientid'].value_counts())

# Find highly variable genes
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata.raw = adata
adata = adata[:, adata.var.highly_variable]

# Scale the data
sc.pp.scale(adata, max_value=10)

# Principal component analysis
sc.tl.pca(adata, svd_solver='arpack', n_comps=50)

# Harmony batch correction using patientid as batch key
sce.pp.harmony_integrate(adata, key='patientid', basis='X_pca', adjusted_basis='X_pca_harmony', max_iter_harmony=20)

# Compute the neighborhood graph using harmony-corrected PCA
sc.pp.neighbors(adata, use_rep='X_pca_harmony', n_neighbors=10, n_pcs=40)

# Compute UMAP embedding
sc.tl.umap(adata)

print("Harmony batch correction and UMAP calculation completed!")
print(f"Data shape: {adata.shape}")
print(f"Available embeddings: {list(adata.obsm.keys())}")

sc.pl.umap(adata, color=['patientid', 'cluster'], save=f'{tissue}_umap_obs.pdf')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5', 'CCR7', 'FAS', 'GZMK', 'SLC4A10',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3'], ncols=5,
          size=20, save=f'{tissue}_umap_markergenes.pdf')

# turn off the grid
mpl.rcParams['axes.grid'] = False
ax = sc.pl.correlation_matrix(adata, "cluster", figsize=(11, 10))

sc.tl.dendrogram(adata, groupby="cluster")

corr_df = pd.DataFrame(adata.uns['dendrogram_cluster']['correlation_matrix'],
            columns=adata.obs['cluster'].cat.categories,
            index=adata.obs['cluster'].cat.categories)

            # Define cluster orders for each dataset
ours = [c for c in corr_df.columns if c.startswith("ours:")]
gse  = [c for c in corr_df.index   if c.startswith("GSE173351:")]

# Compute total overlap per cluster and sort descending
total_ours = corr_df.loc[gse, ours].sum(axis=0).sort_values(ascending=False)
total_gse  = corr_df.loc[gse, ours].sum(axis=1).sort_values(ascending=False)

order_ours = total_ours.index.tolist()
order_gse  = total_gse.index.tolist()

# Plot a sorted heatmap without internal clustering
plt.figure(figsize=(9, 6))
sns.heatmap(
    corr_df.loc[order_gse, order_ours],
    cmap="bwr",
    square=True,
)
# plt.title("Cluster Correspondence: Ours vs GSE173351 (sorted)")
plt.xlabel("Ours clusters")
plt.ylabel("GSE173351 clusters")
# # plt.xticks(rotation=45, ha="right")
# plt.yticks(rotation=0)
plt.tight_layout()
plt.savefig(f'../scanpy/{version}/graph/cluster_heatmap_{tissue}.pdf', bbox_inches='tight')

## Tumor
tissue = 'tumor'
list_tissues =['tumor', 'meta', 'brain metastases']

list_adata = []

for pos,row in df_samples[df_samples['site'].isin(list_tissues)].iterrows():
    a = sc.read_10x_mtx(f'../data/GSE173351/{pos}')
    a.obs['id'] = pos
    a.obs['site'] = row['site']
    a.obs['patientid'] = row['patientid']
    a.obs['status'] = row['status']
    a.obs.index = a.obs['id'] + '_' + a.obs.index
    a.obs.index = a.obs.index.str.replace('-', '_')

    list_adata.append(a)

adata_ex = sc.concat(list_adata, label='id', index_unique=None)
# Normalizing to median total counts
sc.pp.normalize_total(adata_ex, target_sum=1e4)
# Logarithmize the data
sc.pp.log1p(adata_ex)

a_o = adata_ours[adata_ours.obs['Site'] == tissue].copy()
a_o.obs['site'] = tissue
a_o.obs['patientid'] = a_o.obs['Sample']
a_o.obs['cluster'] = "ours:" + a_o.obs['leiden_R'].astype(str)

adata_ex.obs = pd.merge(adata_ex.obs, df_meta, left_index=True, right_index=True, how='left')
adata_ex = adata_ex[~adata_ex.obs['CellType'].isna()]
adata_ex.obs['cluster'] = 'GSE173351:' + adata_ex.obs['CellType'].astype(str)
adata = sc.concat([a_o, adata_ex], label='id', index_unique=None)

# Harmony batch correction and UMAP calculation for LN data
print("Starting harmony batch correction with patientid as batch key...")

# Check unique patient IDs
print("Unique patient IDs:", adata.obs['patientid'].unique())
print("Number of cells per patient:")
print(adata.obs['patientid'].value_counts())

# Find highly variable genes
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata.raw = adata
adata = adata[:, adata.var.highly_variable]

# Scale the data
sc.pp.scale(adata, max_value=10)

# Principal component analysis
sc.tl.pca(adata, svd_solver='arpack', n_comps=50)

# Harmony batch correction using patientid as batch key
sce.pp.harmony_integrate(adata, key='patientid', basis='X_pca', adjusted_basis='X_pca_harmony', max_iter_harmony=20)

# Compute the neighborhood graph using harmony-corrected PCA
sc.pp.neighbors(adata, use_rep='X_pca_harmony', n_neighbors=10, n_pcs=40)

# Compute UMAP embedding
sc.tl.umap(adata)

print("Harmony batch correction and UMAP calculation completed!")
print(f"Data shape: {adata.shape}")
print(f"Available embeddings: {list(adata.obsm.keys())}")

sc.pl.umap(adata, color=['patientid', 'cluster'], wspace=1, save=f'{tissue}_umap_obs.pdf')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5', 'CCR7', 'FAS', 'GZMK', 'SLC4A10',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3'], ncols=5,
          size=20, save=f'{tissue}_umap_markergenes.pdf')

# turn off the grid
mpl.rcParams['axes.grid'] = False
ax = sc.pl.correlation_matrix(adata, "cluster", figsize=(11, 10))

corr_df = pd.DataFrame(adata.uns['dendrogram_cluster']['correlation_matrix'],
            columns=adata.obs['cluster'].cat.categories,
            index=adata.obs['cluster'].cat.categories)

            # Define cluster orders for each dataset
ours = [c for c in corr_df.columns if c.startswith("ours:")]
gse  = [c for c in corr_df.index   if c.startswith("GSE173351:")]

# Compute total overlap per cluster and sort descending
total_ours = corr_df.loc[gse, ours].sum(axis=0).sort_values(ascending=False)
total_gse  = corr_df.loc[gse, ours].sum(axis=1).sort_values(ascending=False)

order_ours = total_ours.index.tolist()
order_gse  = total_gse.index.tolist()

# Plot a sorted heatmap without internal clustering
plt.figure(figsize=(9, 6))
sns.heatmap(
    corr_df.loc[order_gse, order_ours],
    cmap="bwr",
    square=True,
)
# plt.title("Cluster Correspondence: Ours vs GSE173351 (sorted)")
plt.xlabel("Ours clusters")
plt.ylabel("GSE173351 clusters")
# # plt.xticks(rotation=45, ha="right")
# plt.yticks(rotation=0)
plt.tight_layout()
plt.savefig(f'../scanpy/{version}/graph/cluster_heatmap_{tissue}.pdf', bbox_inches='tight')

# ## Blood

tissue = 'blood'
list_tissues =['blood', 'PBMC']

list_adata = []

for pos,row in df_samples[df_samples['site'].isin(list_tissues)].iterrows():
    a = sc.read_10x_mtx(f'../data/GSE173351/{pos}')
    a.obs['id'] = pos
    a.obs['site'] = row['site']
    a.obs['patientid'] = row['patientid']
    a.obs['status'] = row['status']
    a.obs.index = a.obs['id'] + '_' + a.obs.index
    a.obs.index = a.obs.index.str.replace('-', '_')

    list_adata.append(a)

adata_ex = sc.concat(list_adata, label='id', index_unique=None)
# Normalizing to median total counts
sc.pp.normalize_total(adata_ex, target_sum=1e4)
# Logarithmize the data
sc.pp.log1p(adata_ex)

a_o = adata_ours[adata_ours.obs['Site'].isin(list_tissues)].copy()
a_o.obs['site'] = tissue
a_o.obs['patientid'] = a_o.obs['Sample']
a_o.obs['cluster'] = "ours:" + a_o.obs['leiden_R'].astype(str)

adata_ex.obs = pd.merge(adata_ex.obs, df_meta, left_index=True, right_index=True, how='left')
adata_ex = adata_ex[~adata_ex.obs['CellType'].isna()]
adata_ex.obs['cluster'] = 'GSE173351:' + adata_ex.obs['CellType'].astype(str)
adata = sc.concat([a_o, adata_ex], label='id', index_unique=None)

# Harmony batch correction and UMAP calculation for LN data
print("Starting harmony batch correction with patientid as batch key...")

# Check unique patient IDs
print("Unique patient IDs:", adata.obs['patientid'].unique())
print("Number of cells per patient:")
print(adata.obs['patientid'].value_counts())

# Find highly variable genes
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
adata.raw = adata
adata = adata[:, adata.var.highly_variable]

# Scale the data
sc.pp.scale(adata, max_value=10)

# Principal component analysis
sc.tl.pca(adata, svd_solver='arpack', n_comps=50)

# Harmony batch correction using patientid as batch key
sce.pp.harmony_integrate(adata, key='patientid', basis='X_pca', adjusted_basis='X_pca_harmony', max_iter_harmony=20)

# Compute the neighborhood graph using harmony-corrected PCA
sc.pp.neighbors(adata, use_rep='X_pca_harmony', n_neighbors=10, n_pcs=40)

# Compute UMAP embedding
sc.tl.umap(adata)

print("Harmony batch correction and UMAP calculation completed!")
print(f"Data shape: {adata.shape}")
print(f"Available embeddings: {list(adata.obsm.keys())}")

sc.pl.umap(adata, color=['patientid', 'cluster'], save=f'{tissue}_umap_obs.pdf')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5', 'CCR7', 'FAS', 'GZMK', 'SLC4A10',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3'], ncols=5,
          size=20, save=f'{tissue}_umap_markergenes.pdf')

# turn off the grid
mpl.rcParams['axes.grid'] = False
ax = sc.pl.correlation_matrix(adata, "cluster", figsize=(11, 10))

corr_df = pd.DataFrame(adata.uns['dendrogram_cluster']['correlation_matrix'],
            columns=adata.obs['cluster'].cat.categories,
            index=adata.obs['cluster'].cat.categories)

            # Define cluster orders for each dataset
ours = [c for c in corr_df.columns if c.startswith("ours:")]
gse  = [c for c in corr_df.index   if c.startswith("GSE173351:")]

# Compute total overlap per cluster and sort descending
total_ours = corr_df.loc[gse, ours].sum(axis=0).sort_values(ascending=False)
total_gse  = corr_df.loc[gse, ours].sum(axis=1).sort_values(ascending=False)

order_ours = total_ours.index.tolist()
order_gse  = total_gse.index.tolist()

# Plot a sorted heatmap without internal clustering
plt.figure(figsize=(9, 6))
sns.heatmap(
    corr_df.loc[order_gse, order_ours],
    cmap="bwr",
    square=True,
)
# plt.title("Cluster Correspondence: Ours vs GSE173351 (sorted)")
plt.xlabel("Ours clusters")
plt.ylabel("GSE173351 clusters")
# # plt.xticks(rotation=45, ha="right")
# plt.yticks(rotation=0)
plt.tight_layout()
plt.savefig(f'../scanpy/{version}/graph/cluster_heatmap_{tissue}.pdf', bbox_inches='tight')

