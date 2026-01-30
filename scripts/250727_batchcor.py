#!/usr/bin/env python
# coding: utf-8

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import scrublet as scr
import scirpy as ir
import symphonypy as sp
from matplotlib import pyplot as plt, cm as mpl_cm
from cycler import cycler
#from vpolo.alevin import parser # to parse alevin output
import matplotlib.pyplot as plt
import seaborn as sns

import statsmodels.api as sm
import statsmodels.stats.multitest as multi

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

version = '250727_batchcorr'

results_file = f'../scanpy/{version}/{version}.h5ad'
results_file_all = f'../scanpy/{version}/{version}_combined.h5ad'
results_file_cellxgene = f'../scanpy/{version}/{version}.cxg.h5ad'

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)

sc.settings.figdir = '../scanpy/{}/graph'.format(version)
sc.settings.cachedir = '../scanpy/{}/cache'.format(version)
# %config InlineBackend.figure_format = 'retina'

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)
os.makedirs(sc.settings.figdir, exist_ok=True)

adata = sc.read('../scanpy/230131/res.h5ad')

adata.obs['Sample'].value_counts()

# BBKNN batch correction
import bbknn

# Check available batch columns
print("Available batch columns:")
print("Site unique values:", adata.obs['Site'].unique())
print("Sample unique values:", adata.obs['Sample'].unique())

# Create a copy for BBKNN analysis
adata_bbknn = adata.copy()

# Perform BBKNN batch correction using Sample as batch key
# BBKNN integrates batch correction with neighbor graph construction
bbknn.bbknn(adata_bbknn, batch_key='Sample', n_pcs=50)

# Compute UMAP embedding based on BBKNN neighbors
sc.tl.umap(adata_bbknn)

# Store the BBKNN UMAP coordinates in the original adata object
adata.obsm['X_umap_bbknn'] = adata_bbknn.obsm['X_umap'].copy()

print("BBKNN batch correction completed!")
print("UMAP coordinates stored in adata.obsm['X_umap_bbknn']")

sc.pl.embedding(adata, basis='umap_bbknn', color='Site', title='BBKNN')

# MNN (Mutual Nearest Neighbors) batch correction
print("=== MNN Batch Correction ===")

# Create a copy for MNN analysis
adata_mnn = adata.copy()

# Use scanpy.external.pp.mnn_correct (alternative implementation)
if 'Sample' in adata_mnn.obs.columns:
    print(f"Found samples: {adata_mnn.obs['Sample'].unique()}")
    sce.pp.mnn_correct(adata_mnn, batch_key='Sample', save_raw=False)
    sc.pp.neighbors(adata_mnn, n_neighbors=15, n_pcs=50)
    sc.tl.umap(adata_mnn)
    adata.obsm['X_umap_mnn'] = adata_mnn.obsm['X_umap'].copy()
    print("MNN batch correction completed!")
    print("Results stored in adata.obsm['X_umap_mnn']")

# Scanorama batch correction
print("=== Scanorama Batch Correction ===")

# Create a copy for Scanorama analysis
adata_scanorama = adata.copy()

try:
    import scanorama

    # Split data by Sample for Scanorama correction
    datasets = []
    genes_list = []

    for sample in adata_scanorama.obs['Sample'].unique():
        mask = adata_scanorama.obs['Sample'] == sample
        sample_data = adata_scanorama[mask].copy()

        # Convert to dense matrix and get gene names
        X_sample = sample_data.X.toarray() if hasattr(sample_data.X, 'toarray') else sample_data.X
        genes = sample_data.var_names.tolist()

        datasets.append(X_sample)
        genes_list.append(genes)

    print(f"Found {len(datasets)} samples for Scanorama correction")

    # Perform Scanorama integration
    integrated, corrected_genes = scanorama.integrate(datasets, genes_list)

    # Combine corrected datasets
    corrected_combined = np.vstack(integrated)

    # Store corrected data
    adata_scanorama.obsm['X_scanorama'] = corrected_combined

    # Compute neighbors and UMAP on Scanorama-corrected data
    sc.pp.neighbors(adata_scanorama, use_rep='X_scanorama', n_neighbors=15, n_pcs=50)
    sc.tl.umap(adata_scanorama)

    # Store Scanorama UMAP coordinates in original adata
    adata.obsm['X_umap_scanorama'] = adata_scanorama.obsm['X_umap'].copy()
    adata.obsm['X_scanorama'] = adata_scanorama.obsm['X_scanorama'].copy()

    print("Scanorama batch correction completed!")
    print("Results stored in adata.obsm['X_umap_scanorama'] and adata.obsm['X_scanorama']")

except ImportError:
    print("scanorama package not found. Installing...")
    print("Please install scanorama: pip install scanorama")
except Exception as e:
    print(f"Scanorama correction failed: {e}")

# Compare all batch correction methods
print("=== Comparing All Batch Correction Methods ===")

# Check which methods are available
available_methods = ['umap']  # Original UMAP
if 'X_umap_bbknn' in adata.obsm.keys():
    available_methods.append('umap_bbknn')
if 'X_umap_mnn' in adata.obsm.keys():
    available_methods.append('umap_mnn')
if 'X_umap_scanorama' in adata.obsm.keys():
    available_methods.append('umap_scanorama')

print(f"Available UMAP embeddings: {available_methods}")

# Create comprehensive comparison plot
n_methods = len(available_methods)
fig, axes = plt.subplots(2, n_methods, figsize=(5*n_methods, 10))
if n_methods == 1:
    axes = axes.reshape(2, 1)

method_names = {
    'umap': 'Original',
    'umap_bbknn': 'BBKNN',
    'umap_mnn': 'MNN',
    'umap_scanorama': 'Scanorama'
}

for i, method in enumerate(available_methods):
    # Plot colored by Site
    sc.pl.embedding(adata, basis=method, color='Site',
                   ax=axes[0, i], title=f'{method_names[method]} - Site',
                   show=False, frameon=False)

    # Plot colored by Sample
    sc.pl.embedding(adata, basis=method, color='Sample',
                   ax=axes[1, i], title=f'{method_names[method]} - Sample',
                   show=False, frameon=False)

plt.tight_layout()
plt.show()

# Save the comparison
plt.savefig(f'../scanpy/{version}/batch_correction_comparison.pdf', dpi=300, bbox_inches='tight')
print("Batch correction comparison completed and saved!")

sc.pl.embedding(adata, basis='umap_mnn', color='Site', title='MNN')
sc.pl.embedding(adata, basis='umap_scanorama', color='Site', title='Scanorama')

adata.obs['Sample-Site'] = adata.obs['Sample'].astype(str) + '-' + adata.obs['Site'].astype(str)
sce.pp.harmony_integrate(adata, 'Sample-Site')
sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=seed)
sc.tl.umap(adata)
sc.pl.embedding(adata, basis='umap', color='Site', title='Harmony corrected by Sample and Site')

sc.pl.embedding(adata, basis='umap', color='Site', title='Harmony corrected by Sample and Site', save='_harmony_Site_sample.pdf')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3', 'NR4A1', 'CD69'])

sc.tl.embedding_density(adata, basis='umap', groupby='Site')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Site', save='site.pdf')

sc.pl.embedding(adata, basis='umap', color='leiden_R', save='_leiden_R_site_sample.pdf')

