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

version = '250726_rev2'

results_file = '../scanpy/{}/res.h5ad'.format(version)
results_raw_file = '../scanpy/{}/res.raw.h5ad'.format(version)
results_file_cellxgene = '../scanpy/{}/res.cxg.h5ad'.format(version)

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)

sc.settings.figdir = '../scanpy/{}/graph'.format(version)
sc.settings.cachedir = '../scanpy/{}/cache'.format(version)
# %config InlineBackend.figure_format = 'retina'

import os
os.makedirs('../scanpy/{}'.format(version), exist_ok=True)
os.makedirs(sc.settings.figdir, exist_ok=True)

adata = sc.read('../scanpy/230131/res.h5ad')

with plt.rc_context({"figure.figsize": (10, 10)}):
    sc.pl.umap(adata, color='leiden_R', legend_loc='on data', title='',
               frameon=False, save='leiden_R.large.raw.pdf', s=40)

sc.pl.umap(adata, color=['CD8A', 'CD4', 'log10PD1', 'Site'])

sc.pl.umap(adata, color=['CD69', 'NR4A1', 'CD2'])

sc.tl.embedding_density(adata, basis='umap', groupby='Site')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Site', save='Site.pdf')

list_clone_lntfh = list(set(adata.obs.loc[(adata.obs['Site'] == 'LN') & (adata.obs['leiden_R']=='9'), 'clone_id']))

adata_t = adata[adata.obs['Site'].isin(['Tumor', 'Meta'])].copy()
adata_t.obs['tfh_clone'] = np.nan
adata_t.obs.loc[adata_t.obs['clone_id'].isin(list_clone_lntfh), 'tfh_clone'] = 'shared_LN_TFH'

sc.tl.embedding_density(adata, basis='umap', groupby='Site')

