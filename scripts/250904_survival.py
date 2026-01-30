#!/usr/bin/env python
# coding: utf-8

import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
import scrublet as scr
import scirpy as ir
from matplotlib import pyplot as plt, cm as mpl_cm
from cycler import cycler
#from vpolo.alevin import parser # to parse alevin output
import matplotlib.pyplot as plt
import seaborn as sns
import scipy.stats as stats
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

version = '250904_survival_TCGA'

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

df_clin = pd.read_csv('../outputs/TCGA-STAD.clin.csv', index_col=0)

# df_NMF_res = res[1]
df_NMF_res = pd.read_csv('../outputs/TCGA-STAD.NMF.csv', index_col=0)
df_NMF_res.columns = [x[:12] for x in df_NMF_res.columns]

df_clin = pd.merge(df_clin, df_NMF_res.T, left_on='bcr_patient_barcode', right_index=True)

df_clin['NMF8/NMF3'] = df_clin['NMF_8'] / (df_clin['NMF_3'] + 1e-6)

df_clin['T'] = df_clin[['days_to_death','days_to_last_follow_up']].min(axis=1)

df_clin['E'] = (df_clin['vital_status'] == 'Dead') * 1

dict_stage = {'Stage IA': 1, 'Stage IB': 1, 'Stage I':1, 'Stage II': 2, 'Stage IIA' : 2,
'Stage IIB': 2, 'Stage III': 3, 'Stage IIIA': 3, 'Stage IIIB' : 3, 'Stage IIIC': 3, 'Stage IV': 4, np.nan:np.nan}

df_clin['stage'] = [dict_stage[x] for x in df_clin['ajcc_pathologic_stage']]

from lifelines import CoxPHFitter

cph = CoxPHFitter()
cph.fit(df_clin.loc[~df_clin['T'].isna(), ['T', 'E', 'NMF8/NMF3']], duration_col='T', event_col='E')

cph.print_summary()

cph.plot()
list_params = ['NMF8/NMF3', 'stage']
d = df_clin.loc[(~df_clin['T'].isna()) & (~df_clin['stage'].isna()), ['T', 'E']+list_params]
for c in list_params:
    d[c] = stats.zscore(d[c])

cph = CoxPHFitter()
cph.fit(d, duration_col='T', event_col='E')

cph.print_summary()

cph.plot()
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/Cox.pdf', bbox_inches='tight')

sc.pl.umap(adata, color=['NMF_{}'.format(c) for c in range(n_comp)], cmap='cividis')
sc.pl.umap(adata, color=['NMF_{}'.format(c) for c in range(n_comp)], cmap='cividis', s=20, save='NMF.pdf', ncols=5)
sc.pl.dotplot(adata, var_names=['NMF_{}'.format(c) for c in range(n_comp)], groupby='Site')
cph.plot_partial_effects_on_outcome(covariates='NMF_0', values=[-2, -1, 0, 1, 2], cmap='coolwarm')
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, fontsize=18)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/Cox_NMF0.pdf', bbox_inches='tight')

for nmf in ['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9']:
    cph.plot_partial_effects_on_outcome(covariates=nmf, values=[-2, -1, 0, 1, 2], cmap='coolwarm')
    plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, fontsize=18)
    sns.despine()
    plt.savefig(str(sc.settings.figdir) + f'/Cox_{nmf}.pdf', bbox_inches='tight')

sc.pl.matrixplot(adata, var_names=['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9'],
                groupby='leiden_R', cmap='cividis')

adata = sc.read('../../NGS_public/GSE156728_pancancer_T_scRNAseq/scanpy/220728_EDA_CD8_yy/res.h5ad')

sc.tl.score_genes(adata, gene_list=list(df_surv[df_surv['pvalue'] < 0.01].index), use_raw=True)
sc.pl.umap(adata, color='score', vmin=-0.03, vmax=0.03, cmap='seismic')
sc.pl.dotplot(adata, var_names=['score'], groupby='meta.cluster')
