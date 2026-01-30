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

version = '230306_survival_TCGA'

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

adata = sc.read('../scanpy/230131/res.h5ad')

df_surv = pd.read_csv('../outputs/TCGA-STAD.KM.allgene.csv', index_col=0)

sc.tl.score_genes(adata, gene_list=list(df_surv[df_surv['pvalue'] < 0.1].index))

sc.pl.umap(adata, color='score', vmax=0.02, vmin=-0.02)

sc.pl.umap(adata[adata.obs['Site']=='Tumor'], color='score', vmax=0.02, vmin=-0.02)

sc.pl.umap(adata, color=['leiden'], legend_loc='on data')

sc.pl.dotplot(adata, var_names=['score'], groupby='leiden')

from sklearn.decomposition import NMF

from NMFprojection import *

arr_exp = adata.X
# if the matrix is sparse matrix, convert to dense matrix.
# arr_exp = adata.X.todense()
arr_exp = np.where(arr_exp > 0, arr_exp, 0)

list_evar = []
for n_comp in range(1,19):
    model = NMF(n_components=n_comp, init='random', random_state=seed)
    H = model.fit_transform(arr_exp)
    W = model.components_

    df_evar = calc_EV(arr_exp.T, pd.DataFrame(W).T, pd.DataFrame(H).T)
    evar = df_evar.loc['ALL', 'ExplainedVariance']
    corr = (np.array(pd.DataFrame(W).T.corr()) - np.eye(n_comp)).max()

    list_evar.append([n_comp, evar, corr])

df_evar = pd.DataFrame(list_evar, columns=['n_comp', 'Evar', 'corr'])
# df_evar.to_csv(str(sc.settings.figdir) + '/stats_components_NMF.csv')
n_comp = 10
n_comp = 10

plt.figure(figsize=(6,3))
plt.subplot(1,2,1)
# plt.scatter(df_evar['n_comp'], df_evar['Evar'])
plt.scatter(df_evar['n_comp'], df_evar['Evar'], c=['tab:blue' if n_c != n_comp else 'tab:orange' for n_c in df_evar.n_comp])

plt.ylabel('Explained Variance')
plt.xlabel('# Components')

plt.subplot(1,2,2)
# plt.scatter(df_evar['n_comp'], df_evar['corr'])
plt.scatter(df_evar['n_comp'], df_evar['corr'], c=['tab:blue' if n_c != n_comp else 'tab:orange' for n_c in df_evar.n_comp])
plt.ylabel('Max Correlation')
plt.tight_layout()
plt.xlabel('# Components')

plt.savefig(str(sc.settings.figdir) + '/stats_components_NMF.pdf', bbox_inches='tight')

model = NMF(n_components=n_comp, init='random', random_state=seed)
H = model.fit_transform(arr_exp)
W = model.components_

df_evar = calc_EV(arr_exp.T, pd.DataFrame(W).T, pd.DataFrame(H).T)

for c in range(n_comp):
    adata.obs['NMF_{}'.format(c)] = H[:,[c]]
    adata.var['NMF_{}'.format(c)] = W[c,:]
adata.var[['NMF_{}'.format(c) for c in range(n_comp)]].to_csv('../outputs/NMF.W.Tcell.230131.csv')

df_evar.iloc[:-1].plot.bar()
plt.ylabel('Explained Variance')

sc.pl.umap(adata, color=['NMF_{}'.format(c) for c in range(n_comp)], cmap='cividis')

# Feature Weight
plt.figure(figsize=(16,12))
for i,c in enumerate(range(n_comp)):
    plt.subplot(4,5,i+1)
    adata.var['NMF_{}'.format(c)].sort_values(ascending=False).head(15).plot.bar()
    plt.grid(False)
    plt.title('NMF_{}'.format(c))
    plt.ylabel('Feature Weight')
plt.tight_layout()
# plt.savefig(str(sc.settings.figdir) + '/bar_NMF_featureweight.pdf', bbox_inches='tight')

df_exp = pd.read_csv('../outputs/TCGA-STAD.exp.csv', index_col=0)
res = NMFprojection(np.log((df_exp.reset_index().groupby(by='index').sum()) + 1),
                    fixed_W=adata.var[['NMF_{}'.format(c) for c in range(n_comp)]], normalized=False)

sns.clustermap(res[1], z_score=0)

res[1].to_csv('../outputs/TCGA-STAD.NMF.csv')

df_clin = pd.read_csv('../outputs/TCGA-STAD.clin.csv', index_col=0)
# df_NMF_res = res[1]
df_NMF_res = pd.read_csv('../outputs/TCGA-STAD.NMF.csv', index_col=0)
df_NMF_res.columns = [x[:12] for x in df_NMF_res.columns]
df_clin = pd.merge(df_clin, df_NMF_res.T, left_on='bcr_patient_barcode', right_index=True)
df_clin['T'] = df_clin[['days_to_death','days_to_last_follow_up']].min(axis=1)

df_clin['E'] = (df_clin['vital_status'] == 'Dead') * 1
dict_stage = {'Stage IA': 1, 'Stage IB': 1, 'Stage I':1, 'Stage II': 2, 'Stage IIA' : 2,
'Stage IIB': 2, 'Stage III': 3, 'Stage IIIA': 3, 'Stage IIIB' : 3, 'Stage IIIC': 3, 'Stage IV': 4, np.nan:np.nan}

df_clin['stage'] = [dict_stage[x] for x in df_clin['ajcc_pathologic_stage']]

from lifelines import CoxPHFitter

cph = CoxPHFitter()
cph.fit(df_clin.loc[~df_clin['T'].isna(), ['T', 'E', 'NMF_0', 'NMF_1', 'NMF_2', 'NMF_3',
                 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7',
       'NMF_8', 'NMF_9']], duration_col='T', event_col='E')

cph.print_summary()

cph.plot()

list_params = ['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3',
                 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7',
       'NMF_8', 'NMF_9', 'stage']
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

d['NMF_0'].plot.hist()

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

