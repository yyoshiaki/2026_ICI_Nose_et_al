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

version = '240910_revise'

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

sc.pl.umap(adata, color=['TGFB1', 'GNLY', 'GZMH', 'FGFBP2'], ncols=5,
          size=20, save='effector')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8',
                         'CXCL13', 'PDCD1', 'CXCR5', 'CCR7', 'FAS',
                         'GZMK', 'SLC4A10', 'NR4A1', 'CX3CR1', 'ENTPD1',
                         'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3',
                         'TBX21', 'TGFB1', 'GNLY', 'GZMH', 'FGFBP2'], ncols=5,
          size=20, save='Fig1c')

# th = 1.3
th = adata.obs['log10PD1'].median()
adata.obs['log10PD1'].plot.hist(bins=50)
plt.vlines(th, 0, 1700, color='k', linestyles='--')

adata.obs['is_Nivo'] = (adata.obs['log10PD1'] > th)
adata.obs['is_Nivo'] = adata.obs['is_Nivo'].astype(str)

sc.pl.umap(adata, color=['log10PD1', 'is_Nivo'])

df_nivo = pd.crosstab(adata.obs['leiden_R'], adata.obs['is_Nivo'])

df_nivo = (df_nivo.T / df_nivo.sum(axis=1)).T

## CD8 nivo+/- DEGs
sc.pl.dotplot(adata, var_names=['CD4', 'CD8A'], groupby='leiden_R')

df_cd4cd8 = adata.raw.to_adata().to_df()[['CD4', 'CD8A']]
list_cd8 = list(df_cd4cd8.query('CD4 < 1 & CD8A >= 1').index)

adata.obs['CD8T'] = adata.obs.index.isin(list_cd8).astype(str)

sc.pl.umap(adata, color='CD8T')

adata_tumorCD8 = adata[(adata.obs['CD8T'] == 'True') & (adata.obs['Site'].isin(['Meta', 'Tumor']))]

sc.pl.violin(adata_tumorCD8, keys=['log10PD1'])

adata_tumorCD8.obs['is_PD1'] = (adata_tumorCD8.obs['log10PD1'] >= adata_tumorCD8.obs['log10PD1'].median()).astype(str)

reference = 'False'

adata_tumorCD8.uns['log1p']["base"] = None

sc.tl.rank_genes_groups(adata_tumorCD8, 'is_PD1', groups=['True'], reference=reference,
                        method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata_tumorCD8, n_genes=25, sharey=False)

result = adata_tumorCD8.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

results.columns = ['gene', 'pvals_adj', 'logfoldchanges']

results.to_csv('../scanpy/{}/CD8_PD1highvslow.csv'.format(version), index=False)

reference = '5'
adata.uns['log1p']["base"] = None
sc.tl.rank_genes_groups(adata, 'leiden_R', groups=['8'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

results.columns = ['gene', 'pvals_adj', 'logfoldchanges']
results.to_csv('../scanpy/{}/C8vsC5.csv'.format(version), index=False)

adata.obs['cluster_tmp'] = adata.obs['leiden_R'].astype(str)

adata.obs.loc[adata.obs['leiden_R'].isin(['2', '10']), 'cluster_tmp'] = '2_10'
adata.obs.loc[adata.obs['leiden_R'].isin(['0', '11']), 'cluster_tmp'] = '0_11'

reference = '2_10'
adata.uns['log1p']["base"] = None
sc.tl.rank_genes_groups(adata, 'cluster_tmp', groups=['0_11'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

results.columns = ['gene', 'pvals_adj', 'logfoldchanges']
results.to_csv('../scanpy/{}/C0_11vsC2_10.csv'.format(version), index=False)

## C5 clone
med_ig = np.median(np.array(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'log10PD1']))
list_clone_highig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'clone_id'].unique())
list_clone_lowig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'clone_id'].unique())

adata.obs['tmp'] = 'NULL'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'tmp'] = 'high IgG4'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'tmp'] = 'low IgG4'
adata.obs.loc[adata.obs['tmp'] == 'NULL', 'tmp'] = np.nan

sc.pl.umap(adata, color=['tmp'], s=15)

list_clone_highig_unique = list(set(list_clone_highig) - (set(list_clone_highig) & set(list_clone_lowig)))
list_clone_lowig_unique = list(set(list_clone_lowig) - (set(list_clone_highig) & set(list_clone_lowig)))

adata.obs['tmp_clone'] = 'NULL'
adata.obs.loc[(adata.obs['clone_id'].isin(list_clone_highig_unique)&(adata.obs['leiden_R']!='5')), 'tmp_clone'] = 'high IgG4 clone'
adata.obs.loc[(adata.obs['clone_id'].isin(list_clone_lowig_unique)&(adata.obs['leiden_R']!='5')), 'tmp_clone'] = 'low IgG4 clone'

adata.obs.loc[adata.obs['tmp_clone'] == 'NULL', 'tmp_clone'] = np.nan

sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15)

adata.obs['cat'] = adata.obs['Sample'].astype(str) + adata.obs['tmp_clone'].astype(str)

df = adata.obs[['tmp_clone', 'cat', 'leiden_R']]
df = df[~df['tmp_clone'].isna()]
df.value_counts() #.plot.bar(stacked=True)

pd.crosstab(df.cat, df.leiden_R).plot.bar(stacked=True)

df.leiden_R.unique()
[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ]
((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C5IgG4highlowclone.pdf', bbox_inches='tight')

## startrac
df = adata.obs

th = df.loc[df['leiden_R'] == '8', 'log10PD1'].median()

df['cluster'] = df['leiden_R'].astype(str)

df.loc[(df['leiden_R']=='8')&(df['log10PD1']>=th),'cluster'] = 'C8_IgG4high'
df.loc[(df['leiden_R']=='8')&(df['log10PD1']<th),'cluster'] = 'C8_IgG4low'

pd.crosstab(df['leiden_R'], df['cluster'])

df = adata.obs
df['clone.id'] = df['clone_id']
df['patient'] = df['Sample']
df['majorCluster'] = df['cluster']
df['loc'] = df['Site']

df = df[['clone.id', 'patient', 'majorCluster', 'loc']]
df['loc'] = df['loc'].str.replace('Meta', 'Tumor')
df['Cell_Name'] = df.index
df.to_csv('../scanpy/230131/startrac.input.C8split.csv', index=False)

