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

import statsmodels.formula.api as smf
import statsmodels.api as sm
import statsmodels.stats.multitest as multi

from scipy.stats import mannwhitneyu

seed = 0
np.random.seed(seed)

import matplotlib as mpl
mpl.rcParams['figure.facecolor'] = (1,1,1,1)
mpl.rcParams['pdf.fonttype'] = 42
mpl.rcParams['ps.fonttype'] = 42


import symphonypy as sp


# Setup
import importlib
import warnings
warnings.filterwarnings("ignore")

import pandas as pd
import pickle as pkl
import matplotlib.pyplot as plt

from sccoda.util import comp_ana as mod
from sccoda.util import cell_composition_data as dat
from sccoda.util import data_visualization as viz

import sccoda.datasets as scd


sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, color_map='viridis', transparent=False, frameon=False)  # low dpi (dots per inch) yields small inline figures

import matplotlib as mpl
# 2 lines below solved the facecolor problem.
# mpl.rcParams['figure.facecolor'] = 'white'
mpl.rcParams['figure.facecolor'] = (1,1,1,1)
sc.settings.autosave = True
sc.logging.print_header()

version = '230313_GSE173351_symphony'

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


adata = sc.read('../scanpy/230310_GSE173351/res.h5ad')


adata.raw.shape


adata.obs['leiden_GSE173351'] = adata.obs['leiden']


adata_ref = sc.read('../scanpy/230131/res.h5ad')


adata_ref.obs['leiden_230131'] = adata_ref.obs['leiden_R']


batch_key_query = 'sample'
# query_clusters = 'cluster_L2'
labels = 'leiden_230131'


adata = adata.raw.to_adata()


adata.raw = adata


adata.X.max()


# target_sum for normalize_total() should be the same as in reference
# sc.pp.normalize_total(adata, target_sum=1e5)
# sc.pp.log1p(adata)
# adata = adata.raw.to_adata()

# Symphony
sp.tl.map_embedding(adata, adata_ref, key=batch_key_query)
# -> adata_query.obsm["X_pca_harmony"] <- Symphony adjusted query's PCA
sp.tl.per_cell_confidence(adata, adata_ref)
# -> adata_query.obs["symphony_per_cell_dist"] <- Symphony mapping score per cell
# sp.tl.per_cluster_confidence(adata_query, adata_ref, query_clusters)
# -> adata_query.uns["symphony_per_cluster_dist"] <- Symphony mapping score per cluster

sp.tl.transfer_labels_kNN(adata, adata_ref, labels)
# -> adata_query.obs[labels] <- transferred labels (via sklearn kNN)

sc.pp.neighbors(adata_ref, use_rep="X_pca_harmony")
sc.tl.umap(adata_ref)
sp.tl.ingest(adata, adata_ref)
# -> adata_query.obsm["X_umap"] <- mapped to the reference's UMAP coords


sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3'],
                     size=2, sort_order=False, save='panel_Tex')


sc.pl.umap(adata, color=['CD3E', 'CD4', 'CST7', 'CD8A', 'MS4A1', 'CXCL13', 'PDCD1', 'TCF7', 'TOX', 'TOX2', 'CXCR5', 'FOXP3',
                         'site', 'status', 'patientid'],
          size=2, sort_order=False)


adata.write(results_file)




with plt.rc_context({"figure.figsize": (20, 20)}):
    sc.pl.umap(adata, color='leiden_GSE173351', legend_loc='on data', title='', 
               frameon=False, save='leiden.large.raw.pdf', s=40)


with plt.rc_context({"figure.figsize": (20, 20)}):
    sc.pl.umap(adata, color='leiden_230131', legend_loc='on data', title='', 
               frameon=False, save='leiden_230131.large.raw.pdf', s=40)




with plt.rc_context({"figure.figsize": (6, 6)}):
    sc.pl.umap(adata, color='leiden_230131', add_outline=True, legend_loc='on data',
           legend_fontsize=12, legend_fontoutline=2,frameon=False, s=5, save='outline_cluster_230131.pdf')


sc.pl.dotplot(adata, var_names=['CD4', 'CD8A', 'CXCL13', 'TOX', 'TOX2', 'TCF7', 'PDCD1', 'CXCR5'], groupby='leiden')


adata = sc.read(results_file)


adata_tumor = adata[adata.obs['site'] == 'tumor']


sc.tl.embedding_density(adata_tumor, basis='umap', groupby='status')
sc.pl.embedding_density(adata_tumor, basis='umap', key='umap_density_status', save='status.pdf')


sc.tl.embedding_density(adata, basis='umap', groupby='site')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_site', save='site.pdf')



df_cross = adata_tumor.obs.groupby(by=['patientid', 'leiden_230131']).count()[['site']].reset_index().pivot(index='patientid', columns='leiden_230131')
df_cross = df_cross.T / df_cross.sum(axis=1)
df_cross = df_cross.stack().reset_index()

df_cross.columns = ['site', 'leiden', 'patientid', 'freq']
df_cross = pd.merge(df_cross, adata.obs[['patientid', 'status']].drop_duplicates(), how='left', on='patientid')




plt.figure(figsize=(20,4))
sns.swarmplot(data=df_cross, x='leiden', y='freq', hue='status', dodge=True)


list_stats = []
for l in df_cross.leiden.unique():
    res = mannwhitneyu(df_cross.loc[(df_cross.leiden==l)&(df_cross.status=='MPR'), 'freq'],
            df_cross.loc[(df_cross.leiden==l)&(df_cross.status=='Non-MPR'), 'freq'])
    list_stats.append([l, res[1]])
    
df_stats = pd.DataFrame(list_stats, columns=['leiden', 'p'])


df_stats.sort_values(by='p')




df_cross = adata_tumor.obs.groupby(by=['patientid', 'leiden_230131']).count()[['site']].reset_index().pivot(index='patientid', columns='leiden_230131')
df_cross.columns = ['leiden_'+x[1].replace(',', '000') for x in df_cross.columns]
df_cross['N'] = df_cross.sum(axis=1)
df_cross = pd.merge(df_cross, adata.obs[['patientid', 'status']].drop_duplicates(), how='left', 
                    left_index=True, right_on='patientid')




list_summary = []
for c in adata.obs['leiden_230131'].cat.categories:
    formula = "{c}  + I(N - {c})~  status".format(c='leiden_'+c.replace(',', '000'))
    link = sm.families.links.logit()
    family = sm.families.Binomial(link=link)

    results = smf.glm(data=df_cross, formula=formula, family=family).fit()
    summary = results.summary2().tables[1]
    list_summary.append(summary)
#     print(c)
#     print(summary)
df_stats = pd.DataFrame([list(x.iloc[1]) for x in list_summary], 
                        columns=summary.columns, index=adata.obs['leiden_230131'].cat.categories)


df_stats.sort_values(by='Coef.')


df_cross = adata_tumor.obs.groupby(by=['patientid', 'leiden_230131']).count()[['site']].reset_index().pivot(index='patientid', columns='leiden_230131')
df_cross.columns = [x[1] for x in df_cross.columns]
# df_cross['N'] = df_cross.sum(axis=1)
df_cross = pd.merge(df_cross, adata.obs[['patientid', 'status']].drop_duplicates(), how='left', 
                    left_index=True, right_on='patientid')




data_all = dat.from_pandas(df_cross, covariate_columns=['patientid', 'status'])


viz.boxplots(data_all, feature_name="status", figsize=(8,3))
plt.savefig('../scanpy/230313_GSE173351_symphony/graph/scCODA_box.pdf', bbox_inches='tight')
plt.show()


# model_salm = mod.CompositionalAnalysis(data_salm, formula="Condition", reference_cell_type="Goblet")
model = mod.CompositionalAnalysis(data_all, formula="status", reference_cell_type="automatic")
# Run MCMC
sim_results = model.sample_hmc()


sim_results.set_fdr(est_fdr=0.05)



sim_results.summary()




print(sim_results.credible_effects())




sim_results.set_fdr(est_fdr=0.2)
sim_results.summary()




print(sim_results.credible_effects())









df_cross = adata.obs.groupby(by=['sample', 'leiden_230131']).count()[['id']].reset_index().pivot(index='sample', columns='leiden_230131')
df_cross = df_cross.T / df_cross.sum(axis=1)
df_cross = df_cross.stack().reset_index()

df_cross.columns = ['id', 'leiden', 'sample', 'freq']
df_cross = pd.merge(df_cross, adata.obs[['sample', 'status', 'site']].drop_duplicates(), how='left', on='sample')








plt.figure(figsize=(20,4))
sns.swarmplot(data=df_cross, x='leiden', y='freq', hue='site', dodge=True)
# plt.ysc ale('log')




list_stats = []
for l in df_cross.leiden.unique():
    res = mannwhitneyu(df_cross.loc[(df_cross.leiden==l)&(df_cross.site=='LN'), 'freq'],
            df_cross.loc[(df_cross.leiden==l)&(df_cross.site=='tumor'), 'freq'])
    list_stats.append([l, res[1]])
    
df_stats = pd.DataFrame(list_stats, columns=['leiden', 'p'])




df_stats.sort_values(by='p')


# ## PD1 diff



adata_tumor




plt.figure(figsize=(10,3))
sns.violinplot(data=sc.get.obs_df(adata, ['status', 'leiden_230131', 'PDCD1']), x='leiden_230131', y='PDCD1', hue='status',
              split=True)
plt.xticks(rotation=90)




plt.figure(figsize=(10,3))
sns.boxplot(data=sc.get.obs_df(adata, ['status', 'leiden_230131', 'PDCD1']), x='leiden_230131', y='PDCD1', hue='status')
plt.xticks(rotation=90)




sc.pl.umap(adata_tumor[adata_tumor.obs.status=='MPR'], color='PDCD1', vmax=4)




sc.pl.umap(adata_tumor[adata_tumor.obs.status=='Non-MPR'], color='PDCD1', vmax=4)




a = adata_tumor[:,'PDCD1']
list_d_pd1 = []
for l in adata_tumor.obs['leiden_230131'].cat.categories:
    print(l)
    a = adata_tumor[adata_tumor.obs['leiden_230131']==l]
#     adata_tumor_nmf.obs['status'] = adata_tumor[adata_tumor.obs['leiden_230131']==l].obs['status']
#     adata_tumor_nmf.obs['leiden'] = adata_tumor[adata_tumor['leiden_230131']==l].obs['leiden_230131']
    a.uns['log1p']["base"] = None
    sc.tl.rank_genes_groups(a, 'status', method='t-test')
    sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)
    
    result = a.uns['rank_genes_groups']
    groups = result['names'].dtype.names
    df_res = pd.DataFrame(
        {key: result[key][group]
        for group in ['MPR'] for key in ['names', 'pvals_adj', 'logfoldchanges']})
#     df_res = df_res[df_res['p'] < 0.05]
    df_res['logp'] = -np.log10(df_res.pvals_adj)
    df_res.head()
    d = df_res[df_res['names']=='PDCD1']
    d['cluster'] = l
    list_d_pd1.append(d)
    print(df_res[df_res['names']=='PDCD1'])




df_pd1 = pd.concat(list_d_pd1).reset_index(drop=True)
df_pd1




df_pd1.plot.bar(x='cluster', y='logfoldchanges', figsize=(6,2))
# plt.legend(False)
plt.grid(None)
sns.despine()














sc.pl.dotplot(adata, var_names=['CD4', 'CD8A', 'CXCL13', 'TOX', 'TOX2', 'TCF7', 'PDCD1', 'CXCR5'], groupby='leiden_230131')


# ## NMF



from sklearn.decomposition import NMF

from NMFprojection import *




df_NMF = pd.read_csv('../outputs/NMF.W.Tcell.230131.csv', index_col=0)








X = adata.to_df().T




list_res_NMF = []
for i in range(int(adata.shape[0]/100000)+1):
    print(f'{i*100000}, {(i+1)*100000}')
    
    res = NMFprojection(X.iloc[:,i*100000:(i+1)*100000],
                    fixed_W=df_NMF, normalized=True)
    
    list_res_NMF.append(res[1].T)
    
df_res_NMF = pd.concat(list_res_NMF)




df_res_NMF




for c in df_res_NMF.columns:
    adata.obs[c] = df_res_NMF[c]




sc.pl.umap(adata, color=['NMF_{}'.format(c) for c in range(10)], cmap='cividis', save='NMF',
                     size=2, sort_order=False)




adata_tumor = adata[adata.obs['site'] == 'tumor']




sc.pl.matrixplot(adata_tumor, var_names=['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9'],
                groupby='leiden_230131', cmap='cividis')




adata_tumor




adata.obs['status'] == 




sc.pl.matrixplot(adata_tumor[adata_tumor.obs['status']=='MPR'], var_names=['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9'],
                groupby='leiden_230131', cmap='cividis')




sc.pl.matrixplot(adata_tumor[adata_tumor.obs['status']=='Non-MPR'], var_names=['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9'],
                groupby='leiden_230131', cmap='cividis')




sc.pl.umap(adata_tumor[adata_tumor.obs['status']=='MPR'], color=['NMF_{}'.format(c) for c in range(10)], 
           cmap='cividis', save='NMF_MPR',
                     size=2, sort_order=False)




sc.pl.umap(adata_tumor[adata_tumor.obs['status']=='Non-MPR'], color=['NMF_{}'.format(c) for c in range(10)], 
           cmap='cividis', save='NMF_MPR',
                     size=2, sort_order=False)








adata_tumor_nmf = sc.AnnData(adata_tumor.obs[
    ['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9']])
adata_tumor_nmf.obs['status'] = adata_tumor.obs['status']
adata_tumor_nmf.obs['leiden'] = adata_tumor.obs['leiden_230131']




sc.tl.rank_genes_groups(adata_tumor_nmf, 'status', method='t-test')
sc.pl.rank_genes_groups(adata_tumor_nmf, n_genes=25, sharey=False)




sc.pl.rank_genes_groups_violin(adata_tumor_nmf, jitter=0)









result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
pd.DataFrame(
    {group + '_' + key[:1]: result[key][group]
    for group in groups for key in ['names', 'pvals']}).head(5)




adata_tumor[adata_tumor['leiden_230131']==l]




for l in adata_tumor.obs['leiden_230131'].cat.categories:
    print(l)
    adata_tumor_nmf = sc.AnnData(adata_tumor[adata_tumor.obs['leiden_230131']==l].obs[
        ['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9']])
    adata_tumor_nmf.obs['status'] = adata_tumor[adata_tumor.obs['leiden_230131']==l].obs['status']
#     adata_tumor_nmf.obs['leiden'] = adata_tumor[adata_tumor['leiden_230131']==l].obs['leiden_230131']
    
    sc.tl.rank_genes_groups(adata_tumor_nmf, 'status', method='t-test')
    sc.pl.rank_genes_groups(adata_tumor_nmf, n_genes=25, sharey=False)














X = None




adata.write(results_file)

