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

version = '230131_viz'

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

dict_cluster = {
    "0" : "C00-CD4-Tnaive",
    "1" : "C01-CD4-Tcm",
    "2" : "C02-CD4-Tnaive",
    "3" : "C03-CD4-Tcm",
    "4" : "C04-CD8-Tex",
    "5" : "C05-CD8-Tpex",
    "6,0" : "C06.0-CD8-Tex",
    "6,1" : "C06.1-CD4-Tex",
    "7" : "C07-CD4-TregEff",
    "8" : "C08-CD8-Teff",
    "9" : "C09-CD4-Tpex",
    "10" : "C10-CD8-Tnaive",
    "11" : "C11-CD8-Tnaive",
    "12" : "C12-CD8-Tpex",
    "13" : "C13-CD4-Treg",
    "14" : "C14-CD8-Tnaive",
    "15" : "C15-CD4-Tnaive",
    "16" : "C16-CD8-MAIT",
    "17,0" : "C17.0-CD8-Tex",
    "17,1" : "C17.1-CD8-Tex",
    "17,2" : "C17.2-CD4-Tex",
    "18" : "C18-doublet",
    "19" : "C19-CD8-Tex"}

adata.obs['cluster'] = [dict_cluster[x] for x in adata.obs['leiden_R']]
adata.obs['cluster'] = adata.obs['cluster'].astype('category')
adata.obs['cluster'] = adata.obs['cluster'].cat.reorder_categories(list(dict_cluster.values()), ordered=True)

dict_cluster_short = {k: v.split('-')[0] for k,v in dict_cluster.items()}
adata.obs['cluster_short'] = [dict_cluster_short[x] for x in adata.obs['leiden_R']]
adata.obs['cluster_short'] = adata.obs['cluster_short'].astype('category')
adata.obs['cluster_short'] = adata.obs['cluster_short'].cat.reorder_categories(
    list(dict_cluster_short.values()), ordered=True)

sc.pl.umap(adata, color='cluster', title='', frameon=False, save='cluste_out.pdf', s=20)

with plt.rc_context({"figure.figsize": (6, 6)}):
    sc.pl.umap(adata, color='cluster_short', add_outline=True, legend_loc='on data',
           legend_fontsize=12, legend_fontoutline=2,frameon=False, s=20, save='outline_cluster_short.pdf')

with plt.rc_context({"figure.figsize": (16, 16)}):
    sc.pl.umap(adata, color='cluster', add_outline=True, legend_loc='on data',
           legend_fontsize=12, legend_fontoutline=2,frameon=False, s=20, save='outline_cluster_big.pdf')

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'CST7', 'CD68', 'CCR7', 'FAS', 'CD28',
                        'CXCR5', 'CXCR6'])

sc.pl.umap(adata, color=['CD3E', 'CD4', 'CD8A', 'FOXP3', 'CCR8', 'CXCL13', 'PDCD1', 'CXCR5', 'CCR7', 'FAS', 'GZMK', 'SLC4A10',
                         'NR4A1', 'CX3CR1', 'ENTPD1', 'ITGAE', 'TCF7', 'TOX', 'BCL6', 'GATA3'], save='panel2.pdf', ncols=5,
          size=20)

sc.pl.umap(adata, color=['Site', 'Sample'], save='attr.pdf',
          size=10, sort_order=False)

sc.pl.umap(adata, color=["clonal_expansion", "clone_id_size", "chain_pairing"], save='clonotype_qc.pdf')

sc.pl.umap(adata, color=['log10PD1'], cmap='magma', save='log10PD1.pdf')

with plt.rc_context({"figure.figsize": (6, 3)}):
    sc.pl.violin(adata, keys=['log10PD1'], groupby='cluster', rotation=90, save='log10PD1.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata, keys=['log10PD1'], groupby='cluster_short', rotation=90, save='log10PD1_2.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata, keys=['PDCD1'], groupby='cluster_short', rotation=90, save='PDCD1_2.pdf')

sc.pl.stacked_violin(adata, var_names=['log10PD1', 'PDCD1'], groupby='cluster_short', swap_axes=True, figsize=(8,2))

ax = sc.pl.correlation_matrix(adata, 'cluster', figsize=(7,6))

sc.tl.paga(adata, groups='cluster_short')

with plt.rc_context({"figure.figsize": (6, 6)}):
    sc.pl.paga_compare(
        adata, threshold=0.15, title='', right_margin=0.2,
        size=10, edge_width_scale=0.5,
        legend_fontsize=12, fontsize=12, frameon=False, edges=True, save=True, basis='umap')

df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)
df_clone_site.sort_values(by='clone_id_size', ascending=False).head(20)

list_clones = list(df_clone_site[(df_clone_site['LN'] > 0) & \
                                            (df_clone_site['Meta'] > 0)
                                           ].sort_values(
    by='clone_id_size', ascending=False).head(20).index)
adata.obs['clone_sel'] = [x if x in list_clones else np.nan for x in adata.obs['clone_id']]
sc.pl.umap(adata, color=['clone_sel'], s=20,
          save='clones_LN_Meta_top20.pdf')

list_clones = list(df_clone_site[(df_clone_site['LN'] > 0) & \
                                            (df_clone_site['Tumor'] > 0)
                                           ].sort_values(
    by='clone_id_size', ascending=False).head(20).index)
adata.obs['clone_sel'] = [x if x in list_clones else np.nan for x in adata.obs['clone_id']]
sc.pl.umap(adata, color=['clone_sel'], s=20,
          save='clones_LN_Tumor_top20.pdf')

from scipy.spatial import distance as sc_distance
import networkx as nx
import matplotlib as mpl

df, dst, lk = ir.tl.repertoire_overlap(adata, "leiden_R", inplace=False)

distM = sc_distance.squareform(dst)
np.fill_diagonal(distM, 1)
scaling_factor = distM.min()
np.fill_diagonal(distM, scaling_factor)
distM = pd.DataFrame(distM, index=adata.obs['leiden_R'].cat.categories,
                     columns=adata.obs['leiden_R'].cat.categories)

tidy_dist = (1-distM).melt(ignore_index=False)
tidy_dist['value'].hist(bins=20)
plt.yscale('log')

tidy_dist = tidy_dist.loc[tidy_dist['value'] > 0.005]

tidy_dist.columns = ['target', 'weight']
tidy_dist['source'] = tidy_dist.index
tidy_dist = tidy_dist.reset_index(drop=True)
tidy_dist = tidy_dist[['source', 'target', 'weight']]
tidy_dist = tidy_dist[tidy_dist['source'] != tidy_dist['target']]

G = nx.from_pandas_edgelist(tidy_dist, edge_attr=True)

n_label = adata.obs['leiden_R'].cat.categories.shape[0]
# pos_nodes = {x: (int(2*i/n_label),int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos_label = {x: ((int(2*i/n_label)-0.5)*2+0.5,int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos = nx.spring_layout(G, seed=1)
pos = {x:y for x,y in zip(adata.obs['leiden_R'].cat.categories, adata.uns['paga']['pos'])}
c_nodes = [adata.uns['leiden_R_colors'][list(adata.obs['leiden_R'].cat.categories).index(x)] for x in G.nodes()]
edge_colors = [c['weight'] for u, v, c in G.edges(data=True)]
vmin = min(tidy_dist.weight)
vmax = max(tidy_dist.weight)

cmap = plt.cm.Blues

plt.figure(figsize=(8,7))
nodes = nx.draw_networkx_nodes(G, pos, node_color=c_nodes)
nx.draw_networkx_labels(G, pos)
edges = nx.draw_networkx_edges(
    G,
    pos,
    node_size=10,
    arrowstyle="->",
    arrowsize=10,
    edge_color=edge_colors,
    edge_cmap=cmap,
    width=2
)
plt.axis("off")
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin = vmin, vmax=vmax))
sm._A = []
plt.colorbar(sm)
plt.savefig(str(sc.settings.figdir) + '/paga_TCRsim_leiden_R_sample.pdf', bbox_inches='tight')

df_clone_site['Tumor_Meta'] = df_clone_site['Meta'] + df_clone_site['Tumor']

a = adata[adata.obs.clone_id.isin(list(df_clone_site[(df_clone_site['LN']>0) & (df_clone_site['Tumor_Meta']>0)].index))]
df, dst, lk = ir.tl.repertoire_overlap(a, "leiden_R", inplace=False)

distM = sc_distance.squareform(dst)
np.fill_diagonal(distM, 1)
scaling_factor = distM.min()
np.fill_diagonal(distM, scaling_factor)
distM = pd.DataFrame(distM, index=a.obs['leiden_R'].cat.categories,
                     columns=a.obs['leiden_R'].cat.categories)

tidy_dist = (1-distM).melt(ignore_index=False)
tidy_dist['value'].hist(bins=20)
plt.yscale('log')

tidy_dist = tidy_dist.loc[tidy_dist['value'] > 0.005]

tidy_dist.columns = ['target', 'weight']
tidy_dist['source'] = tidy_dist.index
tidy_dist = tidy_dist.reset_index(drop=True)
tidy_dist = tidy_dist[['source', 'target', 'weight']]
tidy_dist = tidy_dist[tidy_dist['source'] != tidy_dist['target']]

# tidy_dist = tidy_dist[tidy_dist.weight > 0.1]

G = nx.from_pandas_edgelist(tidy_dist, edge_attr=True)

n_label = adata.obs['leiden_R'].cat.categories.shape[0]
# pos_nodes = {x: (int(2*i/n_label),int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos_label = {x: ((int(2*i/n_label)-0.5)*2+0.5,int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos = nx.spring_layout(G, seed=1)
pos = {x:y for x,y in zip(adata.obs['leiden_R'].cat.categories, adata.uns['paga']['pos'])}
c_nodes = [adata.uns['leiden_R_colors'][list(adata.obs['leiden_R'].cat.categories).index(x)] for x in G.nodes()]
edge_colors = [c['weight'] for u, v, c in G.edges(data=True)]
vmin = min(tidy_dist.weight)
vmax = max(tidy_dist.weight)

# cmap = plt.cm.winter
cmap = plt.cm.Blues

plt.figure(figsize=(8,7))
nodes = nx.draw_networkx_nodes(G, pos, node_color=c_nodes)
nx.draw_networkx_labels(G, pos)
edges = nx.draw_networkx_edges(
    G,
    pos,
    node_size=10,
    arrowstyle="->",
    arrowsize=10,
    edge_color=edge_colors,
    edge_cmap=cmap,
    width=2
)
plt.axis("off")
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin = vmin, vmax=vmax))
sm._A = []
plt.colorbar(sm)
plt.savefig(str(sc.settings.figdir) + '/paga_TCRsim_LN_TumorMeta_leiden_R_sample.pdf', bbox_inches='tight')

# ## Startrac
df = adata.obs
df['clone.id'] = df['clone_id']
df['patient'] = df['Sample']
df['majorCluster'] = df['cluster']
df['loc'] = df['Site']

df = df[['clone.id', 'patient', 'majorCluster', 'loc']]
df['loc'] = df['loc'].str.replace('Meta', 'Tumor')
df['Cell_Name'] = df.index
df.to_csv('../scanpy/230131/startrac.input.v2.csv', index=False)

# ## Tpex DEG
adata.uns['log1p']["base"] = None
sc.tl.rank_genes_groups(adata, 'cluster', method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

sc.pl.rank_genes_groups_dotplot(adata, n_genes=5)
sc.pl.rank_genes_groups_dotplot(
    adata,
    n_genes=4,
    values_to_plot="logfoldchanges", cmap='bwr',
    vmin=-4,
    vmax=4,
    min_logfoldchange=3,
    colorbar_title='log fold change',
    save='lfc.pdf'
)
result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {group + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

results.head(100).to_csv(str(sc.settings.figdir) + '/marker.top100.csv')

dict_result = {}

reference = 'C11-CD8-naive'

sc.tl.rank_genes_groups(adata, 'cluster', groups=['C05-CD8-Tpex'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result[reference] = results
reference = 'C04-CD8-Tex'

sc.tl.rank_genes_groups(adata, 'cluster', groups=['C05-CD8-Tpex'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result[reference] = results

reference = 'C12-CD8-Tpex'

sc.tl.rank_genes_groups(adata, 'cluster', groups=['C05-CD8-Tpex'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

result = adata.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result[reference] = results

reference = 'TIL'
a = adata[adata.obs['cluster_short'].isin(['C05','C12','C04','C06.0','C17.0','C17.1'])]
a.obs.cluster = [x if x=='C05' else reference for x in a.obs['cluster_short']]

sc.tl.rank_genes_groups(a, 'cluster', groups=['C05'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result['TIL'] = results

reference = 'LN'
a = adata[adata.obs['cluster_short'].isin(['C05', 'C11'])]
a.obs.cluster = [x if x=='C05' else reference for x in a.obs['cluster_short']]

sc.tl.rank_genes_groups(a, 'cluster', groups=['C05'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result[reference] = results

df_res =  pd.merge(dict_result['LN'], dict_result['TIL'], left_on='LN_names',
        right_on='TIL_names')
df_res.index = df_res['LN_names']
df_res = pd.merge(df_res,
         pd.DataFrame(adata[adata.obs['cluster_short'] == 'C05'].raw.to_adata().to_df().mean(), columns=['C05_mean']),
        left_index=True, right_index=True, how='left')

df_res[df_res['C05_mean'] > 0.3].plot.scatter(x='LN_logfoldchanges', y='TIL_logfoldchanges')

df_res.sort_values(by=['LN_logfoldchanges', 'TIL_logfoldchanges'], ascending=False).head(40)

df_res.to_csv('../scanpy/230131_viz/DEGs_Tpex_LNTIL.csv')

df_hit = df_res[(df_res['LN_logfoldchanges']>1)&(df_res['TIL_logfoldchanges']>1)&
      (df_res['LN_pvals_adj']<0.01)&(df_res['TIL_pvals_adj']<0.01)]

sc.pl.umap(adata, color=list(df_hit.head(20)['C11-CD8-naive_names']))

sc.pl.umap(adata, color=['GZMK', 'KLRG1', 'CMC1', 'TNFSF9', 'NR4A3', 'DUSP2', 'SMAD7', 'CXCR4'], save='Tpex')

sc.pl.umap(adata, color=list(df_res.sort_values(by=['C11-CD8-naive_logfoldchanges', 'C12-CD8-Tpex_logfoldchanges'],
                                                ascending=False).head(20)['C11-CD8-naive_names']))

sc.pl.umap(adata, color=list(df_res.sort_values(by=['C12-CD8-Tpex_logfoldchanges', 'C11-CD8-naive_logfoldchanges'],
                                                ascending=False).head(20)['C11-CD8-naive_names']))

sc.pl.umap(adata, color=['KLF2', 'GZMK', 'EIF1', 'NR4A2', 'PDCD1', 'TCF7', 'KLRG1', 'CST7', 'CCL5', 'DUSP2'])

list(adata.obs['cluster'].unique())

# ## Tpex CD4 DEGs

dict_result_CD4 = {}

reference = 'TIL'
a = adata[adata.obs['cluster_short'].isin(['C09','C06.1','C17.2'])]
a.obs.cluster = [x if x=='C09' else reference for x in a.obs['cluster_short']]

sc.tl.rank_genes_groups(a, 'cluster', groups=['C09'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result_CD4['TIL'] = results

reference = 'LN'
a = adata[adata.obs['cluster_short'].isin(['C09', 'C00', 'C03'])]
a.obs.cluster = [x if x=='C09' else reference for x in a.obs['cluster_short']]

sc.tl.rank_genes_groups(a, 'cluster', groups=['C09'], reference=reference ,method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result_CD4[reference] = results

df_res =  pd.merge(dict_result_CD4['LN'], dict_result_CD4['TIL'], left_on='LN_names',
        right_on='TIL_names')
df_res.index = df_res['LN_names']
df_res = pd.merge(df_res,
         pd.DataFrame(adata[adata.obs['cluster_short'] == 'C09'].raw.to_adata().to_df().mean(), columns=['C09_mean']),
        left_index=True, right_index=True, how='left')

df_res[df_res.C09_mean > 0.3].sort_values(by=['LN_logfoldchanges', 'TIL_logfoldchanges'], ascending=False).head(40)
df_res[df_res.C09_mean > 0.3].sort_values(by=['TIL_logfoldchanges','LN_logfoldchanges'], ascending=False).head(40)
df_res.to_csv('../scanpy/230131_viz/DEGs_TpexCD4_LNTIL.csv')

df_hit = df_res[(df_res['LN_logfoldchanges']>1)&(df_res['TIL_logfoldchanges']>1)&
      (df_res['LN_pvals_adj']<0.01)&(df_res['TIL_pvals_adj']<0.01)&
               (df_res['C09_mean']>0.3)]

with plt.rc_context({"figure.figsize": (16, 16)}):
    sc.pl.umap(adata, color='cluster', add_outline=True, legend_loc='on data',
           legend_fontsize=12, legend_fontoutline=2,frameon=False, s=20, save=False)

sc.pl.matrixplot(adata, var_names=['NMF_0', 'NMF_1', 'NMF_2', 'NMF_3', 'NMF_4', 'NMF_5', 'NMF_6', 'NMF_7', 'NMF_8', 'NMF_9'],
                groupby='leiden_R', cmap='cividis')

d = pd.crosstab(adata.obs['cluster_short'], adata.obs['Site']).T / \
    pd.crosstab(adata.obs['cluster_short'], adata.obs['Site']).sum(axis=1)
d.T.plot.bar(stacked=True, figsize=(6,3))
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_prop_Site.pdf', bbox_inches='tight')

d = pd.crosstab(adata.obs['cluster_short'], adata.obs['Site']).T / \
    pd.crosstab(adata.obs['cluster_short'], adata.obs['Site']).sum(axis=1)
d.T.plot.bar(stacked=True, figsize=(6,3))
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0)
plt.grid(None)
sns.despine()
# plt.savefig(str(sc.settings.figdir) + '/bar_prop_Site.pdf', bbox_inches='tight')

d.T.loc[['C14','C16','C17.0','C17.2','C01','C02','C10','C18','C03','C13','C15','C00','C11','C19','C12','C04','C06.0',
         'C05','C08','C17.1','C09','C06.1','C07']].plot.bar(stacked=True, figsize=(6,3))
plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_prop_Site_ordered_v2.pdf', bbox_inches='tight')

adata.obs['Tpex_CD4'] = 'Others'
adata.obs['Tpex_CD8'] = 'Others'
adata.obs.loc[adata.obs.index.isin(
    list(sc.get.obs_df(adata, keys=['TCF7', 'PDCD1', 'CD4', 'CD8A'], use_raw=True).query('TCF7>0 & PDCD1>0 & CD4>0').index)),
             'Tpex_CD4'] = 'Tpex_CD4'
adata.obs.loc[adata.obs.index.isin(
    list(sc.get.obs_df(adata, keys=['TCF7', 'PDCD1', 'CD4', 'CD8A'], use_raw=True).query('TCF7>0 & PDCD1>0 & CD8A>0').index)),
             'Tpex_CD8'] = 'Tpex_CD8'

sc.pl.umap(adata, color=['Tpex_CD8'],save='Tpex_CD8.pdf')
sc.pl.umap(adata, color=['Tpex_CD4'],save='Tpex_CD4.pdf')

sc.tl.embedding_density(adata, basis='umap', groupby='Tpex_CD8')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Tpex_CD8', save='Tpex_CD8.pdf')

sc.tl.embedding_density(adata, basis='umap', groupby='Tpex_CD4')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Tpex_CD4', save='Tpex_CD4.pdf')

sc.pl.dotplot(adata, var_names=['GZMA', 'GZMK', 'IFNG', 'ZEB2', 'DUSP4', 'TIGIT',
                                'KLRG1', 'LAG3', 'CXCR3', 'CXCR4', 'SLAMF7', 'TNFSF9', 'NR4A3'],
             groupby='cluster_short')

adata.layers['scaled'] = sc.pp.scale(adata, copy=True).X

sc.pl.heatmap(adata, var_names=['GZMA', 'GZMK', 'IFNG', 'ZEB2', 'DUSP4', 'TIGIT',
                                'KLRG1', 'LAG3', 'CXCR3', 'CXCR4', 'SLAMF7', 'TNFSF9', 'NR4A3'],
             groupby='cluster_short')
sc.pl.heatmap(adata, var_names=['GZMA', 'GZMK', 'IFNG', 'ZEB2', 'DUSP4', 'TIGIT', 'PDCD1',
                                'KLRG1', 'LAG3', 'CXCR3', 'CXCR4', 'SLAMF7', 'TNFSF9', 'NR4A3',
                               'GPR183', 'TCF7', 'IL7R', 'KLF2'],
              layer='scaled', vmin=-2, vmax=2, cmap='bwr',
             groupby='cluster_short',
             save='selected_scaled.pdf')

sc.pl.heatmap(adata, var_names=['GZMA', 'GZMK', 'IFNG', 'ZEB2', 'DUSP4', 'TIGIT', 'PDCD1',
                                'KLRG1', 'LAG3', 'CXCR3', 'CXCR4', 'SLAMF7', 'TNFSF9', 'NR4A3',
                               'KLRD1', 'CCL5', 'CCL4', 'XCL2', 'XCL1', 'NKG7', 'TNF', 'PRF1',
                               'GPR183', 'TCF7', 'IL7R', 'KLF2'],
              layer='scaled', vmin=-2, vmax=2, cmap='bwr',
             groupby='cluster_short',

              save='selected_scaled_2.pdf')

sc.pl.heatmap(adata, var_names=['CXCL13', 'DRAIC', 'QPRT', 'POU2AF1', 'PDCD1', 'CPM', 'TIGIT', 'IL21',
                                'CD79A', 'IGFBP4', 'CH25H', 'NMB', 'DUSP4', 'TNFRSF18', 'LAG3', 'DUSP6',
                                'TNFRSF4', 'TNFSF8', 'CXCR3', 'TOX', 'TOX2',
               'TCF7', 'CXCR5', 'CH25H', 'BCL6', 'QPRT', 'DRAIC', 'CCR7', 'CD79A', 'CRYBG1', 'LY96',
                                'IGFBP4',	'IL7R', 'IL6R', 'SELL', 'CXCR4', 'GPR183'],
              layer='scaled', vmin=-2, vmax=2, cmap='bwr',
             groupby='cluster_short',
              save='selected_scaled_CD4.pdf')

# ## Stratification of cluster 5
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'log10PD1'].plot.hist(bins=100)
med_ig = np.median(np.array(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'log10PD1']))

list_clone_highig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'clone_id'].unique())
list_clone_lowig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'clone_id'].unique())

adata.obs['tmp'] = 'NULL'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'tmp'] = 'high IgG4'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'tmp'] = 'low IgG4'
adata.obs.loc[adata.obs['tmp'] == 'NULL', 'tmp'] = np.nan

sc.pl.umap(adata, color=['tmp'], s=15)
dict_result = {}

reference = 'low IgG4'
a = adata[adata.obs['tmp'].isin(['high IgG4', 'low IgG4'])]

a.uns['log1p']["base"] = None

sc.tl.rank_genes_groups(a, 'tmp', groups=['high IgG4'], reference=reference,
                        method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result['C5 IgG4'] = results

list_clone_highig_unique = list(set(list_clone_highig) - (set(list_clone_highig) & set(list_clone_lowig)))
list_clone_lowig_unique = list(set(list_clone_lowig) - (set(list_clone_highig) & set(list_clone_lowig)))

adata.obs['tmp_clone'] = 'NULL'
adata.obs.loc[adata.obs['clone_id'].isin(list_clone_highig_unique), 'tmp_clone'] = 'high IgG4 clone'
adata.obs.loc[adata.obs['clone_id'].isin(list_clone_lowig_unique), 'tmp_clone'] = 'low IgG4 clone'

adata.obs.loc[adata.obs['tmp_clone'] == 'NULL', 'tmp_clone'] = np.nan

sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15)

adata.obs['tmp_clone'] = 'NULL'
adata.obs.loc[(adata.obs['clone_id'].isin(list_clone_highig_unique)&(adata.obs['leiden_R']!='5')), 'tmp_clone'] = 'high IgG4 clone'
adata.obs.loc[(adata.obs['clone_id'].isin(list_clone_lowig_unique)&(adata.obs['leiden_R']!='5')), 'tmp_clone'] = 'low IgG4 clone'

adata.obs.loc[adata.obs['tmp_clone'] == 'NULL', 'tmp_clone'] = np.nan

sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15)

reference = 'low IgG4 clone'
a = adata[adata.obs['tmp_clone'].isin(['high IgG4 clone', 'low IgG4 clone'])]

a.uns['log1p']["base"] = None

sc.tl.rank_genes_groups(a, 'tmp_clone', groups=['high IgG4 clone'], reference=reference,
                        method='t-test_overestim_var')
sc.pl.rank_genes_groups(a, n_genes=25, sharey=False)

result = a.uns['rank_genes_groups']
groups = result['names'].dtype.names
results = pd.DataFrame(
    {reference + '_' + key: result[key][group]
    for group in groups for key in ['names', 'pvals_adj', 'logfoldchanges']})

dict_result['C5 IgG4 clone'] = results

df_res =  pd.merge(dict_result['C5 IgG4'], dict_result['C5 IgG4 clone'], left_on='low IgG4_names',
        right_on='low IgG4 clone_names')
df_res.index = df_res['low IgG4_names']
df_res = pd.merge(df_res,
         pd.DataFrame(adata[adata.obs['cluster_short'] == 'C05'].raw.to_adata().to_df().mean(), columns=['C05_mean']),
        left_index=True, right_index=True, how='left')

df_res[df_res['C05_mean'] > 0.3].plot.scatter(x='low IgG4_logfoldchanges', y='low IgG4 clone_logfoldchanges')

df_res.to_csv('../scanpy/230131_viz/DEGs_C5_IgG4.csv', index=False)

df_hit = df_res[(df_res['low IgG4_logfoldchanges']>1)&(df_res['low IgG4 clone_logfoldchanges']>1)&
      (df_res['low IgG4_pvals_adj']<0.01)&(df_res['low IgG4 clone_pvals_adj']<0.01)]

sc.pl.umap(adata, color=list(df_hit.head(20)['low IgG4_names']))
sns.clustermap(pd.crosstab(adata.obs['tmp_clone'], adata.obs['leiden_R']), z_score=0, cmap='bwr')