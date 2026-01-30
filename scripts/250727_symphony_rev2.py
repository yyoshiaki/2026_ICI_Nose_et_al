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

version = '250727_symphony_rev2'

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

adata = sc.read('../scanpy/241108_symphony/241108_symphony.h5ad')

sc.pl.umap(
    adata,
    color=["leiden_R", 'Site', 'Sample'],
    frameon=False,
    title="Query dataset",
    # legend_loc=None,
)

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[~adata.obs['Nivo']], keys=['log10PD1'], groupby='cluster_short', rotation=90, save='log10Nivo_nonNivo.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[~adata.obs['Nivo']], keys=['PDCD1'], groupby='cluster_short', rotation=90, save='PDCD1_nonNivo.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[~adata.obs['Nivo']], keys=['log10CD279_PD_1'], groupby='cluster_short',
                 rotation=90, save='log10PD1_nonNivo.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[adata.obs['Nivo']], keys=['log10PD1'], groupby='cluster_short', rotation=90, save='log10Nivo_Nivo.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    ax = sc.pl.violin(adata[adata.obs['Nivo']], keys=['log10PD1'],
                 groupby='cluster_short', rotation=90, show=False, save=False)
    ax.set_ylim(bottom=0, top=adata[adata.obs['Nivo']].obs['log10PD1'].max())
    ax.set_yticks([0, 2.5])
    # ax.set_ylim(bottom=0, top=100)
    ax.figure.savefig('../scanpy/241108_symphony/graph/violinlog10Nivo_Nivo_scale.pdf', bbox_inches='tight')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    ax = sc.pl.violin(adata[~adata.obs['Nivo']], keys=['log10PD1'],
                 groupby='cluster_short', rotation=90, show=False, save=False)
    ax.set_ylim(bottom=0, top=adata[adata.obs['Nivo']].obs['log10PD1'].max())
    ax.set_yticks([0, 2.5])
    # ax.set_ylim(bottom=0, top=100)
    ax.figure.savefig('../scanpy/241108_symphony/graph/violinlog10Nivo_nonNivo_scale.pdf', bbox_inches='tight')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[adata.obs['Nivo']], keys=['PDCD1'], groupby='cluster_short', rotation=90, save='PDCD1_Nivo.pdf')

with plt.rc_context({"figure.figsize": (8, 1.5)}):
    sc.pl.violin(adata[adata.obs['Nivo']], keys=['log10CD279_PD_1'], groupby='cluster_short',
                 rotation=90, save='log10PD1_Nivo.pdf')

sc.pl.umap(
    adata,
    color=["leiden_R", 'Site', 'cohort', 'Sample'],
    frameon=False,
    save='all'
)

## only Nivo
adata = adata[adata.obs['Nivo']].copy()

sc.pl.umap(
    adata,
    color=["leiden_R", 'Site', 'cohort', 'Sample'],
    frameon=False,
)

sc.tl.embedding_density(adata, basis='umap', groupby='Site')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Site', save='Site.pdf')

df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)

list_clone_lntfh = list(set(adata.obs.loc[(adata.obs['Site'] == 'LN') & (adata.obs['leiden_R']=='9'), 'clone_id']))

adata_t = adata[adata.obs['Site'].isin(['Tumor', 'Meta'])].copy()
adata_t.obs['tfh_clone'] = np.nan
adata_t.obs.loc[adata_t.obs['clone_id'].isin(list_clone_lntfh), 'tfh_clone'] = 'shared_LN_TFH'
sc.pl.umap(adata_t, color=['tfh_clone'], frameon=False, save='TFH_clone.pdf')

adata.obs['tmp_clone'] = 'NULL'
adata.obs.loc[(adata.obs['clone_id'].isin(list_clone_lntfh)&(adata.obs['leiden_R']!='9')), 'tmp_clone'] = 'C9 shared clone'

adata.obs.loc[adata.obs['tmp_clone'] == 'NULL', 'tmp_clone'] = np.nan

sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15, save='C9_shared_clone')

adata.obs['cat'] = adata.obs['Sample'].astype(str) + adata.obs['tmp_clone'].astype(str)
df = adata.obs[['tmp_clone', 'cat', 'leiden_R']]
df = df[~df['tmp_clone'].isna()]

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C9lone.pdf', bbox_inches='tight')

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).to_csv(str(sc.settings.figdir) + '/bar_C9clone.csv')

(pd.crosstab(df.cat, df.leiden_R)).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C9_absolutenum.pdf', bbox_inches='tight')

list_clone = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'clone_id'].unique())

df = adata.obs
df = df[(df.leiden_R!='5') & (df.clone_id.isin(list_clone))]
df['cat'] = df['Sample']

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C5sharedclone.pdf', bbox_inches='tight')

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).T.to_csv(str(sc.settings.figdir) + '/bar_C5sharedclone.csv')

# th = 1.3
th = adata.obs['log10PD1'].median()
adata.obs['log10PD1'].plot.hist(bins=50)
plt.vlines(th, 0, 2200, color='k', linestyles='--')

adata.obs['is_Nivo'] = (adata.obs['log10PD1'] > th)
adata.obs['is_Nivo'] = adata.obs['is_Nivo'].astype(str)
sc.pl.umap(adata, color=['log10PD1', 'is_Nivo'])
df_nivo = pd.crosstab(adata.obs['leiden_R'], adata.obs['is_Nivo'])
df_nivo = (df_nivo.T / df_nivo.sum(axis=1)).T
plt.figure(figsize=(6,3))
df_nivo['True'].plot.bar()
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_IgG4high.pdf', bbox_inches='tight')

## C8 IgG high low
adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC'), 'log10PD1'].plot.hist(bins=100)
med_ig = np.median(np.array(adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC'), 'log10PD1']))

list_clone_highig = list(adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC')&(adata.obs['log10PD1']>=med_ig), 'clone_id'].unique())
list_clone_lowig = list(adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC')&(adata.obs['log10PD1']<med_ig), 'clone_id'].unique())

adata.obs['tmp'] = 'NULL'
adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC')&(adata.obs['log10PD1']>=med_ig), 'tmp'] = 'high IgG4'
adata.obs.loc[(adata.obs['leiden_R'] == '8')&(adata.obs['Site']=='PBMC')&(adata.obs['log10PD1']<med_ig), 'tmp'] = 'low IgG4'
adata.obs.loc[adata.obs['tmp'] == 'NULL', 'tmp'] = np.nan

sc.pl.umap(adata, color=['tmp'], s=15, title='C8 PBMC', save='clone_c8')

list_clone_highig_unique = list(set(list_clone_highig) - (set(list_clone_highig) & set(list_clone_lowig)))
list_clone_lowig_unique = list(set(list_clone_lowig) - (set(list_clone_highig) & set(list_clone_lowig)))

adata.obs['tmp_clone'] = 'NULL'
adata.obs.loc[adata.obs['clone_id'].isin(list_clone_highig_unique), 'tmp_clone'] = 'high IgG4 clone'
adata.obs.loc[adata.obs['clone_id'].isin(list_clone_lowig_unique), 'tmp_clone'] = 'low IgG4 clone'
adata.obs.loc[adata.obs['tmp_clone'] == 'NULL', 'tmp_clone'] = np.nan
sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15)

adata.obs['cat'] = adata.obs['Sample'].astype(str) + adata.obs['tmp_clone'].astype(str)
df = adata.obs[['tmp_clone', 'cat', 'leiden_R']]
df = df[~df['tmp_clone'].isna()]
((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C8IgG4highlowclone.pdf', bbox_inches='tight')

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).to_csv(str(sc.settings.figdir) + '/bar_C8IgG4highlowclone.csv')

adata.obs['cat'] = adata.obs['Sample'].astype(str) + adata.obs['tmp_clone'].astype(str)
df = adata.obs[['tmp_clone', 'cat', 'leiden_R']]
df = df[~df['tmp_clone'].isna()]
((pd.crosstab(df.cat, df.leiden_R))).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C8IgG4highlowclone_absolutenum.pdf', bbox_inches='tight')

df_cross_freq = (df_cross.T / df_cross.sum(axis=1)).T

df = adata.obs
th = df.loc[df['leiden_R'] == '8', 'log10PD1'].median()
df['cluster'] = df['leiden_R'].astype(str)
df.loc[(df['leiden_R']=='8')&(df['log10PD1']>=th),'cluster'] = 'C8_IgG4high'
df.loc[(df['leiden_R']=='8')&(df['log10PD1']<th),'cluster'] = 'C8_IgG4low'

df['clone.id'] = df['clone_id']
df['patient'] = df['Sample']
df['majorCluster'] = df['cluster']
df['loc'] = df['Site']

df = df[['clone.id', 'patient', 'majorCluster', 'loc']]
df['loc'] = df['loc'].str.replace('Meta', 'Tumor')
df['Cell_Name'] = df.index
df.to_csv('../scanpy/241108_symphony/startrac.input.C8split.csv', index=False)
from scipy.spatial import distance as sc_distance
import networkx as nx
import matplotlib as mpl

adata_ref = sc.read('../scanpy/230131/res.h5ad')

df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)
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
G = nx.from_pandas_edgelist(tidy_dist, edge_attr=True)

n_label = adata.obs['leiden_R'].cat.categories.shape[0]
# pos_nodes = {x: (int(2*i/n_label),int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos_label = {x: ((int(2*i/n_label)-0.5)*2+0.5,int(i%(n_label/2)))
#        for i,x in enumerate(adata.obs['cluster_L2'].cat.categories)}
# pos = nx.spring_layout(G, seed=1)
pos = {x:y for x,y in zip(adata_ref.obs['leiden_R'].cat.categories, adata_ref.uns['paga']['pos'])}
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
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=vmin, vmax=vmax))
sm.set_array([])

df_cross_freq = (df_cross.T / df_cross.sum(axis=1)).T

df = adata.obs
sns.heatmap(pd.pivot_table(tidy_dist, index='source', columns='target', values='weight').fillna(0),
square=True, cmap='Blues')
plt.savefig(str(sc.settings.figdir) + '/Nivo_TCRsim_heatmap.pdf', bbox_inches='tight')

# ## nonNIVO
adata = sc.read('../scanpy/241108_symphony/241108_symphony.h5ad')
adata = adata[~adata.obs['Nivo']].copy()

sc.pl.umap(
    adata,
    color=["leiden_R", 'Site', 'cohort', 'Sample'],
    frameon=False,
)

df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)
df_clone_site.sort_values(by='clone_id_size', ascending=False).head(20)
# df_clone_site['Tumor_Meta'] = df_clone_site['Meta'] + df_clone_site['Tumor']
df_clone_site['Tumor_Meta'] = df_clone_site['Tumor']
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

tidy_dist = tidy_dist.loc[tidy_dist['value'] > 0.05]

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
pos = {x:y for x,y in zip(adata_ref.obs['leiden_R'].cat.categories, adata_ref.uns['paga']['pos'])}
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
sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(vmin=vmin, vmax=vmax))
sm.set_array([])
plt.colorbar(sm, ax=plt.gca())
plt.savefig(str(sc.settings.figdir) + '/paga_TCRsim_leiden_R_sample_nonNIVO.pdf', bbox_inches='tight')

plt.figure(figsize=(8,8))
sns.heatmap(pd.pivot_table(tidy_dist, index='source', columns='target', values='weight').fillna(0),
square=True, cmap='Blues')
plt.savefig(str(sc.settings.figdir) + '/Nivo_TCRsim_heatmap.pdf', bbox_inches='tight')

# ## Non nivo IgG4 binding
adata_nonnivo = sc.read(results_file)
adata_nonnivo = adata_nonnivo[~adata_nonnivo.obs['Nivo']]

th = 1.0791812

adata_nonnivo.obs['is_Nivo'] = (adata_nonnivo.obs['log10PD1'] > th)
adata_nonnivo.obs['is_Nivo'] = adata_nonnivo.obs['is_Nivo'].astype(str)

df_nivo = pd.crosstab(adata_nonnivo.obs['leiden_R'], adata_nonnivo.obs['is_Nivo'])
df_nivo = (df_nivo.T / df_nivo.sum(axis=1)).T

plt.figure(figsize=(6,3))
df_nivo['True'].plot.bar()
plt.grid(None)
sns.despine()
plt.ylim(0,1)
plt.savefig(str(sc.settings.figdir) + '/bar_Nivoneg_IgG4high.pdf', bbox_inches='tight')