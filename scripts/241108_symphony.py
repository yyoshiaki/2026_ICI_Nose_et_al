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

import symphonypy as sp

sc.settings.verbosity = 3  # verbosity: errors (0), warnings (1), info (2), hints (3)
sc.settings.set_figure_params(dpi=80, color_map='viridis', transparent=False, frameon=False)  # low dpi (dots per inch) yields small inline figures

import matplotlib as mpl
# 2 lines below solved the facecolor problem.
# mpl.rcParams['figure.facecolor'] = 'white'
mpl.rcParams['figure.facecolor'] = (1,1,1,1)
sc.settings.autosave = True
sc.logging.print_header()

version = '241108_symphony'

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

adata_ref = sc.read('../scanpy/230131/res.h5ad')

list_adata = []

sample = '241018_h10x_GES997_saito'
sampleID = 'GSE997'
dir_in = '../data/{}/'.format(sample)
dict_hashtag = {'PBMC':'PBMC', 'LN1':'LN',
                'LN2':'LN', 'Tumor':'Tumor'}

a = sc.read_10x_h5('../data/241018_h10x_GES997_saito/filtered_feature_bc_matrix.h5', gex_only=False)

a.var.tail(10)

a = sc.read_10x_h5(dir_in + 'filtered_feature_bc_matrix.h5', gex_only=False)
a.var_names_make_unique()
a_tcr = ir.io.read_10x_vdj(dir_in + 'filtered_contig_annotations.csv')
ir.pp.merge_with_ir(a, a_tcr)

a.obs = pd.merge(a.obs, sc.get.obs_df(a, keys=list(a.var[a.var.feature_types == 'Antibody Capture'].index)),
                                              left_index=True, right_index=True)
sce.pp.hashsolo(a, list(dict_hashtag.keys()))
a = a[:,a.var.feature_types == 'Gene Expression']

a.obs['Site'] = [dict_hashtag[x] if x in dict_hashtag.keys() else x for x in  a.obs['Classification']]
print(a.obs['Site'].value_counts())

a.obs['Sample'] = sampleID
a.obs['log10PD1'] = np.log10(a.obs['PE_Streptavidin']+1)
a.obs['log10CD279_PD_1'] = np.log10(a.obs['CD279_PD_1']+1)

a.obs.index = a.obs.index + '-' + sampleID

list_adata.append(a)

a = sc.read_10x_h5('../data/241031_h10X_GES1000_DrSaito/filtered_feature_bc_matrix.h5', gex_only=False)

a.var.tail(10)

sample = '241031_h10X_GES1000_DrSaito'
sampleID = 'GSE1000'
dir_in = '../data/{}/'.format(sample)
dict_hashtag = {'PBMC':'PBMC', 'LN1':'LN',
                'LN2':'LN', 'Tumor':'Tumor'}

a = sc.read_10x_h5(dir_in + 'filtered_feature_bc_matrix.h5', gex_only=False)
a.var_names_make_unique()
a_tcr = ir.io.read_10x_vdj(dir_in + 'filtered_contig_annotations.csv')
ir.pp.merge_with_ir(a, a_tcr)

a.obs = pd.merge(a.obs, sc.get.obs_df(a, keys=list(a.var[a.var.feature_types == 'Antibody Capture'].index)),
                                              left_index=True, right_index=True)
sce.pp.hashsolo(a, list(dict_hashtag.keys()))
a = a[:,a.var.feature_types == 'Gene Expression']

a.obs['Site'] = [dict_hashtag[x] if x in dict_hashtag.keys() else x for x in  a.obs['Classification']]
print(a.obs['Site'].value_counts())

a.obs['Sample'] = sampleID
a.obs['log10PD1'] = np.log10(a.obs['PE_Streptavidin']+1)
a.obs['log10CD279_PD_1'] = np.log10(a.obs['CD279_PD_1']+1)

a.obs.index = a.obs.index + '-' + sampleID

list_adata.append(a)

a = sc.read_10x_h5('../data/241011_h10X_GES1003_DrSaito_DNBSEQ/filtered_feature_bc_matrix.h5', gex_only=False)

a.var.tail(10)

sample = '241011_h10X_GES1003_DrSaito_DNBSEQ'
sampleID = 'GSE1003'
dir_in = '../data/{}/'.format(sample)
dict_hashtag = {'PBMC':'PBMC', 'LN1':'LN',
                'LN2':'LN', 'Tumor':'Tumor'}

a = sc.read_10x_h5(dir_in + 'filtered_feature_bc_matrix.h5', gex_only=False)
a.var_names_make_unique()
a_tcr = ir.io.read_10x_vdj(dir_in + 'filtered_contig_annotations.csv')
ir.pp.merge_with_ir(a, a_tcr)

a.obs = pd.merge(a.obs, sc.get.obs_df(a, keys=list(a.var[a.var.feature_types == 'Antibody Capture'].index)),
                                              left_index=True, right_index=True)
sce.pp.hashsolo(a, list(dict_hashtag.keys()))
a = a[:,a.var.feature_types == 'Gene Expression']

a.obs['Site'] = [dict_hashtag[x] if x in dict_hashtag.keys() else x for x in  a.obs['Classification']]
print(a.obs['Site'].value_counts())

a.obs['Sample'] = sampleID
a.obs['log10PD1'] = np.log10(a.obs['PE_Streptavidin']+1)
a.obs['log10CD279_PD_1'] = np.log10(a.obs['CD279_PD_1']+1)

a.obs.index = a.obs.index + '-' + sampleID

list_adata.append(a)

adata_val = sc.concat(list_adata)

adata_val.obs_names_make_unique()

adata_val = adata_val[adata_val.obs['has_ir']=='True']
adata_val = adata_val[~adata_val.obs['Classification'].isin(['Doublet', 'Negative'])]

adata_val.obs['Nivo'] = adata_val.obs['Sample'].isin(["GSE854", "GSE861", "GSE1000"])

# Query preprocessing
sc.pp.normalize_total(adata_val, target_sum=1e4)
# target_sum=1e4 is prefered if you use pre-built references
sc.pp.log1p(adata_val)

adata_val.raw = adata_val

# Mapping Harmony coordinates
sp.tl.map_embedding(adata_query=adata_val, adata_ref=adata_ref, key='Sample')

# Mapping UMAP coordinates
sp.tl.ingest(adata_query=adata_val, adata_ref=adata_ref)

# Labels prediction
sp.tl.transfer_labels_kNN(
    adata_query=adata_val,
    adata_ref=adata_ref,
    ref_labels="leiden_R",
)

sc.pl.umap(
    adata_val,
    color=["leiden_R", 'Site', 'Sample'],
    frameon=False,
    title="Query dataset",
    # legend_loc=None,
)

sc.pl.umap(adata_val, color=['CD8A', 'CD4', 'CCR7', 'TCF7', 'FOXP3','CXCL13', 'log10PD1'])

sc.pl.umap(adata_ref, color=['CD8A', 'CD4', 'CCR7', 'TCF7', 'FOXP3', 'CXCL13', 'log10PD1'])

adata_ref.obs['cohort'] = 'exp'
adata_val.obs['cohort'] = 'val'
adata_ref.obs['log10CD279_PD_1'] = np.nan

adata = sc.concat([adata_ref, adata_val])

pd.crosstab(adata.obs.Sample, adata.obs.leiden_R).plot.bar(stacked=True, legend=False)

adata.obs['Nivo'] = adata.obs['Sample'].isin(["GSE854", "GSE861", "GSE1000"])

ir.tl.chain_qc(adata)
ir.pl.group_abundance(adata, groupby="receptor_subtype", target_col="Site")

# using default parameters, `ir_neighbors` will compute nucleotide sequence identity
ir.pp.ir_dist(adata)
ir.tl.define_clonotypes(adata, receptor_arms="all", dual_ir="any")

ir.pl.group_abundance(adata, groupby="chain_pairing", target_col="Site")

ir.tl.chain_qc(adata)

ir.tl.clonal_expansion(adata)

sc.pl.umap(adata, color=["clonal_expansion", "clone_id_size", "chain_pairing"], save='clonotype_qc.pdf')

## STARTRAC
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

df = adata.obs
df['clone.id'] = df['clone_id']
df['patient'] = df['Sample']
df['majorCluster'] = df['cluster']
df['loc'] = df['Site']

df = df[['clone.id', 'patient', 'majorCluster', 'loc']]
df['loc'] = df['loc'].str.replace('Meta', 'Tumor')
df['Cell_Name'] = df.index
df.to_csv('../scanpy/241108_symphony/startrac.input.v3.csv', index=False)

adata.write(results_file)

# ## Resume

adata = sc.read(results_file)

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

# ## only Nivo

adata = adata[adata.obs['Nivo']].copy()

sc.pl.umap(
    adata,
    color=["leiden_R", 'Site', 'cohort', 'Sample'],
    frameon=False,
)

sc.pl.umap(adata, color=['CD8A', 'CD4', 'CCR7', 'TCF7', 'FOXP3','CXCL13', 'log10PD1'])

pd.crosstab(adata.obs.Sample, adata.obs.leiden_R).plot.bar(stacked=True, legend=False)

sc.pl.stacked_violin(adata, var_names=['log10PD1', 'PDCD1'], groupby='cluster_short', swap_axes=True, figsize=(8,2))

sc.pl.umap(adata, color=['log10PD1'], cmap='magma', save='_Nivo_log10PD1')

sc.pl.umap(adata, color=["clonal_expansion", "clone_id_size", "chain_pairing", 'Sample'], save='clonotype_qc.pdf')

sc.pl.umap(adata, color=['Sample'])

ir.pp.ir_dist(
    adata,
    metric="alignment",
    sequence="aa",
    cutoff=15,
)

ir.tl.define_clonotype_clusters(
    adata, sequence="aa", metric="alignment", receptor_arms="all", dual_ir="any"
)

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

df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)
df_clone_site.sort_values(by='clone_id_size', ascending=False).head(20)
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
plt.colorbar(sm, ax=plt.gca())
plt.savefig(str(sc.settings.figdir) + '/paga_TCRsim_leiden_R_sample.pdf', bbox_inches='tight')

# ## Stratification of cluster 5

adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'log10PD1'].plot.hist(bins=100)

med_ig = np.median(np.array(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'log10PD1']))

list_clone_highig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'clone_id'].unique())
list_clone_lowig = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'clone_id'].unique())

adata.obs['tmp'] = 'NULL'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']>=med_ig), 'tmp'] = 'high IgG4'
adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN')&(adata.obs['log10PD1']<med_ig), 'tmp'] = 'low IgG4'
adata.obs.loc[adata.obs['tmp'] == 'NULL', 'tmp'] = np.nan

sc.pl.umap(adata, color=['tmp'], s=15, save='clone_c5')

dict_result = {}

reference = 'low IgG4'
a = adata[adata.obs['tmp'].isin(['high IgG4', 'low IgG4'])]

# a.uns['log1p']["base"] = None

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

sc.pl.umap(adata, color=['tmp_clone'], sort_order=True, s=15, save='C5_shared_clone')

reference = 'low IgG4 clone'
a = adata[adata.obs['tmp_clone'].isin(['high IgG4 clone', 'low IgG4 clone'])]

# a.uns['log1p']["base"] = None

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

df_res.to_csv(f'../scanpy/{version}/DEGs_C5_IgG4.csv', index=False)

adata.obs['cat'] = adata.obs['Sample'].astype(str) + adata.obs['tmp_clone'].astype(str)
df = adata.obs[['tmp_clone', 'cat', 'leiden_R']]
df = df[~df['tmp_clone'].isna()]

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C5IgG4highlowclone.pdf', bbox_inches='tight')

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C5IgG4highlowclone.pdf', bbox_inches='tight')

((pd.crosstab(df.cat, df.leiden_R).T / pd.crosstab(df.cat, df.leiden_R).sum(axis=1)).T).to_csv(str(sc.settings.figdir) + '/bar_C5IgG4highlowclone.csv')

(pd.crosstab(df.cat, df.leiden_R)).plot.bar(stacked=True,
                                                                                                 color=[{clu: col for clu,col in zip(df.leiden_R.cat.categories, adata.uns['leiden_R_colors'])}[x] for x in df.leiden_R.cat.categories if x in df.leiden_R.unique() ])
plt.legend(bbox_to_anchor=(1.05, 1),
                         loc='upper left', borderaxespad=0.)
plt.grid(None)
sns.despine()
plt.savefig(str(sc.settings.figdir) + '/bar_C5IgG4highlowclone)absolutenum.pdf', bbox_inches='tight')

list_clone = list(adata.obs.loc[(adata.obs['leiden_R'] == '5')&(adata.obs['Site']=='LN'), 'clone_id'].unique())

adata.obs['Sample'].unique()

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

# ## C8 IgG high low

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

sc.pl.umap(adata, color=["clonal_expansion"])

df_cross = pd.crosstab(adata.obs['leiden_R'], adata.obs['clonal_expansion'])

df_cross_freq = (df_cross.T / df_cross.sum(axis=1)).T

df_cross_freq[['2', '>= 3']].sum(axis=1)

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

# ## nonNIVO

adata = sc.read(results_file)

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

df_clone_site.query('LN == 0 & Tumor_Meta ==0')

a.obs['leiden_R'].value_counts()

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

