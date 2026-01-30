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

version = '230131'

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

list_adata = []

sample = '230116_h10XTCR_saito'
sampleID = 'GSE854'
dir_in = '../data/{}/'.format(sample)
dict_hashtag = {'Hashtag1':'PBMC', 'Hashtag2':'Tumor',
                'Hashtag3':'LN', 'Hashtag4':'LN'}

adata = sc.read_10x_h5(dir_in + 'filtered_feature_bc_matrix.h5', gex_only=False)
adata.var_names_make_unique()
a_tcr = ir.io.read_10x_vdj(dir_in + 'filtered_contig_annotations.csv')
ir.pp.merge_with_ir(adata, a_tcr)

adata.obs = pd.merge(adata.obs, sc.get.obs_df(adata, keys=list(adata.var[adata.var.feature_types == 'Antibody Capture'].index)),
                                              left_index=True, right_index=True)
sce.pp.hashsolo(adata, list(dict_hashtag.keys()))
adata = adata[:,adata.var.feature_types == 'Gene Expression']

adata.obs['Site'] = [dict_hashtag[x] if x in dict_hashtag.keys() else x for x in  adata.obs['Classification']]
print(adata.obs['Site'].value_counts())

adata.obs['Sample'] = sampleID
adata.obs['log10PD1'] = np.log10(adata.obs['PE_Streptavidin']+1)

adata.obs.index = adata.obs.index + '-' + sampleID

list_adata.append(adata)

sample = '230125_h10XTCR_saito'
sampleID = 'GSE861'
dir_in = '../data/{}/'.format(sample)
dict_hashtag = {'hashtag1':'PBMC', 'hashtag2':'Tumor',
                'hashtag3':'LN', 'hashtag4':'Meta'}

adata = sc.read_10x_h5(dir_in + 'filtered_feature_bc_matrix.h5', gex_only=False)
adata.var_names_make_unique()
a_tcr = ir.io.read_10x_vdj(dir_in + 'filtered_contig_annotations.csv')
ir.pp.merge_with_ir(adata, a_tcr)

adata.obs = pd.merge(adata.obs, sc.get.obs_df(adata, keys=list(adata.var[adata.var.feature_types == 'Antibody Capture'].index)),
                                              left_index=True, right_index=True)
sce.pp.hashsolo(adata, list(dict_hashtag.keys()))
adata = adata[:,adata.var.feature_types == 'Gene Expression']

adata.obs['Site'] = [dict_hashtag[x] if x in dict_hashtag.keys() else x for x in  adata.obs['Classification']]
print(adata.obs['Site'].value_counts())

adata.obs['Sample'] = sampleID
adata.obs['log10PD1'] = np.log10(adata.obs['PE_Streptavidin']+1)

adata.obs.index = adata.obs.index + '-' + sampleID

list_adata.append(adata)

adata = sc.concat(list_adata)

adata.obs_names_make_unique()

adata = adata[adata.obs['has_ir']=='True']
adata = adata[~adata.obs['Classification'].isin(['Doublet', 'Negative'])]

adata.var['mt'] = adata.var_names.str.startswith('MT-')  # annotate the group of mitochondrial genes as 'mt'
sc.pp.calculate_qc_metrics(adata, qc_vars=['mt'], percent_top=None, log1p=False, inplace=True)

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

adata.raw = adata

adata = adata[:,~adata.var.index.str.startswith(('TRAV', 'TRBV', 'TRAJ', 'TRBJ'))]
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)

adata = adata[:, adata.var.highly_variable]

cell_cycle_genes = [x.strip() for x in open('../data/regev_lab_cell_cycle_genes.txt')]
s_genes = cell_cycle_genes[:43]
g2m_genes = cell_cycle_genes[43:]
cell_cycle_genes = [x for x in cell_cycle_genes if x in adata.var_names]
sc.tl.score_genes_cell_cycle(adata, s_genes=s_genes, g2m_genes=g2m_genes)

sc.pp.regress_out(adata, ['total_counts', 'pct_counts_mt', 'S_score', 'G2M_score'])
sc.pp.scale(adata)

sc.tl.pca(adata, svd_solver='arpack')
sce.pp.harmony_integrate(adata, 'Sample')
sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=seed)
sc.tl.umap(adata)
sc.tl.leiden(adata)
sc.tl.rank_genes_groups(adata, 'leiden', method='t-test')
sc.pl.rank_genes_groups(adata, n_genes=25, sharey=False)

with plt.rc_context({"figure.figsize": (10, 10)}):
    sc.pl.umap(adata, color='leiden', legend_loc='on data', title='',
               frameon=False, save='leiden.large.raw.pdf', s=40)

sc.tl.leiden(adata, resolution=.3, restrict_to=('leiden',['6']), random_state=seed, key_added='leiden_R')
sc.tl.leiden(adata, resolution=.2, restrict_to=('leiden_R',['17']), random_state=seed, key_added='leiden_R')
# sc.tl.leiden(adata, resolution=.4, restrict_to=('leiden_R',['17']), random_state=seed, key_added='leiden_R')
# sc.tl.leiden(adata, resolution=.5, restrict_to=('leiden_R',['1']), random_state=seed, key_added='leiden_R')

with plt.rc_context({"figure.figsize": (10, 10)}):
    sc.pl.umap(adata, color='leiden_R', legend_loc='on data', title='',
               frameon=False, save='leidenR.large.pdf', s=20)

sc.pl.dotplot(adata, var_names=['CD4', 'CD8A'], groupby='leiden_R')

sc.tl.embedding_density(adata, basis='umap', groupby='Site')
sc.pl.embedding_density(adata, basis='umap', key='umap_density_Site', save='site.pdf')

sc.pl.umap(adata, color=['log10PD1'], cmap='magma')
sc.pl.umap(adata[adata.obs['Sample']=='GSE854'], color=['log10PD1'], cmap='magma')
sc.pl.umap(adata[adata.obs['Sample']=='GSE861'], color=['log10PD1'], cmap='magma')
sc.pl.rank_genes_groups_dotplot(adata)

ir.tl.chain_qc(adata)
ir.pl.group_abundance(adata, groupby="receptor_subtype", target_col="Site")

# using default parameters, `ir_neighbors` will compute nucleotide sequence identity
ir.pp.ir_dist(adata)
ir.tl.define_clonotypes(adata, receptor_arms="all", dual_ir="any")

ir.pl.group_abundance(adata, groupby="chain_pairing", target_col="Site")

ir.pp.ir_dist(
    adata,
    metric="alignment",
    sequence="aa",
    cutoff=15,
)

ir.tl.define_clonotype_clusters(
    adata, sequence="aa", metric="alignment", receptor_arms="all", dual_ir="any"
)

ir.tl.chain_qc(adata)
ir.tl.clonal_expansion(adata)
sc.pl.umap(adata, color=["clonal_expansion", "clone_id_size", "chain_pairing"], save='clonotype_qc.pdf')

adata.obs.clone_id_size.sort_values()
df_clone_site = pd.crosstab(adata.obs['clone_id'], adata.obs['Site'])
df_clone_site['clone_id_size'] = df_clone_site.sum(axis=1)
df_clone_site.sort_values(by='clone_id_size', ascending=False).head(20)

sc.pl.umap(adata, groups=list(df_clone_site.sort_values(
    by='clone_id_size', ascending=False).head(10).index),
           color=['clone_id'], s=20,
          palette=cycler(color=mpl_cm.Dark2_r.colors))

df_clone_site[(df_clone_site['LN'] > 0) & (df_clone_site['Meta'] > 0)]
df_clone_site[(df_clone_site['LN'] > 0) & \
                                            (df_clone_site['Meta'] > 0)
                                           ].sort_values(
    by='clone_id_size', ascending=False).head(20)

sc.pl.umap(adata, groups=list(df_clone_site[(df_clone_site['LN'] > 0) & \
                                            (df_clone_site['Meta'] > 0)
                                           ].sort_values(
    by='clone_id_size', ascending=False).head(20).index),
           color=['clone_id'], s=20,
          palette=cycler(color=mpl_cm.Dark2_r.colors))

sc.pl.umap(adata, groups=list(df_clone_site[(df_clone_site['LN'] > 0) & \
                                            (df_clone_site['Tumor'] > 0)
                                           ].sort_values(
    by='clone_id_size', ascending=False).head(20).index),
           color=['clone_id'], s=20,
          palette=cycler(color=mpl_cm.Dark2_r.colors))

ir.tl.repertoire_overlap(adata, "leiden_R")
ir.pl.repertoire_overlap(adata, "leiden_R")

ir.tl.repertoire_overlap(adata, "Site")
ir.pl.repertoire_overlap(adata, "Site")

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

tidy_dist = tidy_dist.loc[tidy_dist['value'] > 0.0004]

tidy_dist.columns = ['target', 'weight']
tidy_dist['source'] = tidy_dist.index
tidy_dist = tidy_dist.reset_index(drop=True)
tidy_dist = tidy_dist[['source', 'target', 'weight']]
tidy_dist = tidy_dist[tidy_dist['source'] != tidy_dist['target']]

distM = sc_distance.squareform(dst)
np.fill_diagonal(distM, 1)
scaling_factor = distM.min()
np.fill_diagonal(distM, scaling_factor)
distM = pd.DataFrame(distM, index=adata.obs['leiden_R'].cat.categories,
                     columns=adata.obs['leiden_R'].cat.categories)

tidy_dist = (1-distM).melt(ignore_index=False)

plt.figure(figsize=(10,10))
sns.heatmap(1-distM, square=True, vmax=0.04, cmap='gist_ncar')

sc.tl.paga(adata, groups='leiden_R')
sc.pl.paga_compare(adata, basis='umap', layout='fr', root=2, threshold=0.2, save=False, add_pos=True)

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

cmap = plt.cm.winter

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

# # label transfer
sc.pl.dotplot(adata, var_names=['CD4', 'CD8A'], groupby='leiden_R')
list_CD4T = ['0', '1', '2', '3', '6,1', '7', '9', '13', '15', '17,2']
adata_query_cd4 = adata[adata.obs.leiden_R.isin(list_CD4T)]
sc.pl.umap(adata_query_cd4, color=['CD4', 'CD8A', 'leiden'])
adata_ref = sc.read('../../NGS_public/GSE156728_pancancer_T_scRNAseq/scanpy/220728_EDA_CD4_yy/res.h5ad')

sp.tl.map_embedding(adata_query_cd4, adata_ref, key='Sample')
sp.tl.per_cell_confidence(adata_query_cd4, adata_ref)
sp.tl.transfer_labels_kNN(adata_query_cd4, adata_ref, 'meta.cluster')
# -> adata_query.obs[labels] <- transferred labels (via sklearn kNN)
sc.pp.neighbors(adata_ref, use_rep="X_pca_harmony")
sc.tl.umap(adata_ref)
sp.tl.ingest(adata_query_cd4, adata_ref)
sc.pl.umap(adata_query_cd4, color=['meta.cluster'])
adata_query_cd8 = adata[~adata.obs.leiden_R.isin(list_CD4T)]
adata_ref = sc.read('../../NGS_public/GSE156728_pancancer_T_scRNAseq/scanpy/220728_EDA_CD8_yy/res.h5ad')

sp.tl.map_embedding(adata_query_cd8, adata_ref, key='Sample')
sp.tl.per_cell_confidence(adata_query_cd8, adata_ref)
sp.tl.transfer_labels_kNN(adata_query_cd8, adata_ref, 'meta.cluster')
# -> adata_query.obs[labels] <- transferred labels (via sklearn kNN)

sc.pp.neighbors(adata_ref, use_rep="X_pca_harmony")
sc.tl.umap(adata_ref)
sp.tl.ingest(adata_query_cd8, adata_ref)
# -> adata_query.obsm["X_umap"] <- mapped to the reference's UMAP coords

sc.pl.umap(adata_query_cd8, color=['meta.cluster'])
adata.obs = pd.merge(adata.obs, pd.concat([adata_query_cd4.obs[['meta.cluster']], adata_query_cd8.obs[['meta.cluster']]]), how='left',
        left_index=True, right_index=True)

adata.uns['repertoire_overlap'] = None

# ## pseudotime

adata.uns['iroot'] = np.flatnonzero(adata.obs['leiden']  == '5')[0]
sc.tl.dpt(adata)
adata_ticd8 = adata[(~adata.obs.leiden_R.isin(list_CD4T)) & (adata.obs.Site.isin(['Tumor', 'Meta'])) & (adata.obs.leiden_R != '14')]
sc.pl.umap(adata_ticd8,
           color=['dpt_pseudotime', 'leiden'])
adata.write(results_file)
adata.raw.to_adata().write(results_file_cellxgene)

# ## table for startrac

df = adata.obs
df['clone.id'] = df['clone_id']
df['patient'] = df['Sample']
df['majorCluster'] = df['leiden']
df['loc'] = df['Site']
df = df[['clone.id', 'patient', 'majorCluster', 'loc']]
df['loc'].unique()
df['loc'] = df['loc'].str.replace('Meta', 'Tumor')
df['Cell_Name'] = df.index

df.to_csv('../scanpy/230131/startrac.input.csv', index=False)
