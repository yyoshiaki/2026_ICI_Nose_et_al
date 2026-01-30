library(tidyverse)
library(ggrepel)
library(ggrastr)
library(ggh4x)

df <- read_csv('./scanpy/230131_viz/DEGs_Tpex_LNTIL.csv')
# th_padj <- 0.05
# th_lfc <- 1

# df <- df %>% filter(C05_mean > 0.5) %>% 
#   filter(TIL_pvals_adj < 0.05 | LN_pvals_adj < 0.05)  %>% 
#   filter(abs(TIL_logfoldchanges) > 1 | abs(LN_logfoldchanges) > 1) 

df <- df %>% 
  filter(C05_mean > 0.3) %>% 
  mutate(
    Significance = case_when(TIL_pvals_adj < 0.05 & abs(TIL_logfoldchanges) > 1 & LN_pvals_adj < 0.05 & abs(LN_logfoldchanges) > 1 ~ "Both",
                           LN_pvals_adj < 0.05 & abs(LN_logfoldchanges) > 1 ~ "LN",
                           TIL_pvals_adj < 0.05 & abs(TIL_logfoldchanges) > 1 ~ "TIL",
                           TRUE ~ "Not Significant"
    ))

df$Significance <- factor(df$Significance, levels = c('Both', 'TIL', 'LN', 'Not Significant'))

ggplot(df, aes(LN_logfoldchanges, TIL_logfoldchanges, label = TIL_names)) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel() +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/TpexDEGs.pdf', width = 16, height = 16)


sel.genes <- c('GZMA', 'GZMK', 'IFNG', 'XEB2', 'DUSP4', 'TIGIT', 'KLRG1', 'LAG3', 'CXCR3', 'CXCR4', 'SLAMF7', 'TNFSF9', 'NR4A3', 'PDCD1', 'GPR183',
               'NKG7', 'RGS1', 'HLA-DRB1', 'HLA-DQA1', 'TCF7', 'KLF2', 'AREG', 'CD55', 'CST7', 'ZEB2', 'CD74', 'CYTOR', 'IFI6', 'CD7', 'OXNAD1', 'LTB', 'EGR1',
               'IL7R', 'FOSB', 'SMAD7', 'KLRD1', 'CCL5', 'CCL4', 'XCL2', 'XCL1', 'NKG7', 'TNF', 'PRF1')
ggplot(df, aes(LN_logfoldchanges, TIL_logfoldchanges, label = ifelse(TIL_names %in% sel.genes, TIL_names, ""))) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel(box.padding = 0.5, max.overlaps = Inf) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/TpexDEGs.mean0.3.sellavels.pdf', width = 5, height = 4)



# CD4

df <- read_csv('./scanpy/230131_viz/DEGs_TpexCD4_LNTIL.csv')
# th_padj <- 0.05
# th_lfc <- 1

# df <- df %>% filter(C05_mean > 0.5) %>% 
#   filter(TIL_pvals_adj < 0.05 | LN_pvals_adj < 0.05)  %>% 
#   filter(abs(TIL_logfoldchanges) > 1 | abs(LN_logfoldchanges) > 1) 

df <- df %>% 
  filter(C09_mean > 0.3) %>% 
  mutate(
    Significance = case_when(TIL_pvals_adj < 0.05 & abs(TIL_logfoldchanges) > 1 & LN_pvals_adj < 0.05 & abs(LN_logfoldchanges) > 1 ~ "Both",
                             LN_pvals_adj < 0.05 & abs(LN_logfoldchanges) > 1 ~ "LN",
                             TIL_pvals_adj < 0.05 & abs(TIL_logfoldchanges) > 1 ~ "TIL",
                             TRUE ~ "Not Significant"
    ))

df$Significance <- factor(df$Significance, levels = c('Both', 'TIL', 'LN', 'Not Significant'))

ggplot(df, aes(LN_logfoldchanges, TIL_logfoldchanges, label = TIL_names)) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel() +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/TpexCD4DEGs.pdf', width = 16, height = 16)


sel.genes <- c('CXCL13', 'DRAIC', 'QPRT', 'POU2AF1', 'PDCD1', 'CPM', 'TIGIT', 'IL21', 'CD79A', 'IGFBP4', 'CH25H', 'NMB', 'DUSP4', 'TNFRSF18', 'LAG3', 'DUSP6', 'TNFRSF4', 'TNFSF8', 'CXCR3', 'TCF7', 
               'TCF7', 'CXCR5', 'CH25H', 'BCL6', 'QPRT', 'DRAIC', 'CCR7', 'CD79A', 'CRYBG1', 'LY96', 'IGFBP4',	'IL7R', 'IL6R', 'SELL', 'CXCR4', 'GPR183')

ggplot(df, aes(LN_logfoldchanges, TIL_logfoldchanges, label = ifelse(TIL_names %in% sel.genes, TIL_names, ""))) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel(box.padding = 0.5, max.overlaps = Inf) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/TpexCD4DEGs.mean0.3.sellavels.pdf', width = 5, height = 4)


# C5 IgG4 clones
df <- read_csv('./scanpy/230131_viz/DEGs_C5_IgG4.csv')

df <- df %>% 
  filter(C05_mean > 0.3) %>% 
  mutate(
    Significance = case_when(`low IgG4_pvals_adj` < 0.05 & abs(`low IgG4_logfoldchanges`) > 1 & `low IgG4 clone_pvals_adj` < 0.05 & abs(`low IgG4 clone_logfoldchanges`) > 1 ~ "Both",
                             `low IgG4 clone_pvals_adj` < 0.05 & abs(`low IgG4 clone_logfoldchanges`) > 1 ~ "IgG4 clone",
                             `low IgG4_pvals_adj` < 0.05 & abs(`low IgG4_logfoldchanges`) > 1 ~ "IgG4",
                             TRUE ~ "Not Significant"
    ))

df$Significance <- factor(df$Significance, levels = c('Both', 'IgG4 clone', 'IgG4', 'Not Significant'))

ggplot(df, aes(`low IgG4_logfoldchanges`, `low IgG4 clone_logfoldchanges`, label = `low IgG4_names`)) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel() +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/C5IgG4cloneDEGs.pdf', width = 16, height = 16)


sel.genes <- c('ARID5A',
               'BATF',
               'CCL4',
               'CCR7',
               'CD27',
               'CD55',
               'CD82',
               'DUSP4',
               'GZMA',
               'GZMB',
               'GZMH',
               'GZMK',
               'HLA-DQA1',
               'HSPA1A',
               'HSPA1B',
               'ICOS',
               'IFNG',
               'IL7R',
               'KLF2',
               'KLRD1',
               'LAG3',
               'PDCD1',
               'PHLDA1',
               'PRDM1',
               'RGS14',
               'RORA',
               'SATB1',
               'SELL',
               'SLAMF6',
               'TCF7',
               'TIGIT',
               'TNFSF9',
               'TOX',
               'CRTAM',
               'DUSP1',
               'DUSP5',
               'FLT3LG',
               'LYST',
               'PIK3R1',
               'RASA3',
               'RGS1',
               'RGS2',
               'TRAF1',
               'HLA-DQB1',
               'KLF3',
               'KLRG1',
               'SIRPG')

ggplot(df, aes(`low IgG4_logfoldchanges`, `low IgG4 clone_logfoldchanges`, label = ifelse(`low IgG4_names` %in% sel.genes, `low IgG4_names`, ""))) +
  rasterise(geom_point(aes(color = Significance)), dpi = 350) + 
  scale_color_manual(values = c('springgreen3', "dodgerblue3", "firebrick3", "gray50")) +
  geom_text_repel(box.padding = 0.5, max.overlaps = Inf) +
  geom_hline(yintercept = 0) +
  geom_vline(xintercept = 0) +
  theme_classic()+
  theme(axis.line = element_line(), ) +
  coord_axes_inside(labels_inside = TRUE)
ggsave('./scanpy/230131_viz/graph/C5IgG4cloneDEGs.mean0.3.sellavels.v231122.pdf', width = 5, height = 4)

