library("Startrac")
library("tidyverse")
library("data.table")
library("tictoc")
library("ggpubr")
library("ggplot2")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")
library(reshape2)

setwd('/home/yy693/pi_hafler/Osaka/drSaito')

in.dat <- read.csv('./scanpy/230131/startrac.input.v2.csv')
head(in.dat)

out <- Startrac.run(as.data.table(in.dat), proj="CRC",verbose=F)

plot(out,index.type="cluster.all",byPatient=F)

p <- plot(out,index.type="cluster.all",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/230131_viz/graph/startrac_cluster_all.pdf', width = 8, height = 6)

p <- plot(out,index.type="pairwise.migr",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/230131_viz/graph/startrac_cluster_all_migr.pdf', width = 8, height = 6)

pdf('./scanpy/230131_viz/graph/startrac_cluster_all_trans.pdf', width = 7, height = 6)
plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()


## C8 split
in.dat <- read.csv('./scanpy/230131/startrac.input.C8split.csv')
head(in.dat)

out <- Startrac.run(in.dat, proj="CRC",verbose=F)

plot(out,index.type="cluster.all",byPatient=F)

p <- plot(out,index.type="cluster.all",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/230131_viz/graph/startrac_C8split_cluster_all.pdf', width = 8, height = 6)

p <- plot(out,index.type="pairwise.migr",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/230131_viz/graph/startrac_C8split_cluster_all_migr.pdf', width = 8, height = 6)

pdf('./scanpy/230131_viz/graph/startrac_C8split_cluster_all_trans.pdf', width = 7, height = 6)
plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

### combined new dataset

in.dat <- read.csv('./scanpy/241108_symphony/startrac.input.v3.csv')
head(in.dat)

out <- Startrac.run(in.dat, proj="CRC",verbose=F)

plot(out,index.type="cluster.all",byPatient=F)

p <- plot(out,index.type="cluster.all",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all.pdf', width = 8, height = 6)

p <- plot(out,index.type="pairwise.migr",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_migr.pdf', width = 8, height = 6)

pdf('./scanpy/241108_symphony/graph/startrac_cluster_all_trans.pdf', width = 7, height = 6)
plot(out,index.type="pairwise.tran",byPatient=T)
dev.off()

obj <- out
df <- as.data.table(obj@cluster.sig.data)[aid!=obj@proj,][order(majorCluster),] 
df[, Nivo := ifelse(aid %in% c("GSE854", "GSE861", "GSE1000"), "YES", "NO")]
ggboxplot(df,
          x = "majorCluster", 
          y = "value", 
          palette = "npg",
          color = "Nivo", 
          add = "point", 
          outlier.colour = NULL) +
  facet_wrap(~ index, ncol = 1, scales = "free_y") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_splitNivo.pdf', width = 8, height = 6)

obj <- out
df <- as.data.table(obj@pIndex.sig.migr)[aid!=obj@proj,][order(majorCluster),] 
df[, Nivo := ifelse(aid %in% c("GSE854", "GSE861", "GSE1000"), "YES", "NO")]
ggboxplot(df,
               x="majorCluster",y="value",palette = "npg",
               color = "Nivo",  add = "point", outlier.colour=NULL) +
  facet_wrap(~index,ncol=1,scales = "free_y") +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))  
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_migr_splitNivo.pdf', width = 8, height = 6)


plot(out,index.type="pairwise.tran",byPatient=T)

# ...existing code...
obj <- out
# get transition table (try common slot name; adjust if different)
df_tran <- as.data.table(obj@pIndex.sig.tran)[aid != obj@proj, ]

# create a human-readable pair label if not present
if (!"pair" %in% names(df_tran)) {
  # prefer columns that look like cluster-from / cluster-to
  if (all(c("majorCluster", "minorCluster") %in% names(df_tran))) {
    df_tran[, pair := paste0(majorCluster, "->", minorCluster)]
  } else {
    candidate <- names(df_tran)[grepl("from|to|source|target|cluster", names(df_tran), ignore.case=TRUE)]
    if (length(candidate) >= 2) {
      df_tran[, pair := paste0(get(candidate[1]), "->", get(candidate[2]))]
    } else if ("index" %in% names(df_tran)) {
      df_tran[, pair := index]
    } else {
      df_tran[, pair := paste0("pair", .I)]
    }
  }
}

# mark Nivo patients
df_tran[, Nivo := ifelse(aid %in% c("GSE854", "GSE861", "GSE1000"), "YES", "NO")]

# order pairs by total value (descending) to make x-axis meaningful
pair_order <- df_tran[, .(tot = sum(value, na.rm=TRUE)), by = pair][order(-tot), pair]
df_tran[, pair := factor(pair, levels = pair_order)]

# Plot: boxplot of transition scores per cluster-pair, colored by Nivo
library(ggpubr)
p_tran <- ggboxplot(
  df_tran,
  x = "pair",
  y = "value",
  color = "Nivo",
  palette = "npg",
  add = "point",
  outlier.colour = NULL
) +
  facet_wrap(~ index, ncol = 1, scales = "free_y") +
  theme(
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.background = element_rect(fill = "grey90")
  )

# show and save
print(p_tran)
ggsave(filename = "./scanpy/241108_symphony/graph/startrac_pairwise_tran_splitNivo.pdf", 
p_tran, width = 10, height = 18)
# ...existing code...

# ...existing code...
# Boxplot + points for transition C05-CD8-Tpex -> C04-CD8-Tex split by Nivo
sub <- df_tran[majorCluster == "C05-CD8-Tpex" & pair == "C04-CD8-Tex"]
# ensure factor order
sub[, Nivo := factor(Nivo, levels = c("NO", "YES"))]

library(ggpubr)
p_sub <- ggboxplot(
  sub,
  x = "Nivo",
  y = "value",
  color = "Nivo",
  palette = c("#4E79A7", "#F28E2B"),
  add = "jitter",
  add.params = list(width = 0.2, size = 1.6, alpha = 0.9)
) +
  stat_compare_means(method = "wilcox.test", label = "p.format", hide.ns = TRUE) +
  labs(
    title = "Transition: C05-CD8-Tpex → C04-CD8-Tex",
    x = "Nivo",
    y = "Transition index (value)"
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, size = 12),
        axis.text.x = element_text(size = 10),
        axis.title = element_text(size = 11))
print(p_sub)
ggsave(filename = "./scanpy/241108_symphony/graph/startrac_tran_C05_to_C04_by_Nivo.pdf",
       plot = p_sub, width = 5, height = 4, dpi = 300)
# ...existing code...
```# filepath: /home/yy693/pi_hafler/Osaka/drSaito/script/startrac_rev.R
# ...existing code...
# Boxplot + points for transition C05-CD8-Tpex -> C04-CD8-Tex split by Nivo
sub <- df_tran[majorCluster == "C05-CD8-Tpex" & pair == "C04-CD8-Tex"]
# ensure factor order
sub[, Nivo := factor(Nivo, levels = c("NO", "YES"))]

library(ggpubr)
p_sub <- ggboxplot(
  sub,
  x = "Nivo",
  y = "value",
  color = "Nivo",
  palette = c("#4E79A7", "#F28E2B"),
  add = "jitter",
  add.params = list(width = 0.2, size = 1.6, alpha = 0.9)
) +
  stat_compare_means(method = "wilcox.test", label = "p.format", hide.ns = TRUE) +
  labs(
    title = "Transition: C05-CD8-Tpex → C04-CD8-Tex",
    x = "Nivo",
    y = "Transition index (value)"
  ) +
  theme_bw() +
  theme(plot.title = element_text(hjust = 0.5, size = 12),
        axis.text.x = element_text(size = 10),
        axis.title = element_text(size = 11))

print(p_sub)
ggsave(filename = "./scanpy/241108_symphony/graph/startrac_tran_C05_to_C04_by_Nivo.pdf",
       plot = p_sub, width = 5, height = 4, dpi = 300)
# ...existing code...

# Nivo
out <- Startrac.run(in.dat %>% filter(patient %in% c("GSE854", "GSE861", "GSE1000")),
                    proj="CRC",verbose=F)

plot(out,index.type="cluster.all",byPatient=F)

p <- plot(out,index.type="cluster.all",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_Nivo.pdf', width = 8, height = 6)

p <- plot(out,index.type="pairwise.migr",byPatient=T)
p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_Nivo_migr.pdf', width = 8, height = 6)

pdf('./scanpy/241108_symphony/graph/startrac_cluster_all_Nivo_trans.pdf', width = 7, height = 6)
# plot(out,index.type="pairwise.tran",byPatient=T)
# dev.off()
# 
# 
# 
# # non Nivo
# out <- Startrac.run(in.dat %>% filter(!patient %in% c("GSE854", "GSE861", "GSE1000")), 
#                     proj="CRC",verbose=F)
# 
# plot(out,index.type="cluster.all",byPatient=F)
# 
# p <- plot(out,index.type="cluster.all",byPatient=T)
# p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
# ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_nonNivo.pdf', width = 8, height = 6)
# 
# p <- plot(out,index.type="pairwise.migr",byPatient=T)
# p + theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust=1))
# ggsave(filename = './scanpy/241108_symphony/graph/startrac_cluster_all_nonNivo_migr.pdf', width = 8, height = 6)
# 
# pdf('./scanpy/241108_symphony/graph/startrac_cluster_all_nonNivo_trans.pdf', width = 7, height = 6)
# plot(out,index.type="pairwise.tran",byPatient=T)
# dev.off()

# p <- 

obj <- out
df <- as.data.table(obj@cluster.sig.data)[aid!=obj@proj,][order(majorCluster),] 
df[, Nivo := ifelse(aid %in% c("GSE854", "GSE861", "GSE1000"), "YES", "NO")]
ggboxplot(df,
               x="majorCluster",y="value",palette = "npg",
               color = "index", add = "point", outlier.colour=NULL) +
  facet_wrap(~index,ncol=1,scales = "free_y") +
  theme(axis.text.x=element_text(angle = 60,hjust = 1))

ggboxplot(df,
          x = "majorCluster", 
          y = "value", 
          palette = "npg",
          color = "Nivo", 
          add = "point", 
          outlier.colour = NULL) +
  facet_wrap(~ index, ncol = 1, scales = "free_y") +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
