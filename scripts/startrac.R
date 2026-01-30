library("Startrac")
library('tidyverse')
library("tictoc")
library("ggpubr")
library("ggplot2")
library("ComplexHeatmap")
library("RColorBrewer")
library("circlize")

setwd('/home/yyasumizu/media32TB/bioinformatics/drSaito/')

in.dat <- read.csv('./scanpy/230131/startrac.input.v2.csv')
head(in.dat)

out <- Startrac.run(in.dat, proj="CRC",verbose=F)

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

