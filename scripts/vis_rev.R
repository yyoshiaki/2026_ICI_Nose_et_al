library(tidyverse)
library(ggrepel)
library(ggrastr)
library(ggh4x)

library(EnhancedVolcano)



df <- read_csv('scanpy/240910_revise/CD8_PD1highvslow.csv')

EnhancedVolcano(df,
                lab = df$gene,
                x = 'logfoldchanges',
                y = 'pvals_adj',
                xlim = c(-6, 6),
                col = c('black', 'black', 'black', 'red3'),
)
ggsave('./scanpy/240910_revise/graph/CD8_PD1highvslow.volcano.pdf', width = 10, height = 10)


df <- read_csv('scanpy/240910_revise/C0_11vsC2_10.csv')

EnhancedVolcano(df,
                lab = df$gene,
                x = 'logfoldchanges',
                y = 'pvals_adj',
                xlim = c(-6, 6),
                col = c('black', 'black', 'black', 'red3'),
)
ggsave('./scanpy/240910_revise/graph/C0_11vsC2_10.volcano.pdf', width = 10, height = 10)

df <- read_csv('scanpy/240910_revise/C8vsC5.csv')

EnhancedVolcano(df,
                lab = df$gene,
                x = 'logfoldchanges',
                y = 'pvals_adj',
                xlim = c(-6, 6),
                col = c('black', 'black', 'black', 'red3'),
)
ggsave('./scanpy/240910_revise/graph/C8vsC5.volcano.pdf', width = 10, height = 10)

