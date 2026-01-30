library(TCGAbiolinks)
library(dplyr)
library(DT)
library(SummarizedExperiment)

# query <- GDCquery(
#   project = "TCGA-STAD",
#   data.category = "Transcriptome Profiling",
#   data.type = "Gene Expression Quantification", 
#   workflow.type = "STAR - Counts"
# )
# GDCdownload(query = query)
# dataPrep <- GDCprepare(
#   query = query, 
#   save = TRUE
# )
# dataPrep <- TCGAanalyze_Preprocessing(
#   object = dataPrep, 
#   cor.cut = 0.6,
#   datatype = "HTSeq - Counts"
# )                      
# 
# dataNorm <- TCGAanalyze_Normalization(
#   tabDF = dataPrep,
#   geneInfo = geneInfoHT,
#   method = "gcContent"
# ) 

query <- GDCquery(
  project = "TCGA-STAD",
  data.category = "Gene expression",
  data.type = "Gene expression quantification",
  platform = "Illumina HiSeq", 
  file.type  = "normalized_results",
  experimental.strategy = "RNA-Seq",
  legacy = TRUE
)
GDCdownload(
  query = query, 
  method = "api", 
  files.per.chunk = 10
)
data <- GDCprepare(query = query)
samples.primary.tumour <- data$barcode[data$shortLetterCode == "TP"]
data <- data[,samples.primary.tumour]

write.csv(assay(data), file = "outputs/TCGA-STAD.exp.csv")

clin <- GDCquery_clinic("TCGA-STAD", "clinical")
write.csv(clin, file = "outputs/TCGA-STAD.clin.csv")

TCGAanalyze_survival(
  data = clin,
  clusterCol = "gender",
  main = "TCGA kaplan meier survival plot from consensus cluster",
  legend = "RNA Group",
  height = 10,
  risk.table = T,
  conf.int = F,
  # color = c("black","red","blue","green3"),
  filename = "survival_lgg_expression_subtypes.png"
)

TCGAanalyze_SurvivalKM(
  clin,
  assay(data),
  Genelist = c("CXCL13", 'TOX', 'FOXP3', 'CCR8'),
  Survresult = F,
  ThreshTop = 0.67,
  ThreshDown = 0.33,
  p.cut = 1
)

tokenStop<- 1

tabSurvKMcomplete <- NULL

for( i in 1: round(nrow(assay(data))/100)){
  message( paste( i, "of ", round(nrow(assay(data))/100)))
  tokenStart <- tokenStop
  tokenStop <-100*i
  tabSurvKM<-TCGAanalyze_SurvivalKM(clin,
                                    assay(data),
                                    Genelist = rownames(assay(data))[tokenStart:tokenStop],
                                    Survresult = F,
                                    ThreshTop=0.67,
                                    ThreshDown=0.33,
                                    p.cut = 1)
  
  tabSurvKMcomplete <- rbind(tabSurvKMcomplete,tabSurvKM)
}

# tabSurvKMcomplete <- tabSurvKMcomplete[tabSurvKMcomplete$pvalue < 0.01,]
tabSurvKMcomplete <- tabSurvKMcomplete[!duplicated(tabSurvKMcomplete$mRNA),]
rownames(tabSurvKMcomplete) <-tabSurvKMcomplete$mRNA
tabSurvKMcomplete <- tabSurvKMcomplete[,-1]
tabSurvKMcomplete <- tabSurvKMcomplete[order(tabSurvKMcomplete$pvalue, decreasing=F),]
write.csv(tabSurvKMcomplete, file = "outputs/TCGA-STAD.KM.allgene.csv")

tabSurvKMcompleteDEGs <- tabSurvKMcomplete[
  rownames(tabSurvKMcomplete) %in% dataDEGsFiltLevel$mRNA,
]

dataNMF <- read.csv('outputs/TCGA-STAD.NMF.csv', row.names = 1)
tabSurvKM_NMF <-TCGAanalyze_SurvivalKM(clin,
                                  dataNMF,
                                  Genelist = rownames(dataNMF),
                                  Survresult = F,
                                  ThreshTop=0.67,
                                  ThreshDown=0.33,
                                  p.cut = 1)
