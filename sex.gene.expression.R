#### Sex-Determination from Gene Expression Data in Lottia 
## Julianna Porter
## 04.17.25

# helpful links:
# Leslie's script: https://github.com/leaguerrero/project-anana-thermal-acclimation/blob/main/DifferentialGeneExpressionAndHeatResponseGeneID.R
# DESeq2 documentation: https://www.bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#why-un-normalized-counts
# tximport documentation: https://bioconductor.org/packages/release/bioc/vignettes/tximport/inst/doc/tximport.html#Salmon

# load libraries
#BiocManager::install("DESeq2", force = TRUE) # when asked to update packages, select "all" 
#BiocManager::install("tximport")
library(tximport)
library(DESeq2) #v.146.0
library(tidyverse)
library(ggplot2)
#BiocManager::install("variancePartition")
library(variancePartition)

setwd("/Users/juliannaporter/Documents/lott(i)a stuff/sex change/gene_expression")

# upload and format data --------
# use tximport to load all unnormalized data from sample sub-directories
dir <- "/Users/juliannaporter/Documents/lott(i)a stuff/sex change/gene_expression/Salmon_quant" # list full directory
files_list <- list.files(dir) # grab all sub-directories 
files_list <- files_list[-1] # remove "all_quant.sf" b/c its not a directory
files <- file.path(dir, files_list, "quant.sf") # find and list all "quant.sf" files in each subdirectory 
all(file.exists(files)) # want to be true
names <- gsub("_quant|_USP.*", "", files_list) # idk...but it makes sure the tximport data have sample names 
names(files) <- names

all.quant <- read.delim("Salmon_quant/all_quant.sf") # grabbing transcript names from "all_quant.sf" (could use any quant file)
tx2gene <- data.frame(all.quant[,1], all.quant[,1]) # creates dataframe with two columns of the same info
colnames(tx2gene) <- c("TXNAME", "GENEID") # renames columns as tximport wants them 

# load metadata
all.meta <- read.csv("Lottia Gene Expression MetaData.csv", header = TRUE)

# convert metadata variables to factors 
str(all.meta)
factorVars <- c("Population", "Sex", "Tissue.Type")
all.meta[, factorVars] <- lapply(all.meta[,factorVars], factor)

# subset data by tissue type
# approach: 1) subset metadata, 2) subset "files" by metadata 3) create separate txi lists + DDS objects for each tissue type

# creates separate metadata based on tissue type + create file lists for tximport to grab from the metadata
tissue <- unique(all.meta$Tissue.Type)

for (t in tissue){
 sub.meta <- all.meta[all.meta$Tissue.Type == t,] # subsets metadata by tissue type
 assign(paste0("meta.", t), sub.meta) # assigns name to subset metadata with tissue type
 sub.files_list <- paste0(sub.meta$Sample.ID,".quant") # creates list of sub-directories for tissue type   
 assign(paste0("fileslist.", t), sub.files_list) # assigns list name by tissue type
 sub.files <- file.path(dir, sub.files_list, "quant.sf") # grabs file paths from sub-directories
 assign(paste0("files.", t), sub.files) # assigns names to file paths by tissue type 
}

names.FT <- gsub("_quant|_USP.*", "", fileslist.FT) # idk...but it makes sure the tximport data have sample names 
#names.MN <- gsub("_quant|_USP.*", "", fileslist.MN)
#names.GD <- gsub("_quant|_USP.*", "", fileslist.GD)

names(files.FT) <- names.FT
#names(files.MN) <- names.MN
#names(files.GD) <- names.GD

rownames(meta.FT) <- paste0(meta.FT$Sample.ID, ".quant") # gives metadata row names that match the sample names from the salmon quant data 
#rownames(meta.MN) <- paste0(meta.MN$Sample.ID, ".quant")
#rownames(meta.GD) <- paste0(meta.GD$Sample.ID, ".quant")

all(file.exists(files.FT))
#all(file.exists(files.MN))
#all(file.exists(files.GD))

# create txi.import by tissue type
txi.FT <- tximport(files.FT, type = "salmon", tx2gene = tx2gene) # import all data for foot samples
#txi.MN <- tximport(files.MN, type = "salmon", tx2gene = tx2gene) # import all data for mantle samples
#txi.GD <- tximport(files.GD, type = "salmon", tx2gene = tx2gene) # import all data for gonad samples  

# create DESeqDataSet object by tissue type 
dds.FT <- DESeqDataSetFromTximport(txi.FT,
                                     colData = meta.FT,
                                     design = ~ Sex) # raw DESeq data set with 23716 elements
#dds.MN <- DESeqDataSetFromTximport(txi.MN,
#                                   colData = meta.MN,
#                                   design = ~ Sex)
#dds.GD <- DESeqDataSetFromTximport(txi.GD,
#                                   colData = meta.GD,
#                                   design = ~ Sex)

# pre-filtering step: using same as Leslie & Maddie :)
keep.FT <- rowSums(counts(dds.FT)) >= 10 # logical for what elements to keep based on total read counts
#keep.MN <- rowSums(counts(dds.MN)) >= 10
#keep.GD <- rowSums(counts(dds.GD)) >= 10

fil.dds.FT <- dds.FT[keep.FT,] # 18230; filter raw DESeq object by prefiltering setp above
#fil.dds.MN <- dds.MN[keep.MN,] # 17944
#fil.dds.GD <- dds.GD[keep.GD,] # 18345


# look at variance partitioning
# form <- ~ Sex
# isexpr <- rowSums(fpm(fil.dds.FT) > 1) >= 0.5 * ncol(fil.dds.FT)
# quantLog <- log2(fpm(fil.dds.FT)[isexpr,] + 1)
# varPart <- fitExtractVarPartModel(quantLog, form, meta.FT)
# 
# vp <- sortCols(varPart)
# 
# plotPercentBars(vp[1:10, ])
# 
# plotVarPart(vp)

# differential expression analysis -----
de.FT <- DESeq(fil.dds.FT)
#de.MN <- DESeq(fil.dds.MN)
#de.GD <- DESeq(fil.dds.GD)

# normalized counts matrix
norm.counts.FT <- counts(de.FT, normalized = T)

# save results of differential expression analysis -- used for heatmap and GO terms
res.FT <- results(de.FT)
#res.GD <- results(de.GD)
#res.MN <- results(de.MN)

# save results as csv for GO analysis
getwd()
#write.csv(res.FT, "results/FT.DESeq.results.csv", row.names = TRUE)
#write.csv(res.MN, "results/MN.DESeq.results.csv", row.names = TRUE)
#write.csv(res.GD, "results/GD.DESeq.results.csv", row.names = TRUE)

# LOAD IN DESEQ RESULTS WHEN RETURNING TO SCRIPT
#res.FT <- read.csv("results/FT.DESeq.results.csv")
#res.MN <- read.csv("results/MN.DESeq.results.csv")
#res.GD <- read.csv("results/GD.DESeq.results.csv")

res.FT
summary(res.FT)
#res.GD
#summary(res.GD)
#res.MN
#summary(res.MN)

resultsNames(de.FT) # shows contrast from analysis: [1] "Intercept"  "Sex_M_vs_F"
#resultsNames(de.GD)
#resultsNames(de.MN)

# total number of transcripts
num.transcripts.FT <- nrow(de.FT)

# variance stabilizing transformation used for PCA
vst.FT <- vst(de.FT, blind = TRUE) # changing blind, slightly changes the PCA --> right choice?
#vst.MN <- vst(de.MN, blind = TRUE)
#vst.GD <- vst(de.GD, blind = TRUE)

# PCA -------------
## foot PCA -----
### all genes
pcaData.FT <- plotPCA(vst.FT, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
pcaData.FT$name==rownames(meta.FT) # they have the same order so we can just append the length row
pcaData.FT$Length <- meta.FT$Length
percentVar.FT <- round(100 * attr(pcaData.FT, "percentVar"))
pca.FT <- ggplot(pcaData.FT, aes(x=PC1, y=PC2, color=Sex)) +
  geom_point(size=3) +
#  scale_color_continuous(type = "viridis")+
  xlab(paste0("PC1: ",percentVar.FT[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.FT[2],"% variance")) + 
  labs(title= "Foot Tissue PCA")+
  theme(legend.position="right") +theme_minimal()
pca.FT

### top 20 genes 
# note: this uses the names of top genes (FT.top.genes) from the heatmap code below 
vst.FT.top <- vst.FT[FT.top.genes,]
pcaData.FT.top <- plotPCA(vst.FT.top, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
pcaData.FT.top$name==rownames(meta.FT) # they have the same order so we can just append the length row
pcaData.FT.top$Length <- meta.FT$Length
percentVar.FT.top <- round(100 * attr(pcaData.FT.top, "percentVar"))
pca.FT.top <- ggplot(pcaData.FT.top, aes(x=PC1, y=PC2, color=Sex)) +
  geom_point(size=3) +
#  scale_color_continuous(type = "viridis")+
  xlab(paste0("PC1: ",percentVar.FT.top[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.FT.top[2],"% variance")) + 
  labs(title= "Foot Tissue PCA (top 5 genes)")+
  theme(legend.position="right") +theme_minimal()
pca.FT.top

pca.FT.top <- ggplot(pcaData.FT.top, aes(x=PC1, y=PC2, color=Sex)) +
  geom_point(size=3) +
  xlab(paste0("PC1: ",percentVar.FT.top[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.FT.top[2],"% variance")) + 
  labs(title= "Foot Tissue PCA (top 20 genes)")+
  theme(legend.position="right") +theme_minimal()

## mantle PCA ------
# ### all genes
# pcaData.MN <- plotPCA(vst.MN, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
# pcaData.MN$name==rownames(meta.MN)
# pcaData.MN$Length <- meta.MN$Length
# percentVar.MN <- round(100 * attr(pcaData.MN, "percentVar"))
# pca.MN<-
#   ggplot(pcaData.MN, aes(x=PC1, y=PC2, color=Length, shape=Sex)) +
#   geom_point(size=3) +
#   scale_color_continuous(type = "viridis")+
#   xlab(paste0("PC1: ",percentVar.MN[1],"% variance")) +
#   ylab(paste0("PC2: ",percentVar.MN[2],"% variance")) + 
#   labs(title= "Mantle Tissue PCA")+
#   theme(legend.position="right") +theme_minimal()
# pca.MN
# 
# ### top 20 genes
# vst.MN.top <- vst.MN[MN.top.genes,]
# pcaData.MN.top <- plotPCA(vst.MN.top, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
# pcaData.MN.top$name==rownames(meta.MN)
# pcaData.MN.top$Length <- meta.MN$Length
# percentVar.MN.top <- round(100 * attr(pcaData.MN.top, "percentVar"))
# pca.MN.top <- ggplot(pcaData.MN.top, aes(x=PC1, y=PC2, color=Length, shape=Sex)) +
#   geom_point(size=3) +
#   scale_color_continuous(type = "viridis")+
#   xlab(paste0("PC1: ",percentVar.MN.top[1],"% variance")) +
#   ylab(paste0("PC2: ",percentVar.MN.top[2],"% variance")) + 
#   labs(title= "Mantle Tissue PCA (top 20 genes)")+
#   theme(legend.position="right") +theme_minimal()
# pca.MN.top
# 
## gonad PCA ------
# ### all genes
# pcaData.GD <- plotPCA(vst.GD, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
# pcaData.GD$name==rownames(meta.GD)
# pcaData.GD$Length <- meta.GD$Length
# percentVar.GD <- round(100 * attr(pcaData.GD, "percentVar"))
# pca.GD<-
#   ggplot(pcaData.GD, aes(x=PC1, y=PC2, color=Length, shape=Sex)) +
#   geom_point(size=3) +
#   scale_color_continuous(type = "viridis")+
#   xlab(paste0("PC1: ",percentVar.GD[1],"% variance")) +
#   ylab(paste0("PC2: ",percentVar.GD[2],"% variance")) + 
#   labs(title= "Gonad Tissue PCA")+
#   theme(legend.position="right") +theme_minimal()
# pca.GD

### top 20 genes
vst.GD.top <- vst.GD[GD.top.genes,]
pcaData.GD.top <- plotPCA(vst.GD.top, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE) #using ntop=500 top features by variance
pcaData.GD.top$name==rownames(meta.GD)
pcaData.GD.top$Length <- meta.GD$Length
percentVar.GD.top <- round(100 * attr(pcaData.GD.top, "percentVar"))
pca.GD.top <- ggplot(pcaData.GD.top, aes(x=PC1, y=PC2, color=Length, shape=Sex)) +
  geom_point(size=3) +
  scale_color_continuous(type = "viridis")+
  xlab(paste0("PC1: ",percentVar.GD.top[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.GD.top[2],"% variance")) + 
  labs(title= "Gonad Tissue PCA (top 20 genes)")+
  theme(legend.position="right") +theme_minimal()
pca.GD.top

# heatmaps----------
library(pheatmap)
library(viridis)

## foot tissue heatmap of top 25 genes -----
order.res.FT <- res.FT[order(res.FT$padj),] # order results based on p.value
fil.res.FT <- order.res.FT[!is.na(order.res.FT$padj) & order.res.FT$padj < 0.05,] # filter for loci with p-value < 0.05 (and remove NA)

top.fil.res.FT <- fil.res.FT[order(abs(fil.res.FT$log2FoldChange), decreasing = TRUE),] # from filtered loci, order by log-scaled differential expression USED TO SELECT TOP TEN GENES BELOW
FT.top.genes <- rownames(top.fil.res.FT)[1:25] # take top 25 differentially expressed loci

# Extract the transformed expression matrix for the top genes
top.FT.genes_matrix_var <- assay(vst.FT)[FT.top.genes, ]

df.FT <- as.data.frame(colData(vst.FT)[,"Sex"])
colnames(df.FT) <- c("Sex")
rownames(df.FT) <- colnames(assay(vst.FT))

# reordering so males + female samples cluster
df.FT$Sex <- factor(df.FT$Sex, levels = c("M", "F"))

# create distance matrix to force heatmap to order individuals by sex 
sex_factor <- as.numeric(factor(df.FT$Sex))
dist.mat.FT <- dist(sex_factor)

FT <- pheatmap(top.FT.genes_matrix_var, 
               cluster_rows = TRUE, show_rownames = TRUE, 
               cluster_cols = TRUE, color = magma(100),
               annotation_col = df.FT, scale = "row",
               cutree_cols = 2,
               clustering_distance_cols = dist.mat.FT,
               main = "Foot Tissue")
FT
# saving plot
save_pheatmap_pdf <- function(x, filename, width=7, height=7) {
  stopifnot(!missing(x))
  stopifnot(!missing(filename))
  pdf(filename, width=width, height=height)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(FT, "plots/FT.heatmap.top25.pdf")

## gonad heatmap -----
# order.res.GD <- res.GD[order(res.GD$padj),] # order results based on p.value
# fil.res.GD <- order.res.GD[!is.na(order.res.GD$padj) & order.res.GD$padj < 0.05,] # filter for loci with p-value < 0.05 (and remove NA)
# 
# top.fil.res.GD <- fil.res.GD[order(abs(fil.res.GD$log2FoldChange), decreasing = TRUE),] # from filtered loci, order by log-scaled differential expression
# GD.top.genes <- rownames(top.fil.res.GD)[1:20] # take top 20 differentially expressed loci
# 
# # Extract the transformed expression matrix for the top genes
# top.GD.genes_matrix_var <- assay(vst.GD)[GD.top.genes, ]
# 
# df.GD <- as.data.frame(colData(vst.GD)[,"Sex"])
# colnames(df.GD) <- c("Sex")
# rownames(df.GD) <- colnames(assay(vst.GD))
# 
# # reordering so males + female samples cluster
# df.GD$Sex <- factor(df.GD$Sex, levels = c("M", "F"))
# 
# # create distance matrix to force heatmap to order individuals by sex 
# sex_factor <- as.numeric(factor(df.GD$Sex))
# dist.mat.GD <- dist(sex_factor)
# 
# GD <- pheatmap(top.GD.genes_matrix_var, 
#                cluster_rows = TRUE, show_rownames = FALSE, 
#                cluster_cols = TRUE, color = magma(100),
#                annotation_col = df.GD, scale = "row",
#                cutree_cols = 2,
#                clustering_distance_cols = dist.mat.GD,
#                main = "Gonad Tissue")
# 
## mantle heatmap ----
# order.res.MN <- res.MN[order(res.MN$padj),] # order results based on p.value
# fil.res.MN <- order.res.MN[!is.na(order.res.MN$padj) & order.res.MN$padj < 0.05,] # filter for loci with p-value < 0.05 (and remove NA)
# 
# top.fil.res.MN <- fil.res.MN[order(abs(fil.res.MN$log2FoldChange), decreasing = TRUE),] # from filtered loci, order by log-scaled differential expression
# MN.top.genes <- rownames(top.fil.res.MN)[1:20] # take top 20 differentially expressed loci
# 
# # Extract the transformed expression matrix for the top genes
# top.MN.genes_matrix_var <- assay(vst.MN)[MN.top.genes, ]
# 
# df.MN <- as.data.frame(colData(vst.MN)[,"Sex"])
# colnames(df.MN) <- c("Sex")
# rownames(df.MN) <- colnames(assay(vst.MN))
# 
# # reordering so males + female samples cluster
# df.MN$Sex <- factor(df.MN$Sex, levels = c("M", "F"))
# 
# # create distance matrix to force heatmap to order individuals by sex 
# sex_factor <- as.numeric(factor(df.MN$Sex))
# dist.mat.MN <- dist(sex_factor)
# 
# MN <- pheatmap(top.MN.genes_matrix_var, 
#                cluster_rows = TRUE, show_rownames = FALSE, 
#                cluster_cols = TRUE, color = magma(100),
#                annotation_col = df.MN, scale = "row",
#                cutree_cols = 2,
#                clustering_distance_cols = dist.mat.MN,
#                main = "Mantle Tissue")

# comparing across tissue type -----
print(intersect(FT.top.genes, MN.top.genes)) # none
print(intersect(FT.top.genes, GD.top.genes)) # 4 
print(intersect(MN.top.genes, GD.top.genes)) # none

# TOP GENES ONLY ####
## isolating DESeq results for top differentially expressed genes in the Foot Tissue (for qPCR) ----
top.fil.res.FT <- fil.res.FT[order(abs(fil.res.FT$log2FoldChange), decreasing = TRUE),] # from filtered loci, order by log-scaled differential expression USED TO SELECT TOP TEN GENES BELOW
FT.top.genes <- rownames(top.fil.res.FT)[1:25]
FT.res <- res.FT
FT.res.top <- res.FT[FT.top.genes,]
FT.res.top$RNAseq_id <- rownames(FT.res.top) 
FT.res.top$refseq_peptide <- rownames(FT.res.top)
FT.res.top$refseq_peptide <- gsub("NW_[0-9]{9}.1_cds_", "", FT.res.top$refseq_peptide)
FT.res.top$refseq_peptide <- gsub(".1_[0-9]{3,5}", ".1", FT.res.top$refseq_peptide)
FT.res.top <- as.data.frame(FT.res.top)

## merging top genes with GO terms for my own records (includes gene names and chromosomal location) ####
#### following code is modified from: sex.topGO.R
library(biomaRt)
library(topGO)
library(tidyverse)
library(stringr)
library(dplyr)
metazoa_mart <- useMart(biomart = 'metazoa_mart',
                        host = "https://metazoa.ensembl.org/") # 0.7 seconds
lottia_mart <- useDataset(mart = metazoa_mart, dataset = "lgigantea_eg_gene")
lottia_genes <- getBM(attributes = c("refseq_dna", "refseq_peptide", "ensembl_transcript_id", "ensembl_gene_id", "chromosome_name", "start_position", "end_position",
                                            "go_id", "name_1006", "definition_1006", 
                                            "namespace_1003"), 
                             values = TRUE,
                             mart = lottia_mart)
# condense GO terms to one entry per gene, then merge with other info
uniqpep <- unique(lottia_genes$refseq_peptide)  # Get peptide IDs from sig genes
goterms <- data.frame(refseq_peptide = uniqpep, GO=NA, GOterm = NA)  # Initialize data frame

for (t in uniqpep) {
  sub <- subset(lottia_genes, refseq_peptide == t)  # Subset data for each transcript
  gostring <- paste(sub$go_id, collapse=";")  # Concatenate GO IDs
  gotstring <- paste(sub$name_1006, collapse=";") # Concatenate GO terms 
  goterms$GO[match(t, goterms$refseq_peptide)] <- gostring # Assign GO IDs to the transcript
  goterms$GOterm[match(t, goterms$refseq_peptide)] <- gotstring # Assign GO terms to the transcript
}
# do the merge and write to csv
pcr.cand <- merge(FT.res.top, goterms, by = c("refseq_peptide")) 
pepinfo <- getBM(attributes = c("refseq_peptide", "refseq_dna", "ensembl_gene_id", "chromosome_name", "start_position", "end_position"), 
                                     values = TRUE,
                                     mart = lottia_mart)
uniqpeps <- unique(pepinfo$ensembl_gene_id)
uniqpepinfo <- pepinfo[pepinfo$ensembl_gene_id %in% uniqpeps,]
pcr.cand <- merge(pcr.cand, uniqpepinfo, by = c("refseq_peptide")) # ERROR: this step introduces duplicate rows, bc uniqpepinfo has four rows for a single refseq_peptide corresponding to two ensembl gene ids (diff start and stop positions); can't fix it; NOT MY PRIORITY RN
#write.csv(pcr.cand, "results/FT.top25.genes.qPCRcandidates.csv")

# save counts matrix for top 25 differentially expressed genes
top.counts.FT <- counts.FT[FT.top.genes,]
#top.counts.FT$refseq_dna
#write.csv(top.counts.FT, "results/FT.top25.unnormalized.counts.matrix.csv")

top.norm.counts.FT <- norm.counts.FT[FT.top.genes,]
#write.csv(top.norm.counts.FT, "results/FT.top25.normalized.counts.matrix.csv")

# heatmap & PCA for 10 SELECTED genes----
selected10 <- c("NW_008706746.1_cds_XP_009044167.1_565",
                "NW_008706746.1_cds_XP_009043712.1_110", 
                "NW_008707797.1_cds_XP_009048828.1_5228", 
                "NW_008708707.1_cds_XP_009053540.1_9927",
                "NW_008708943.1_cds_XP_009055161.1_11562",
                "NW_008709220.1_cds_XP_009057167.1_13568",
                "NW_008709504.1_cds_XP_009058784.1_15181",
                "NW_008710013.1_cds_XP_009061882.1_18279",
                "NW_008710179.1_cds_XP_009062900.1_19292",
                "NW_008710807.1_cds_XP_009065947.1_22346")

vst.FT.sel <- vst.FT[selected10,]

# PCA
pcaData.FT.sel <- plotPCA(vst.FT.sel, intgroup=c("Sex"),  pcsToUse=1:2, returnData=TRUE)
pcaData.FT.sel$name==rownames(meta.FT) # they have the same order so we can just append the length row
pcaData.FT.sel$Length <- meta.FT$Length
percentVar.FT.sel <- round(100 * attr(pcaData.FT.sel, "percentVar"))
pca.FT.sel <- ggplot(pcaData.FT.sel, aes(x=PC1, y=PC2, color=Sex)) +
  geom_point(size=3) +
  #  scale_color_continuous(type = "viridis")+
  xlab(paste0("PC1: ",percentVar.FT.sel[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.FT.sel[2],"% variance")) + 
  labs(title= "Foot Tissue PCA (selected 10 genes)")+
  theme(legend.position="right") +theme_minimal()
pca.FT.sel

pca.FT.top <- ggplot(pcaData.FT.top, aes(x=PC1, y=PC2, color=Sex)) +
  geom_point(size=3) +
  xlab(paste0("PC1: ",percentVar.FT.top[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar.FT.top[2],"% variance")) + 
  labs(title= "Foot Tissue PCA (top 20 genes)")+
  theme(legend.position="right") +theme_minimal()

# heatmap
# Extract the transformed expression matrix for the top genes
sel.FT.genes_matrix_var <- assay(vst.FT)[selected10, ]

# renaming cols and rows
paste(row.names(sel.FT.genes_matrix_var))
# [1] "NW_008706746.1_cds_XP_009044167.1_565"  
# [2] "NW_008706746.1_cds_XP_009043712.1_110"  
# [3] "NW_008707797.1_cds_XP_009048828.1_5228" 
# [4] "NW_008708707.1_cds_XP_009053540.1_9927" 
# [5] "NW_008708943.1_cds_XP_009055161.1_11562"
# [6] "NW_008709220.1_cds_XP_009057167.1_13568"
# [7] "NW_008709504.1_cds_XP_009058784.1_15181"
# [8] "NW_008710013.1_cds_XP_009061882.1_18279"
# [9] "NW_008710179.1_cds_XP_009062900.1_19292"
# [10] "NW_008710807.1_cds_XP_009065947.1_22346"
row.names(sel.FT.genes_matrix_var) <- c("5919",
                                        "5464",
                                        "0580",
                                        "5292",
                                        "6913",
                                        "8919",
                                        "0536",
                                        "3634",
                                        "4652",
                                        "7699")
paste(colnames(sel.FT.genes_matrix_var))
# [1] "DB1M_FT_S41_L008.quant" 
# [2] "DB10F_FT_S50_L008.quant"
# [3] "DB11M_FT_S51_L008.quant"
# [4] "DB12F_FT_S52_L008.quant"
# [5] "DB13F_FT_S53_L008.quant"
# [6] "DB14F_FT_S54_L008.quant"
# [7] "DB15M_FT_S55_L008.quant"
# [8] "DB17M_FT_S56_L008.quant"
# [9] "DB18M_FT_S57_L008.quant"
# [10] "DB19M_FT_S58_L008.quant"
# [11] "DB2M_FT_S42_L008.quant" 
# [12] "DB3F_FT_S43_L008.quant" 
# [13] "DB4M_FT_S44_L008.quant" 
# [14] "DB5F_FT_S45_L008.quant" 
# [15] "DB6F_FT_S46_L008.quant" 
# [16] "DB7F_FT_S47_L008.quant" 
# [17] "DB8M_FT_S48_L008.quant" 
# [18] "DB9M_FT_S49_L008.quant" 
# [19] "SB2F_FT_S69_L008.quant" 
# [20] "SB4M_FT_S70_L008.quant"
colnames(sel.FT.genes_matrix_var) <- c("DB1", 
                                       "DB10",
                                       "DB11",
                                       "DB12",
                                       "DB13",
                                       "DB14",
                                       "DB15",
                                       "DB17",
                                       "DB18",
                                       "DB19",
                                       "DB2", 
                                       "DB3", 
                                       "DB4", 
                                       "DB5", 
                                       "DB6", 
                                       "DB7", 
                                       "DB8", 
                                       "DB9",
                                       "SB2", 
                                       "SB4")


renam.vst.FT <- vst.FT 
colnames(renam.vst.FT) <- c("DB1",
                            "DB10",
                            "DB11",
                            "DB12",
                            "DB13",
                            "DB14",
                            "DB15",
                            "DB17",
                            "DB18",
                            "DB19",
                            "DB2",
                            "DB3",
                            "DB4",
                            "DB5",
                            "DB6",
                            "DB7",
                            "DB8",
                            "DB9",
                            "SB2",
                            "SB4")
df.FT <- as.data.frame(colData(renam.vst.FT)[,"Sex"])
colnames(df.FT) <- c("Sex")
rownames(df.FT) <- colnames(assay(renam.vst.FT))

# reordering so males + female samples cluster
df.FT$Sex <- factor(df.FT$Sex, levels = c("M", "F"))

# create distance matrix to force heatmap to order individuals by sex 
sex_factor <- as.numeric(factor(df.FT$Sex))
dist.mat.FT <- dist(sex_factor)


heat_colors <- list(Sex = c(M="cornflowerblue", F="darkblue"))
  
FT <- pheatmap(sel.FT.genes_matrix_var, 
               cluster_rows = TRUE, 
               show_rownames = TRUE, 
               cluster_cols = TRUE, 
               color = magma(100),
               annotation_col = df.FT, 
               annotation_colors = heat_colors,
               scale = "row",
               cutree_cols = 2,
               clustering_distance_cols = dist.mat.FT,
               treeheight_row = 0,
               treeheight_col = 0,
               annotation_names_col = FALSE,
               border_color = "snow2"
               )

FT
# saving plot
save_pheatmap_pdf <- function(x, filename, width=7, height=7) {
  stopifnot(!missing(x))
  stopifnot(!missing(filename))
  pdf(filename, width=width, height=height)
  grid::grid.newpage()
  grid::grid.draw(x$gtable)
  dev.off()
}
save_pheatmap_pdf(FT, "plots/FT.heatmap.selected10.rename.pdf")
ggsave("plots/FT.heatmap.selected10.rename.png", plot = FT)

# playing with heatmap (not using)----------
ntd.FT <- normTransform(fil.dds.FT)
select.FT <- order(rowMeans(counts(fil.dds.FT)),decreasing = TRUE) [1:20]
df.FT <- as.data.frame(colData(fil.dds.FT)[,c("Sex")])
colnames(df.FT) <- c("Sex")
rownames(df.FT) <- colnames(assay(ntd.FT))

pheatmap(assay(ntd.FT)[select.FT,], show_rownames = FALSE, cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = df.FT, annotation_colors = list(Sex = c("M" = "magenta", "F" = "darkorchid")))

pheatmap(assay(vst.FT)[select.FT,], show_rownames = FALSE, cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = df.FT, annotation_colors = list(Sex = c("M" = "magenta", "F" = "darkorchid")))

rld.FT <- rlog(fil.dds.FT, blind = FALSE)
pheatmap(assay(rld.FT)[select.FT,], show_rownames = FALSE, cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = df.FT, annotation_colors = list(Sex = c("M" = "magenta", "F" = "darkorchid")))
