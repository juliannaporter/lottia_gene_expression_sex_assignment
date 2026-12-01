#### Top GO Analysis for Gene Expression in Lottia gigantea 
## Julianna Porter
## 04.25.25

# Libraries
#BiocManager::install(c("biomaRt","topGO", "stringr"), force = TRUE)

library(biomaRt)
##https://www.ensembl.org/info/data/biomart/index.html
library(topGO)
library(tidyverse)
library(stringr)
library(dplyr)
library(tictoc)

# Set working directory
getwd()
setwd("/Users/juliannaporter/Documents/lott(i)a stuff/gene_expression")

# 1. Get gene annotations from biomaRt---------------------------------------------
metazoa_mart <- useMart(biomart = 'metazoa_mart',
                        host = "https://metazoa.ensembl.org/") # 0.7 seconds
tic(); lottia_mart <- useDataset(mart = metazoa_mart, dataset = "lgigantea_eg_gene"); toc() # 1.66 seconds
#attr <- listAttributes(lottia_mart) # saved list of attributes when looking for helpful columns 
tic(); lottia_genes <- getBM(attributes = c("refseq_peptide", "ensembl_gene_id", "entrezgene_accession", "chromosome_name", "start_position", "end_position",
                                    "gene_biotype", "go_id", "name_1006", "definition_1006", 
                                    "namespace_1003"), # removed: description and external_gene_name because they were empty ; tried to add "chromosomal_region" but it was not a valid attribute
                     values = TRUE,
                     mart = lottia_mart); toc() # 0.655 seconds

#test_lottia_genes <- getBM(attributes = c("refseq_peptide", "ensembl_gene_id",  "go_id"
#                                          ),                                            
#                      values = TRUE,
#                      mart = lottia_mart)

head(lottia_genes)
lottia_genes2 <- lottia_genes[!lottia_genes$go_id=="",] # keeps genes with GO IDs

## fighting with biomart: 
# options that didn't work:
# "external_gene_name", "external_gene_source", "external_transcript_name", "external_transcript_source_name", "entrezgene_description" 
# "cgigas_eg_homolog_ensembl_gene", "cgigas_eg_homolog_associated_gene_name" --> give error Attribute NOT FOUND :( 
# cvgca002022765v4_eg_homolog_associated_gene_name" eastern oyster :( empty
# gagca016097555v1_eg_homolog_associated_gene_name" deep sea snail :( empty 
# "hrgca003918875v1rs_eg_homolog_associated_gene_name" blacklip abalone :( empty 
# ""hrgca023055435v1rs_eg_homolog_associated_gene_name" red abalone :( empty 

# options that don't seem helpful
# "transcript_is_canonical", "refseq_dna", 

# did work:
### okay description DOES work sometimes 
# "protein_id", "jgi_gene"
# "entrezgene_id", "entrezgene_accession" (theyre the same)
# "gene3d", "ncbifam", "pfam"
# "smart", "superfamily"
# "hamap", "hmmpanther", "pirsf", "prints", "scanprosite"
## but none of these give common gene names I recognize... 

# 2. GO ID Key: All peptide IDs-------------------------
uniqTranscripts <- unique(lottia_genes$refseq_peptide)  # Get unique transcript IDs
gos <- data.frame(refseq_peptide_id = uniqTranscripts, GO=NA)  # Initialize data frame

tic(); for (t in uniqTranscripts) {
  sub <- subset(lottia_genes, refseq_peptide == t)  # Subset data for each transcript
  gostring <- paste(sub$go_id, collapse=",")  # Concatenate GO terms
  gos$GO[match(t, gos$refseq_peptide_id)] <- gostring # Assign GO terms to the transcript
}; toc() # 65 seconds

gos2 <- gos[!gos$GO=="",] # remove genes with empty value for GO
### this creates a dataframe with peptide ID, and all GO IDs listed as a character string

# 3. DEG GO enrichment--------------------------------------------------------

# read in DEG results
FT.res <- read.csv("results/FT.DESeq.results.csv", row.names = 1)
MN.res <- read.csv("results/MN.DESeq.results.csv", row.names = 1)
GD.res <- read.csv("results/GD.DESeq.results.csv", row.names = 1)

# make rownames into a column to mess with so they match biomart refseq_peptide_id
FT.res$peptide_id <- rownames(FT.res)
FT.res$peptide_id <- sub("NW_[0-9]{9}.1_cds_", "", FT.res$peptide_id) # remove prefix before peptide id
FT.res$peptide_id <- sub("_[0-9]{3,5}$", "", FT.res$peptide_id) # remove suffix after peptide id 

GD.res$peptide_id <- rownames(GD.res)
GD.res$peptide_id <- sub("NW_[0-9]{9}.1_cds_", "", GD.res$peptide_id) # remove prefix before peptide id
GD.res$peptide_id <- sub("_[0-9]{3,5}$", "", GD.res$peptide_id) # remove suffix after peptide id 


# Define significance threshold (typically 0.05 for DEGs)
significance_threshold <- 0.05  

# Create a new column to indicate significant genes (1) and non-significant genes (0)
FT.res$significant <- ifelse(FT.res[["padj"]] < significance_threshold, 1, 0)
parsig.FT = which(FT.res$significant==1)
length(parsig.FT) # 258 yay it worked

GD.res$significant <- ifelse(GD.res[["padj"]] < significance_threshold, 1, 0)
parsig.GD = which(GD.res$significant==1)
length(parsig.GD) # 8175! woah!


# create a new dataframe with only significant genes
FT.res.sig <- FT.res[!is.na(FT.res$significant) & FT.res$significant != 0, ] #get rid of NAs & 0s

GD.res.sig <- GD.res[!is.na(GD.res$significant) & GD.res$significant != 0, ] #get rid of NAs & 0s


# join significantly differentiated genes with GO ids 
FT.genes <- left_join(FT.res.sig, gos2, by=join_by(peptide_id==refseq_peptide_id))
FT.genes <- FT.genes %>%
  distinct(peptide_id, .keep_all = TRUE)

FT.genes.all <- left_join(FT.res, gos2, by=join_by(peptide_id==refseq_peptide_id))
FT.genes.all <- FT.genes.all %>%
  distinct(peptide_id, .keep_all = TRUE)

GD.genes <- left_join(GD.res.sig, gos2, by=join_by(peptide_id==refseq_peptide_id))
GD.genes <- GD.genes %>%
  distinct(peptide_id, .keep_all = TRUE)

GD.genes.all <- left_join(GD.res, gos2, by=join_by(peptide_id==refseq_peptide_id))
GD.genes.all <- GD.genes.all %>%
  distinct(peptide_id, .keep_all = TRUE)

# remove significantly differentiated genes without GO ids
FT.genes2 <- FT.genes[!FT.genes$GO=="",] # it makes rows without gos into NA but does not remove
FT.genes2 <- FT.genes2[complete.cases(FT.genes2),] # removes rows with any NAs 

FT.genes.all <- FT.genes.all[!FT.genes.all$GO=="",]
FT.genes.all <- FT.genes.all[complete.cases(FT.genes.all),]

GD.genes2 <- GD.genes[!GD.genes$GO=="",] # it makes rows without gos into NA but does not remove
GD.genes2 <- GD.genes2[complete.cases(GD.genes2),] # removes rows with any NAs 

GD.genes.all <- GD.genes.all[!GD.genes.all$GO=="",]
GD.genes.all <- GD.genes.all[complete.cases(GD.genes.all),]

#write.csv(FT.genes2, "results/FT.results.sig.full.genes.csv")

# 4. GO Term Key: sig. DEGs --------------------------------------------------
# identify unique peptide IDs for DEG and attach GO ID and GO terms 
## NOTE: between tissue types, just change uniqsigpep 
uniqsigpep <- unique(GD.genes2$peptide_id)  # Get peptide IDs from sig genes
goterms <- data.frame(peptide_id = uniqsigpep, GO=NA, GOterm = NA)  # Initialize data frame

tic(); for (t in uniqsigpep) {
  sub <- subset(lottia_genes, refseq_peptide == t)  # Subset data for each transcript
  gostring <- paste(sub$go_id, collapse=",")  # Concatenate GO IDs
  gotstring <- paste(sub$name_1006, collapse=",") # Concatenate GO terms 
  goterms$GO[match(t, goterms$peptide_id)] <- gostring # Assign GO IDs to the transcript
  goterms$GOterm[match(t, goterms$peptide_id)] <- gotstring # Assign GO terms to the transcript
}; toc() # FT: 0.617 seconds GD: 25.604 seconds

#write.table(gos2,"lottia_GOmap.txt",quote=FALSE,row.names=FALSE,col.names=FALSE,sep="\t")
#geneID2GO <- readMappings(file="lottia_GOmap.txt", sep="\t", IDsep=",") # reads in GO map just created

#write.table(goterms,"results/lottia_FT_GOmap.txt",quote=FALSE,row.names=FALSE,col.names=FALSE,sep="\t")

# 5. Compare DEGs and GO terms across sig. cutoffs and tissue types----------------
FT.genes3 <- FT.genes2[,1:8] # remove GO IDs column (because we're about to re-add them)
FT.genes3 <- merge(FT.genes3, goterms) # add GO IDs and go terms 

order.FT.genes <- FT.genes3[order(abs(FT.genes3$log2FoldChange), decreasing = TRUE),] # order by log-scaled differential expression
FT.top.genes <- order.FT.genes[1:20,] # take top 20 differentially expressed loci with GO terms

GD.genes3 <- GD.genes2[,1:8] # remove GO IDs column (because we're about to re-add them)
GD.genes3 <- merge(GD.genes3, goterms) # add GO IDs and go terms 

order.GD.genes <- GD.genes3[order(abs(GD.genes3$log2FoldChange), decreasing = TRUE),] # order by log-scaled differential expression
GD.top.genes <- order.GD.genes[1:20,] # take top 20 differentially expressed loci with GO terms



# ? where did all the sex GO terms go????--------------------------------------
## problem: when you look at all go terms, there are 5 that show up as related to sexual reproduction or sex determination, but none of these are present in the significantly differentiated genes
## foot tissue: most peptides with these associated GO terms are not significantly differentiated in the foot tissue; there is 1 sig. differentiated, but it is not in the top 20 (and it's associated with sexual reproduction, not sex differentiation)
## gonad tissue: some peptides with these associated GO terms are not sig. differentiated in the gonad tissue; those that are sig. differentiated are not in the top 20

# 7. comparing top DE genes to top DE genes WITH GO IDS-------------------------
## I want to see if the top 20 w/ GO IDs are the same top 20 without considering GO IDs
order.FT.DE <- FT.res.sig[order(abs(FT.res.sig$log2FoldChange), decreasing = TRUE),]
FT.DE.top <- order.FT.DE[1:20,]

FT.DE.top.GO <- merge(FT.DE.top, goterms) 
# only 12 of the top 20 have GO terms
# only 7 of the top 10 have GO terms
# only 4 of the top 5 have GO terms

order.GD.DE <- GD.res.sig[order(abs(GD.res.sig$log2FoldChange), decreasing = TRUE),]
GD.DE.top <- order.GD.DE[1:20,]

GD.DE.top.GO <- merge(GD.DE.top, goterms) 
# only 9 of the top 20 have GO terms
# only 5 of the top 10 have GO terms  
# only 3 of the top 5 have GO terms

# maddie's code I haven't touched yet--------------
### will overlap sig genes in different tissues?? ###
#compare gast and plut datasets to see overlap
shared.genes<-inner_join(gast.genes, plut.genes, by="transcript") #x is gast, y is plut
#remove unwanted columns, like duplicate columns
shared.genes<-shared.genes %>% select(-c(X.1.x, significant.x, significant.y, ensembl_gene_id.y, description.y))
write.csv(shared.genes, "Dose_exposure/RNA_data/shared.genes.csv")

