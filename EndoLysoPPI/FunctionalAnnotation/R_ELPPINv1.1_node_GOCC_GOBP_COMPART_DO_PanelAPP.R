# Functional annotation on EndoLyso PPIN node list v1.3
# GO:CC Lysosome GO:0005764
# GO:CC Endosome GO:0005768
# GO:BP Lysosome and Endosome related (grouped on hierarchy relation)
# COMPARTMENT scores subcellular localization
# Disease ontology enrichment
# PanelAPP annotation

setwd("EndoLysoPPI")
ELlist <- read.delim("EndoLysoPPI_genelist_v1.3.txt")
CC5764Lysosome <- read.delim("GO0005764_gene.txt")
CC5768Endosome <- read.delim("GO0005768_gene.txt")

ELlist$CC5764Lysosome[!is.na(match(ELlist$PrimaryGeneNames, CC5764Lysosome$GeneSymbol))] <- 1
ELlist$CC5768Endosome[!is.na(match(ELlist$PrimaryGeneNames, CC5768Endosome$GeneSymbol))] <- 1

# GO:BP 
## Check hierarchy relation first and group based on the relation
LysosomeBPs <- read.delim("GOBP_Lysosome.txt")
EndosomeBPs <- read.delim("GOBP_Endosome.txt")
wd <- getwd()
source("/Users/yibozhao/Library/CloudStorage/OneDrive-UniversityCollegeLondon/UCLPDRA2026/Doodie/Rsource/GO_hierarchy.R")
LysosomeBPs_net <- go_hierarchy(paste(wd, "GOBP_Lysosome.txt", sep = "/"), output = paste(wd, "GOBP_Lysosome_hierarchy.txt", sep = "/"))
EndosomeBPs_net <- go_hierarchy(paste(wd, "GOBP_Endosome.txt", sep = "/"), output = paste(wd, "GOBP_Endosome_hierarchy.txt", sep = "/"))

## grouping strategy: group based on the first level nodes (the ones without higher level parent in the list)
GOBPgroups <- c("GO:1905146", "GO:0061462", "GO:0045324", "GO:0007041", "GO:0071985", "GO:0160155", "GO:0007040", "GO:0006909", "GO:0097352", "GO:0061909", "GO:0016239", "GO:0016197", "GO:0007032", "GO:0008333", "GO:0043485", "GO:0099627", "GO:0039664", "GO:0038010", "GO:0039654", "GO:0034058", "GO:0048548", "GO:0036010", "GO:0048227", "GO:1902774")
library(httr)
library(jsonlite)
library(dplyr)
library(purrr)
source("/Users/yibozhao/Library/CloudStorage/OneDrive-UniversityCollegeLondon/UCLPDRA2026/Doodie/Rsource/get_GO_genes.R")
GOBPannot <- integer(nrow(ELlist))

for (i in seq_along(GOBPgroups)) {
        print(paste("this is for the", i , "group", sep = " "))
        GO_results <- tryCatch(
                map_dfr(
                        GOBPgroups[i],
                        get_GO_genes,
                        taxon = 9606
                ),
                error = function(e) {
                        return(data.frame())
                }
        )
        
        genes <- unique(GO_results$symbol)
        temp_annot <- integer(nrow(ELlist))
        temp_annot[match(genes, ELlist$PrimaryGeneNames)] <- 1
        GOBPannot <- cbind(GOBPannot, temp_annot)
}
GOBPannot <- GOBPannot[,-1]
colnames(GOBPannot) <- GOBPgroups        
ELlist <- cbind(ELlist, GOBPannot)

## COMPARTMENT 
### not very high resolution. no experiment evidence for endosome or lysosome. Use broader terms instead
## keep all categories and extract scores first
library(dplyr)
COMex <- read.delim("COMPARTMENT/human_compartment_experiments_full.tsv", header = F)
Cgroups <- unique(COMex$V4)
Cscores <- data.frame("V2" = ELlist$PrimaryGeneNames)
for (group in Cgroups){
        temp <- subset(COMex, V4==group)
        tempscore <- temp[,c(2,7)]
        colnames(tempscore)[2] <- paste("COMP",gsub("\\s+", "_", group), sep = "_")
        Cscores <- merge(Cscores, tempscore, by = "V2", all.x = T)

}
ELlist <- cbind(ELlist, Cscores[,-1])

# Disease Ontology
library(DOSE)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
do_res <- enrichDO(gene          = ELlist$Entrez,
                   ont           = "HDO",       # or "DOLite"
                   pvalueCutoff  = 0.05,
                   pAdjustMethod = "BH",
                   qvalueCutoff  = 0.2,
                   minGSSize     = 5,
                   maxGSSize     = 500,
                   readable      = TRUE)       # show gene symbols instead of Entrez

head(as.data.frame(do_res), 15L)
write.table(as.data.frame(do_res), "DO_enrichment_EndoLysos_Genelist_v1.3.txt",
            sep = "\t", quote = FALSE, row.names = FALSE)
dotplot(do_res, showCategory = terms)
barplot(do_res, showCategory = terms)
cnetplot(do_res, showCategory = terms)                       # gene-disease network
do_res2 <- pairwise_termsim(do_res)
emapplot(do_res2, showCategory = terms)  

terms <- c("Parkinson's disease",
           "Alzheimer's disease",
           "amyotrophic lateral sclerosis",
           "frontotemporal dementia",
           "lysosomal storage disease")
do_df <- as.data.frame(do_res)
   
DO_annote <- integer(nrow(ELlist))
for (term in terms){
        temp_genes <- unlist(strsplit(do_df$geneID[match(term, do_df$Description)], split = "/"))
        temp_do <- integer(nrow(ELlist))
        temp_do[match(temp_genes, ELlist$PrimaryGeneNames)] <- 1
        DO_annote <- cbind(DO_annote, temp_do)
}
DO_annote <- DO_annote[,-1]
head(DO_annote)
colnames(DO_annote) <- c("DOSE_PD","DOSE_AD", "DOSE_ALS", "DOSE_FTD", "DOSE_LSD")
ELlist <- cbind(ELlist, DO_annote)

## Add panelAPP via OpenTarget API (level: amber and green)
library(arrow)
PanelAPP <- read_parquet("opentarget/evidence_genomics_england/part-00000-c4d8100c-c9e2-43df-a7a3-9542c868d0e1-c000.zstd.parquet")
head(PanelAPP)
PanelAPP_trimmed <- subset(PanelAPP, targetFromSourceId %in% ELlist$PrimaryGeneNames)
write.table(PanelAPP_trimmed, "PanelAPP_EndoLysoGeneListv1.3.txt", sep = "\t", quote = F, row.names = F)
rm(PanelAPP)
head(PanelAPP_trimmed)
table(PanelAPP_trimmed$studyOverview)
diseases <- c("Parkinson Disease and Complex Parkinsonism", "Lysosomal storage disorder", " Early onset dementia (encompassing fronto-temporal dementia and prion disease)", "Amyotrophic lateral sclerosis/motor neuron disease", "Adult onset neurodegenerative disorder")

PanelAPP_annot <- data.frame("targetFromSourceId" = ELlist$PrimaryGeneNames)
for (i in seq_along(diseases)){
        disease = diseases[i]
        temp <- subset(PanelAPP_trimmed, studyOverview == disease)
        temp_annot <- integer(nrow(ELlist))
        temp_annot[match(temp$targetFromSourceId, ELlist$PrimaryGeneNames)] <- 1
        PanelAPP_annot <- cbind(PanelAPP_annot,temp_annot)
        temp <- temp[,c(2,6)]
        temp <- temp[!duplicated(temp),]
        PanelAPP_annot <- merge(PanelAPP_annot, temp, all.x = T, by = "targetFromSourceId", sort = F)
        
}
for (disease in diseases) {
        temp <- subset(PanelAPP_trimmed, studyOverview == disease)
        
        idx <- match(PanelAPP_annot$targetFromSourceId, temp$targetFromSourceId)
        
        PanelAPP_annot[[paste0(disease, "_participant")]] <- as.integer(!is.na(idx))
        PanelAPP_annot[[paste0(disease, "_confidence")]]  <- temp$confidence[idx]
}
PanelAPP_annot <- PanelAPP_annot[,-1]
colnames(PanelAPP_annot) <- c("PanelAPP_PDCD", "PanelAPP_PDCD_confidence", "PanelAPP_LSD", "PanelAPP_LSD_confidence", "PanelAPP_EOD(FTD+PRD)", "PanelAPP_EOD(FTD+PRD)_confidence", "PanelAPP_ALS/MND", "PanelAPP_ALS/MND_confidence", "PanelAPP_AONDD", "PanelAPP_AONDD_confidence")
ELlist[87:96] <- PanelAPP_annot
write.table(ELlist, "ELPPINv1.1_node_GOCCBP_COMPART_DO_PanalAPP.txt", sep = "\t", row.names = F, quote = F)
