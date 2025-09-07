####================================================================Introduction=========================================
# Title: Differential Gene Expression Analysis in Cockayne Syndrome B (CSB) vs WT iPSC-Derived Vascular Endothelial Cells (vECs)
# Project: Bulk Transcript Analysis of Static Conditions and Shear Stress Responses
# Description: This script performs normalization, differential expression analysis,
#              and visualization using limma.
#
# Author: Erin LaMontagne
# Contact: elamonta@ucsd.edu, eelamonta@gmail.com
# Lab: Adam Engler Lab, UCSD
#
# Created: 2025-09-07
# Last updated: 2025-07-17
# R version: 4.3.2
#
# Input: abundance.h5 (for each sample), sample_info.txt, Gene_Sets.R, h.all.v2025.1.Hs.symbols.gmt
# Output: expression_matrix.csv, DEG quantification and visualizations by venn diagram, heatmaps by GSEA hallmarks
#         volcano plots, box plots of select genes, and Go and GSEA Terms by boxplots, barplots, and emapps.
#
# GitHub: https://github.com/eelamonta/CSB-Project

################################################################Install Packages########################################################

 install.packages("BiocManager")
 install.packages("pheatmap")
 install.packages("Rtsne") 
 install.packages("ggplot2")
 install.packages("tidyr") 
 install.packages("ggpubr")
 install.packages("ggVennDiagram")
 install.packages("pheatmap")
 install.packages("dplyr")
 install.packages("rstatix") 
 install.packages("matrixStats")
 install.packages("enrichplot")
 install.packages("ggrepel")
 
 BiocManager::install("rhdf5")
 BiocManager::install("ReactomePA")
 BiocManager::install("tximport")
 BiocManager::install("edgeR")
 BiocManager::install("enrichplot", force = TRUE)
 BiocManager::install("ensembldb")
 BiocManager::install("org.Hs.eg.db")
 BiocManager::install("limma")
 BiocManager::install("clusterProfiler")
 BiocManager::install("AnnotationDbi")
 BiocManager::install("tidyverse")
 BiocManager::install("biomaRt")
 BiocManager::install("enrichplot")

###################################################################Load Packages########################################################
 
 library(tximport)
 library(rhdf5) 
 library(edgeR)
 library(org.Hs.eg.db)
 library(ensembldb) 
 library(biomaRt)
 library(Rtsne)
 library(ggplot2)
 library(rstatix)                
 library(ggpubr)
 library(ggVennDiagram)
 library(pheatmap)
 library(clusterProfiler)
 library(tidyr)
 library(dplyr)
 library(matrixStats)
 library(reshape2)
 library(enrichplot)
 library(ggridges)
 library(enrichplot)
 library(ReactomePA)
 library(patchwork)
 library(rstatix)
 library(ggrepel) 

 # Load other files required for analysis
 # Download hallmarks file from GSEA website 
 hallmark <- read.gmt("~/Downloads/h.all.v2025.1.Hs.symbols.gmt")
 str(hallmark)
 
 # Lists of genes for analysis
 setwd("~/Downloads")
 source("Gene_Sets.R")
 
########################################################Create expression matrix########################################################
 
# Get the transcript to Gene IDs for Ensemble
martGRCh38.108 <- biomaRt::useEnsembl(biomart = "ENSEMBL_MART_ENSEMBL", 
                                   dataset = "hsapiens_gene_ensembl", 
                                   mirror = "asia")
GRCh38.108t2g<- biomaRt::getBM(attributes = c("ensembl_transcript_id_version",
                                              "ensembl_gene_id"),
                                   mart = martGRCh38.108)

# Set the base directory containing your abundance files
setwd("~/Desktop/CSB/RNAseq/Alignment/kallisto_aligned")
base_dir <- "~/Desktop/CSB/RNAseq/Alignment/kallisto_aligned"
samples <- read.table(file.path(base_dir, "sample_info.txt"), header = TRUE, stringsAsFactors=FALSE)

# Read abundance files for each sample
files <- file.path(base_dir, samples$sample_name, "abundance.h5")
names(files) <- samples$sample_name
all(file.exists(files))

# Make TPM counts based on abundance files
txi_lsTPM <- tximport(files, 
                      type = "kallisto", 
                      tx2gene = GRCh38.108t2g, 
                      countsFromAbundance = "lengthScaledTPM")

# Create DGEList, y$counts are TPM normalized counts
y <- DGEList(txi_lsTPM$counts,
             lib.size = colSums(txi_lsTPM$counts), # here library size is the sum of counts
             norm.factors = calcNormFactors(txi_lsTPM$counts),
             samples = samples$sample_name,
             group = samples$cell_type_condition) 

# Create a Homo Sapiens annotation (Add the ENTREZID, SYMBOL for each ENSEMBL ID), removing duplicates and NAs
Hs_ann <- AnnotationDbi::select(org.Hs.eg.db,
                                keys=rownames(y$counts),
                                columns=c("ENTREZID","SYMBOL"),
                                keytype="ENSEMBL",
                                multiVals="first")
Hs_ann <- Hs_ann[!duplicated(Hs_ann[,1]),]
Hs_ann <- Hs_ann[!is.na(Hs_ann$SYMBOL), ]

# Get chromosome info for your gene symbols
ensembl <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl")
chrom_info <- getBM(
  attributes = c("hgnc_symbol", "chromosome_name"),
  filters = "hgnc_symbol",
  values = Hs_ann$SYMBOL,
  mart = ensembl
)
Hs_ann_chr <- merge(Hs_ann, chrom_info, by.x = "SYMBOL", by.y = "hgnc_symbol", all.x = TRUE)

# Filter out ribosomal, Y-linked, and X-linked genes from gene annotation
Hs_ann_filtered <- Hs_ann_chr[
  !grepl("^RPL|^RPS", Hs_ann_chr$SYMBOL) &
    Hs_ann_chr$chromosome_name != "X" &
    Hs_ann_chr$chromosome_name != "Y",
]

# Assign filtered annotation to y_all
y_all <- y
y_all$genes <- Hs_ann_filtered

# Calculate logCPM on original y object (unfiltered)
dge_logcpm <- cpm(y, log = TRUE)

# Make expression matrix with samples as rows and genes as columns
expression_matrix <- t(dge_logcpm)

# Remove version numbers from Ensembl IDs in expression matrix column names
ens_ids <- gsub("\\.\\d+$", "", colnames(expression_matrix))

# Filter expression matrix to keep only genes in filtered annotation
keep_genes <- ens_ids %in% Hs_ann_filtered$ENSEMBL
expression_matrix_filtered <- expression_matrix[, keep_genes]

# Map filtered Ensembl IDs to gene symbols
gene_symbols_filtered <- Hs_ann_filtered$SYMBOL[match(ens_ids[keep_genes], Hs_ann_filtered$ENSEMBL)]

# Update column names with gene symbols
colnames(expression_matrix_filtered) <- gene_symbols_filtered

# Replace expression_matrix with filtered version for downstream analyses
expression_matrix <- expression_matrix_filtered

# Save expression_matrix as a CSV
write.csv(expression_matrix, file = "expression_matrix.csv")

###################################################################tSNE Clusters########################################################

# Assign shapes and colors to samples
cell_type_condition_colors <- c(
  "WT_static" = "#FF0000",
  "WT_shear" = "#FF00FF",
  "CSB_static" = "#0000FF",
  "CSB_shear" = "#0dfcff"
)
cell_line_shapes <- c(
  "WT1" = 16,  # filled circle
  "WT2" = 17,  # filled triangle
  "CSB1" = 15, # filled square
  "CSB2" = 8  # asterisk
)

# Plot tsne (type dev.off() a few times if plot is not showing)
tsne <- Rtsne(expression_matrix, perplexity = 9)
tsne_df <- data.frame(tsne$Y)
tsne_df <- cbind(tsne_df, samples)
ggplot(tsne_df, aes(x = X1, y = X2, color = cell_type_condition, shape = cell_line)) +
  geom_point(size = 3, stroke = 1) +
  scale_color_manual(values = cell_type_condition_colors) +
  scale_shape_manual(values = cell_line_shapes) +
  labs(title = "t-SNE of RNA-seq Data", x = "t-SNE 1", y = "t-SNE 2") +
  theme_minimal()

############################################################Perform DEG Analysis########################################################

# Filter lowly expressed genes
keep <- filterByExpr(y, group = samples$cell_type_condition)
y <- y[keep, , keep.lib.sizes=FALSE]

# Ensure sample ordering matches expression matrix columns
samples <- samples[match(colnames(y), samples$sample_name), ]

# Set factor with levels in correct order
samples$cell_type_condition <- factor(samples$cell_type_condition, levels = c("WT_static", "WT_shear", "CSB_static", "CSB_shear"))

# Design matrix (no intercept)
design <- model.matrix(~0 + cell_type_condition, data = samples)
colnames(design) <- levels(samples$cell_type_condition)

# Voom transformation
v <- voom(y, design=design, plot=TRUE)

# Fit linear model
fit <- lmFit(v, design)

# Set contrasts
contrast_matrix <- makeContrasts(
  CSB_vs_WT_static = CSB_static - WT_static,
  CSB_vs_WT_shear = CSB_shear - WT_shear,
  WT_shear_vs_static = WT_shear - WT_static,
  CSB_shear_vs_static = CSB_shear - CSB_static,
  levels=design
)

fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Summary
summary(decideTests(fit2))

# Extract results
reslimma_static <- topTable(fit2, coef="CSB_vs_WT_static", adjust.method="BH", n=Inf)
reslimma_WT <- topTable(fit2, coef="WT_shear_vs_static", adjust.method="BH", n=Inf)
reslimma_CSB <- topTable(fit2, coef="CSB_shear_vs_static", adjust.method="BH", n=Inf)

############################################Calculate number of significant DEGs########################################################

# Calculate number of DEGs (filtered by Pvalue>0.05 and abs(logFC)>1.5) and create lists of DEGs for each comparison

# CSB_shear - CSB_static #DOWNREGULATED
to_plot <- reslimma_CSB
to_plot_sort <- to_plot[order(to_plot$logFC, decreasing = TRUE), ]
top <- rownames(to_plot_sort[to_plot_sort$P.Value < 0.05 & to_plot_sort$logFC < 1.5, ])
genes_to_test1 <- unique(top)
length(genes_to_test1)

# CSB_shear - CSB_static # UPREGULATED
to_plot <- reslimma_CSB
to_plot_sort <- to_plot[order(to_plot$logFC, decreasing = TRUE), ]
top <- rownames(to_plot_sort[to_plot_sort$P.Value < 0.05 & to_plot_sort$logFC > 1.5, ])
genes_to_test2 <- unique(top)
length(genes_to_test2)

# WT_shear - WT_static
to_plot <- reslimma_WT
to_plot_sort <- to_plot[order(to_plot$logFC, decreasing = TRUE), ]
top <- rownames(to_plot_sort[to_plot_sort$P.Value < 0.05 & abs(to_plot_sort$logFC) > 1.5, ])
genes_to_test3 <- unique(top)
length(genes_to_test3)

# CSB_shear - CSB_static
to_plot <- reslimma_CSB
to_plot_sort <- to_plot[order(to_plot$logFC, decreasing = TRUE), ]
top <- rownames(to_plot_sort[to_plot_sort$P.Value < 0.05 & abs(to_plot_sort$logFC) > 1.5, ])
genes_to_test4 <- unique(top)
length(genes_to_test4)

##################DEG Shear Stress Response Comparison Venn Diagram and GO Terms########################################################

# Plot venn diagram
ven<-list(WT_DEGs = genes_to_test3, CSB_DEGs = genes_to_test4)
ggVennDiagram(ven, label_alpha = 0) + 
  ggplot2::scale_fill_gradient(low="white",high = "darkgrey")

# Generate gene input lists
# Genes unique to WT_shear - WT_static
genes_unique_to_test3 <- setdiff(genes_to_test3, genes_to_test4)
# Genes unique to CSB_shear - CSB_static
genes_unique_to_test4 <- setdiff(genes_to_test4, genes_to_test3)
# Genes uniquely upregulated in CSB_shear - CSB_static
genes_unique_to_test2 <- setdiff(genes_to_test3, genes_to_test2)
# Genes uniquely downregulated in CSB_shear - CSB_static
genes_unique_to_test1 <- setdiff(genes_to_test3, genes_to_test1)
# Genes common to both
genes_common <- intersect(genes_to_test3, genes_to_test4)

# CHANGE GENE INPUT HERE 
input <- genes_common

# Remove ensembl version numbers and convert to ENTREZID and SYMBOL 
genes_to_test <- gsub("\\..*$", "", input)
converted <- bitr(genes_to_test, fromType = "ENSEMBL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)
converted2 <- bitr(genes_to_test, fromType = "ENSEMBL", toType = "SYMBOL", OrgDb = org.Hs.eg.db)

# Run enrichGO
GO_results <- enrichGO(gene = converted$ENTREZID,
                       OrgDb = org.Hs.eg.db,
                       keyType = "ENTREZID",
                       ont = "BP",
                       pvalueCutoff = 0.05,
                       readable = TRUE)
as.data.frame(GO_results)

# Define keyword patterns as strings
cytoskeleton_keywords <- "cytoskeleton|actin|microtubule|tubulin|kinesin|dynein|spindle|centrosome|cilia|intermediate filament|vimentin|keratin|stress fiber|focal adhesion|lamellipodia|filopodia|cell junction"
ECM_keywords <- "matrix|extracellular matrix|ECM|metalloproteinase|collagen|basement membrane|proteolysis|degradation|remodeling|fibrosis|cell adhesion|integrin|focal adhesion|tissue remodeling|matrix organization"
migration_keywords <- "migration|motility|chemotaxis|cell movement|cell migration|locomotion|invasion|extravasation|motile|motility|adhesion|wound healing|diapedesis|haptotaxis|transmigration"
vascular_keywords <- "vascular|endothelial|blood vessel|angiogenesis|vasculature|vasodilation|vasoconstriction|permeability|transendothelial|extravasation|barrier function|tight junction|junction |leukocyte adhesion|vascular tone|endothelium|vessel morphogenesis|vascular remodeling|VEGF|endothelium-derived|vascular integrity|vessel maturation|sprouting|artery|vein|capillary|lymphatic|pericyte|ECM remodeling|intima|media|adventitia|vascular smooth muscle|shear stress|mechanotransduction|flow response|vascular inflammation|vascular migration|vascular proliferation|vascular permeability"
innate_immune_keywords <- "innate immune response|pattern recognition receptor|PRR|toll-like receptor|TLR|complement activation|inflammation|macrophage activation|neutrophil activation|dendritic cell activation|natural killer cell|cytokine production|phagocytosis|antimicrobial response"
active_immune_keywords <- "adaptive immune response|T cell activation|B cell activation|antigen presentation|immunoglobulin|antibody production|lymphocyte activation|MHC class I|MHC class II|immune effector process|immune response regulation|cytotoxic T cell|helper T cell|immune memory"
dna_damage_keywords <- "DNA repair|DNA damage|genotoxic|cellular response to stress|p53|checkpoint|stress"
cell_cycle_keywords <- "cell cycle|mitosis|meiosis|M phase|S phase|G1 phase|G2 phase|cell division|cell cycle checkpoint|checkpoint|cell proliferation|cell cycle arrest|DNA replication|chromosome segregation|spindle assembly|centrosome|cyclin|CDK|apoptosis|senesence|quiesence"
signal_transduction_keywords <- "signal transduction|G-protein coupled receptor|GPCR|G protein signaling|heterotrimeric G protein|second messenger|cAMP signaling|phospholipase C|adenylyl cyclase|GTPase activity|receptor signaling pathway|ligand-activated receptor|cell surface receptor|7-transmembrane receptor|GTP-binding protein|G protein alpha subunit|G protein beta-gamma|intracellular signaling cascade|signal amplification|downstream signaling|effector proteins|RGS protein|arrestin|phosphorylation|MAP kinase signaling|calcium signaling|inositol trisphosphate|protein kinase C|ERK/MAPK pathway|PLC-beta|cGMP signaling"

# Optional: Combine all keyword strings
combined_keywords <- paste(
  cytoskeleton_keywords,
  ECM_keywords, migration_keywords, vascular_keywords,
  innate_immune_keywords, active_immune_keywords,
  dna_damage_keywords, cell_cycle_keywords, signal_transduction_keywords,
  sep = "|"
)

# CHANGE KEYWORD INPUT HERE
keywords <- combined_keywords

# Subset the enrichGO object by filtering for descriptions that contain keywords and make a results subset
indices <- grep(keywords, GO_results@result$Description, ignore.case = TRUE)
if(length(indices) == 0){
  stop("No GO terms found in the enrichment results.")
}
GO_results_subset <- GO_results
GO_results_subset@result <- GO_results@result[indices, ]
GO_results_subset@geneSets <- GO_results@geneSets[names(GO_results@geneSets) %in% GO_results_subset@result$ID]
GO_results_subset@result$setSize <- GO_results@result$setSize[GO_results@result$ID %in% GO_results_subset@result$ID]

# Plot results as barplot
barplot(GO_results_subset, showCategory = 20)

##################################Heatmap of Hallmark Pathways in Shear Response########################################################

############################################################WT shear - WT static
input <- reslimma_WT
input$hugo_symbol <- Hs_ann_filtered$SYMBOL[match(rownames(input), Hs_ann_filtered$ENSEMBL)]

# Remove rows with NA and duplicates in hugo_symbol
input <- input[!is.na(input$hugo_symbol), ]
input <- input[!duplicated(input$hugo_symbol), ]
original_gene_list <- input$logFC
names(original_gene_list) <- input$hugo_symbol
gene_list <- na.omit(original_gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)

# Make sure to sort decreasingly
gene_list <- sort(gene_list, decreasing = TRUE)

# Run GSEA using the Hallmark gene sets
gsea_hallmark_limma_WT <- GSEA(
  geneList = gene_list,
  TERM2GENE = hallmark,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  minGSSize = 15,
  maxGSSize = 500,
  verbose = TRUE
)

##########################################################CSB shear - CSB static
input <- reslimma_CSB
input$hugo_symbol <- Hs_ann_filtered$SYMBOL[match(rownames(input), Hs_ann_filtered$ENSEMBL)]

# Remove rows with NA and duplicates in hugo_symbol
input <- input[!is.na(input$hugo_symbol), ]
input <- input[!duplicated(input$hugo_symbol), ]
original_gene_list <- input$logFC
names(original_gene_list) <- input$hugo_symbol
gene_list <- na.omit(original_gene_list)
gene_list <- sort(gene_list, decreasing = TRUE)

# Make sure to sort decreasingly
gene_list <- sort(gene_list, decreasing = TRUE)

# Run GSEA using the Hallmark gene sets
gsea_hallmark_limma_CSB <- GSEA(
  geneList = gene_list,
  TERM2GENE = hallmark,
  pvalueCutoff = 1,
  pAdjustMethod = "BH",
  minGSSize = 15,
  maxGSSize = 500,
  verbose = TRUE
)

# View results
gsea_hallmark_limma_WT<-data.frame(gsea_hallmark_limma_WT)
gsea_hallmark_limma_CSB<-data.frame(gsea_hallmark_limma_CSB)
toplot<-data.frame("CSB_Shear_Minus_CSB_Static"=gsea_hallmark_limma_CSB$NES,
                   "WT_Shear_Minus_WT_Static"=gsea_hallmark_limma_WT$NES)
rownames(toplot)<-gsea_hallmark_limma_CSB$Description

# Plot heatmap
pheatmap(toplot)

#####################################Heatmap of Hallmark Pathway DEGs Across All########################################################

# Make sure samples are in the same order as expression matrix rows
samples <- samples[match(rownames(expression_matrix), samples$sample_name), ]
rownames(samples)<-samples$sample_name

# Define selected hallmark pathways (based on results from GSEA waterfall plot)
selected_pathways <- c(
  "HALLMARK_APICAL_JUNCTION",
  "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
  "HALLMARK_ANGIOGENESIS",
  "HALLMARK_INTERFERON_ALPHA_RESPONSE",
  "HALLMARK_INTERFERON_GAMMA_RESPONSE",
  "HALLMARK_IL6_JAK_STAT3_SIGNALING",
  "HALLMARK_INFLAMMATORY_RESPONSE",
  "HALLMARK_ESTROGEN_RESPONSE_EARLY",
  "HALLMARK_ESTROGEN_RESPONSE_LATE"
)

# Filter rows to only selected pathways
hallmark_filtered <- hallmark[hallmark$term %in% selected_pathways, ]

# Split genes by pathway term
selected_hallmarks <- split(hallmark_filtered$gene, hallmark_filtered$term)
str(selected_hallmarks)

# Combine all genes in selected hallmark pathways and filter by expression matrix
pathway_genes <- unique(unlist(selected_hallmarks))
pathway_genes <- intersect(pathway_genes, colnames(expression_matrix))
heatmap_data <- expression_matrix[, pathway_genes]

# Build a two-column data frame Gene / Hallmark
gene_hallmark <- data.frame(
  Gene = unlist(selected_hallmarks),
  Hallmark = rep(names(selected_hallmarks), times = sapply(selected_hallmarks, length)),
  stringsAsFactors = FALSE
)

# Filter to only genes present in the heatmap data
gene_hallmark_subset <- gene_hallmark[gene_hallmark$Gene %in% colnames(heatmap_data), ]

# Combine INTERFERON_ALPHA_RESPONSE and INTERFERON_GAMMA_RESPONSE into INTERFERON_RESPONSE
gene_hallmark_subset$Hallmark <- gsub("HALLMARK_INTERFERON_(ALPHA|GAMMA)_RESPONSE", "INTERFERON_RESPONSE", gene_hallmark_subset$Hallmark)

# Assign colors to hallmark pathways
hallmark_colors <- c(
  "APICAL_JUNCTION" = "#ED5564",
  "EPITHELIAL_MESENCHYMAL_TRANSITION" = "#ffce54",
  "ANGIOGENESIS" = "#4fc1e8",
  "INTERFERON_RESPONSE" = "#8dff85",
  "IL6_JAK_STAT3_SIGNALING" = "#7bdf74",
  "INFLAMMATORY_RESPONSE" = "#6abf64",
  "ESTROGEN_RESPONSE_EARLY" = "#ac92eb",
  "ESTROGEN_RESPONSE_LATE" = "#7761eb"
)
annotation_colors_col <- list(Hallmark = hallmark_colors)

# Assign colors to samples
annotation_colors <- list(
  Sample = c(
    "WT_static" = "#FF0000",
    "WT_shear" = "#FF00FF",
    "CSB_static" = "#0000FF",
    "CSB_shear" = "#0dfcff"
  )
)

# Order samples in rows
heatmap_data2<-heatmap_data[c("WT1_1",    "WT1_2" ,   "WT1_3"  ,  "WT1_4",    
                             "WT2_1" ,   "WT2_2",    "WT2_3",    "WT2_4"  , 
                             "WT1_1SS" , "WT1_2SS"  ,"WT1_3SS" , "WT1_4SS" ,  
                             "WT2_1SS",  "WT2_2SS" , "WT2_3SS"  , "WT2_4SS" ,
                             "CSB1_1" ,  "CSB1_2"   ,"CSB1_3" ,  "CSB1_4",    
                             "CSB2_1" ,  "CSB2_2"   ,"CSB2_3"  , "CSB2_4"  ,
                             "CSB1_1SS", "CSB1_2SS", "CSB1_3SS", "CSB1_4SS", 
                             "CSB2_1SS", "CSB2_2SS", "CSB2_3SS", "CSB2_4SS") ,]

# Create named vector, assigning each gene to a hallmark
hallmark_labels <- setNames(gene_hallmark_subset$Hallmark, gene_hallmark_subset$Gene)

# Create row annotation
samples_sub <- samples[rownames(heatmap_data2), , drop = FALSE]
annotation_row <- data.frame(
  Sample = samples_sub$cell_type_condition,
  row.names = rownames(samples_sub))

# Create column annotation, removing prefix to match colors
annotation_col <- data.frame(
  Hallmark = gsub("^HALLMARK_", "", hallmark_labels[colnames(heatmap_data2)]),
  row.names = colnames(heatmap_data2),
  stringsAsFactors = FALSE
)
annotation_col$Hallmark <- factor(annotation_col$Hallmark, levels = names(hallmark_colors))

# Run one-way ANOVA for each gene in heatmap_data columns across your sample groups
samples <- samples[match(rownames(heatmap_data2), samples$sample_name), ]
anova_pvals <- apply(heatmap_data2, 2, function(gene_expr) {
  aov_res <- aov(gene_expr ~ samples$cell_type_condition)
  summary(aov_res)[[1]][["Pr(>F)"]][1]
})

# Sort genes by ANOVA p-value and pick top 250 genes
top_genes <- names(sort(anova_pvals, decreasing = FALSE))[1:250]
heatmap_data_top250 <- heatmap_data2[, top_genes]
annotation_col_top250 <- annotation_col[rownames(annotation_col) %in% top_genes, , drop = FALSE]

# Plot heatmap of Top 250 DEGs for select hallmark pathways
pheatmap::pheatmap(
  scale(heatmap_data_top250),
  cluster_rows = F,
  cluster_cols = TRUE,
  annotation_row = annotation_row,
  annotation_col = annotation_col_top250,
  annotation_colors = c(annotation_colors, annotation_colors_col),
  show_colnames = FALSE,
  show_rownames = FALSE,
  border_color = NA,
  main = "Top 250 Hallmark DEGs"
)

############################################################Static GSEA Analysis########################################################

############################################################Global hallmark GSEA

# CHANGE LIMMA INPUT HERE
input <- reslimma_static  # CSB_static - WT_static

# Add SYMBOLS to input table
input$hugo_symbol <- Hs_ann_filtered$SYMBOL[match(rownames(input), Hs_ann_filtered$ENSEMBL)]

# Remove NAs and duplicates
input <- input[!is.na(input$hugo_symbol), ]
input <- input[!duplicated(input$hugo_symbol), ]

# Generate a named vector of logFC for GSEA
original_gene_list <- input$logFC
names(original_gene_list) <- input$hugo_symbol
gene_list <- sort(na.omit(original_gene_list), decreasing = TRUE)
head(gene_list)

# Run GSEA using the Hallmark gene sets
gsea_hallmark <- GSEA(
  geneList = gene_list,
  TERM2GENE = hallmark,
  pvalueCutoff = 0.05,      # Loosen cutoff to catch borderline enrichments
  pAdjustMethod = "BH",
  minGSSize = 15,
  maxGSSize = 500,
  verbose = TRUE
)

# Extract results table
res <- gsea_hallmark@result

if(nrow(res) == 0){
  message("No enriched terms found with given parameters.")
} else {
  # Prepare Description as a factor ordered by NES ascending
  res$Description <- factor(res$Description, levels = res$Description[order(res$NES, decreasing = FALSE)])
  
  # Plot waterfall plot of Normalized Enrichment Scores
  ggplot(res, aes(x = Description, y = NES, fill = factor(NES > 0, levels = c(FALSE, TRUE)))) +
    geom_bar(stat = "identity", show.legend = FALSE) +
    coord_flip() +
    labs(
      title = "Waterfall plot of Normalized Enrichment Scores",
      x = "Pathway",
      y = "Normalized Enrichment Score (NES)"
    ) +
    scale_fill_manual(values = c("FALSE" = "firebrick", "TRUE" = "steelblue")) +
    theme_minimal(base_size = 12) +
    theme(axis.text.y = element_text(size = 9))
}

####################################################################GO TERM GSEA

# Run GSEA using biological processes
gse <- gseGO(geneList = gene_list, 
             ont = "BP", 
             keyType = "SYMBOL", 
             minGSSize = 3, 
             maxGSSize = 800, 
             pvalueCutoff = 0.05, 
             verbose = TRUE, 
             OrgDb = org.Hs.eg.db, 
             pAdjustMethod = "BH")

# Create dotplot of GO GSEA results
p<-dotplot(gse, showCategory=25, split=".sign") + facet_grid(.~.sign)
plot(p)

# Get list of terms from the dotplot
y_axis_labels <- p$data$Description
print(y_axis_labels)
 
# Select 20 most relevant terms from top 50
selected_terms <- c(
  "cellular component morphogenesis",
  "cell projection morphogenesis",
  "plasma membrane bounded cell projection morphogenesis",
  "cell part morphogenesis",
  "cell morphogenesis",
  "mesenchyme morphogenesis",
  "animal organ morphogenesis",
  "developmental growth involved in morphogenesis",
  "muscle tissue development",
  "neuron projection development",
  "neuron projection morphogenesis",
  "neuron development",
  "cell morphogenesis involved in neuron differentiation",
  "axonogenesis",
  "axon development",
  "synaptic signaling",
  "anterograde trans-synaptic signaling",
  "innate immune response",
  "regulation of immune response",
  "immune response-activating signaling pathway"
)


# Create a filtered GSEA object
filtered_result <- gse@result[gse@result$Description %in% selected_terms, ]
filtered_gsea_obj <- gse
filtered_gsea_obj@result <- filtered_result

# Plot dotplot
bp_plot <- dotplot(filtered_gsea_obj, showCategory = length(selected_terms), split = ".sign") + facet_grid(. ~ .sign)
plot(bp_plot)

#############################################################Static Volcano Plot########################################################

# CHANGE LIMMA INPUT HERE
to_plot <- reslimma_static

# Clean ENSEMBL IDs: remove version suffix if present
to_plot$ENSEMBL_clean <- sub("\\..*$", "", rownames(to_plot))

# Map ENSEMBL to SYMBOL using org.Hs.eg.db
symbols <- mapIds(org.Hs.eg.db,
                  keys = to_plot$ENSEMBL_clean,
                  column = "SYMBOL",
                  keytype = "ENSEMBL",
                  multiVals = "first")
to_plot$SYMBOL <- symbols

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)
to_plot$diffexpressed <- "NO"
# If log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
to_plot$diffexpressed[to_plot$logFC > 1.5 & to_plot$P.Value < 0.05] <- "UP"
# If log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
to_plot$diffexpressed[to_plot$logFC < -1.5 & to_plot$P.Value < 0.05] <- "DOWN"

# Eliminate NAs and undefined logFC
to_plot<-to_plot[to_plot$logFC!="NaN",]
to_plot<-to_plot[to_plot$logFC!="Inf",]
to_plot<-to_plot[to_plot$logFC!="-Inf",]

# Create a list of significantly expressed DEGs 
important_genes <- to_plot[abs(to_plot$logFC) > 1.5 & to_plot$P.Value < 0.05, ]
important_genes <- important_genes[!is.na(important_genes$SYMBOL) & important_genes$SYMBOL != "", ]
important_genes <- important_genes %>% arrange(desc(abs(logFC)))
important_genes_symbols <- list(important_genes$SYMBOL)

# Select for genes of interest, related to EndoMT
sig_genes <- important_genes %>% filter(
  SYMBOL %in% c(
    # EndoMT-related DOWN
    "DLL1", "CDH5", "PECAM1", "TIE1", "TEK", "NOTCH4",
    # EndoMT-related UP
    "THY1", "TAGLN2", "S100A4", "PRRX1",
    "ACTA2", "FN1", "ZEB1", "ZEB2", "PDPN"
    )
)

# Remove duplicates and keep the one with the smallest p value
sig_genes <- sig_genes %>%
  group_by(SYMBOL) %>%       
  slice_min(order_by = P.Value, n = 1, with_ties = FALSE) %>%  
  ungroup()

# Create volcano plot
options(ggrepel.max.overlaps = Inf)
ggplot(data = to_plot, aes(x = logFC, y = -log10(P.Value), col = diffexpressed)) +
  geom_vline(xintercept = c(-1.5, 1.5), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') + 
  geom_point(size = 2) + 
  scale_color_manual(values = c("#00AFBB", "grey", "#bb0c00"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) + 
  labs(color = "", x = expression("log"[2]*"FC"), y = expression("-log"[10]*"Pvalue")) + 
  geom_label_repel(data = sig_genes, # Add labels last to appear as the top layer  
                   aes(label = SYMBOL),
                   segment.color="black", 
                   force = 2,
                   nudge_y = 1) +
  geom_point(data = sig_genes,
             shape = 21,
             size = 2, 
             fill = "yellow", 
             colour = "black") + 
  ggtitle("") +
  theme_minimal() + theme(legend.position="none")

#################################################################Static GO Terms########################################################

# CHANGE LIMMA INPUT HERE
input <- reslimma_static

# Only look at genes with pvalue < 0.05 and log2foldchange > 0.6
genes_to_test_up <- rownames(input[input$logFC>1.5 & input$P.Value<.05,])
genes_to_test_down <- rownames(input[input$logFC<c(-1.5) & input$P.Value<.05,])

# Run enrichGo
GO_results <- enrichGO(gene =genes_to_test_up,
                       OrgDb = org.Hs.eg.db, 
                       keyType = "ENSEMBL", 
                       ont = "BP", 
                       pAdjustMethod = "BH", 
                       pvalueCutoff = 0.05, 
                       qvalueCutoff = 0.05, 
                       readable = TRUE)
as.data.frame(GO_results)

# Create GO term plots
edo <- pairwise_termsim(GO_results)
plot(emapplot(edo,cex_label_category= 0.75,cex_category = 1, showCategory=50))

###################################################### 2-column GO Term Dot Plot

# Run enrichGO seperately on upregulated and downregulated genes
GO_results_up <- enrichGO(gene =genes_to_test_up,
                          OrgDb = org.Hs.eg.db, 
                          keyType = "ENSEMBL", 
                          ont = "BP", 
                          pAdjustMethod = "BH", 
                          pvalueCutoff = 0.05, 
                          qvalueCutoff = 0.05, 
                          readable = TRUE)
as.data.frame(GO_results_up)

GO_results_down <- enrichGO(gene = genes_to_test_down,
                            OrgDb = org.Hs.eg.db, 
                            keyType = "ENSEMBL", 
                            ont = "BP", 
                            pAdjustMethod = "BH", 
                            pvalueCutoff = 0.05, 
                            qvalueCutoff = 0.05, 
                            readable = TRUE)
as.data.frame(GO_results_down)

# Create table of most upregulated and downregulated GO terms
GO_data_up <- data.frame(GO_results_up@result$Description, GO_results_up@result$ID, GO_results_up@result$GeneRatio, GO_results_up@result$Count, GO_results_up@result$pvalue, GO_results_up@result$p.adjust)
colnames(GO_data_up) <- c("Description", "GO.ID", "GeneRatio", "Count", "pvalue", "adj.p")
GO_data_up$label <- "CSB"
GO_data_up<- GO_data_up[order(GO_data_up$pvalue),]
GO_data_down <- data.frame(GO_results_down@result$Description, GO_results_down@result$ID, GO_results_down@result$GeneRatio, GO_results_down@result$Count, GO_results_down@result$pvalue, GO_results_down@result$p.adjust)
colnames(GO_data_down) <- c("Description", "GO.ID", "GeneRatio", "Count", "pvalue", "adj.p")
GO_data_down$label <- "WT"
GO_data_down<- GO_data_down[order(GO_data_down$pvalue),]
GO_data <- rbind(GO_data_up, GO_data_down)


# Select a collection of GO terms to plot
GO_data_mesenchymal <- GO_data[grep("mesenchymal|mesenchyme|mesoderm|fibroblast|stromal|epithelial-mesenchymal transition|EMT|mesenchymal differentiation|cell motility|extracellular matrix",GO_data$Description, ignore.case = TRUE), ]
GO_data_ossification <- GO_data[grep("ossification|bone development|osteoblast|osteogenesis|calcification", GO_data$Description, ignore.case = TRUE), ]
GO_data_EndoMT<-rbind(GO_data_mesenchymal, GO_data_ossification)

GO_data_cytoskeleton <- GO_data[grep("cytoskeleton|actin|microtubule|tubulin|kinesin|dynein|spindle|centrosome|cilia|intermediate filament|vimentin|keratin|stress fiber|focal adhesion|lamellipodia|filopodia|cell junction",GO_data$Description, ignore.case = TRUE), ]#GO_data_microtubule <- GO_data[grep("microtubule|tubulin|kinesin|dynein|spindle|centrosome|cilia", GO_data$Description, ignore.case = TRUE), ]
GO_data_ECM <- GO_data[grep("matrix|extracellular matrix|ECM|metalloproteinase|collagen|basement membrane|proteolysis|degradation|remodeling|fibrosis|cell adhesion|integrin|focal adhesion|tissue remodeling|matrix organization", GO_data$Description, ignore.case = TRUE), ]
GO_data_Structure<-rbind(GO_data_cytoskeleton, GO_data_ECM)

GO_data_innate_immune <- GO_data[grep("innate immune response|toll-like receptor|pattern recognition receptor|interferon|cytokine production|inflammatory response", GO_data$Description, ignore.case = TRUE), ]
GO_data_active_immune <- GO_data[grep("adaptive immune response|T cell activation|B cell activation|antigen processing|antigen presentation|immune response regulation|cytokine mediated signaling", GO_data$Description, ignore.case = TRUE), ]
GO_data_immune <- rbind(GO_data_innate_immune, GO_data_active_immune)

# Optional: Combine GO term lists
GO_combined <- rbind(GO_data_mesenchymal, GO_data_Structure)

# CHANGE GO TERM SELECTION HERE
GO_data_selection <- GO_combined

# Select top 10 DEG terms based on adjusted p value<0.05
GO_data_sort <- subset(GO_data_selection, adj.p < 0.05)
GO_data_sort <- GO_data_sort[order(GO_data_sort$adj.p),]
GO_data_filtered <- GO_data_sort[1:10,]

# Add comparison labels to DEG lists
label1 <- "CSB" 
label2 <- "WT"

final_df<-GO_data_filtered

# Assign metrics to Selected GO terms for each CSB and WT samples
for (i in 1:nrow(GO_data_filtered)) {
  current_label <- GO_data_filtered$label[i]
  
  if (!is.na(current_label) && current_label == "CSB") {
    new_row <- data.frame(
      Description = GO_data_filtered$Description[i],
      GO.ID = GO_data_filtered$GO.ID[i],
      GeneRatio = 0,
      Count = 0,
      pvalue = 1,
      adj.p = 1,
      label = label2
    )
    final_df <- rbind(final_df, new_row)
  } else if (!is.na(current_label) && current_label == "WT") {
    new_row <- data.frame(
      Description = GO_data_filtered$Description[i],
      GO.ID = GO_data_filtered$GO.ID[i],
      GeneRatio = 0,
      Count = 0,
      pvalue = 1,
      adj.p = 1,
      label = label1
    )
    final_df <- rbind(final_df, new_row)
  }
}
final_df <- na.omit(final_df)

# Create plot
ggplot(data = final_df, aes(x = label, y = Description, color = -log10(pvalue), size = Count)) + 
  geom_point() +
  scale_color_gradient(low = "red", high = "blue", limits = c(0, 10)) +
  theme_bw() + 
  ylab("") + 
  xlab("") + 
  ggtitle("GO enrichment analysis")

################################################Select Static Gene Set Box Plots########################################################

# Create a list of gene lists extracted from Gene_Sets.R
gene_sets <- list(
  Mesenchymal_Markers = Mesenchymal_Markers,
  EndMt = EndMt,
  Arterial_VEC = Arterial_VEC,
  Venous_VEC = Venous_VEC,
  Tip_Cells = Tip_Cells,
  Stalk_Cells = Stalk_Cells,
  VEC_Markers = VEC_Markers,
  Ossification = Ossification,
  TGFB = TGFB,
  WNT = WNT,
  NOTCH = NOTCH,
  DNA_Damage_Recognition = DNA_Damage_Recognition,
  Quiescence = Quiescence,
  Apoptosis = Apoptosis,
  Senescence = Senescence,
  CSB_Related = CSB_Related,
  Cell_Cycle = Cell_Cycle,
  Integrin_Regulator = Integrin_Regulator,
  ECM_Binding = ECM_Binding,
  Focal_Adhesion = Focal_Adhesion,
  MMP = MMP,
  Cadherins = Cadherins,
  Protocadherins = Protocadherins,
  CAMs = CAMs,
  Adherens_Junctions = Adherens_Junctions,
  Tight_Junctions = Tight_Junctions,
  Cytoskeletal_Remodeling = Cytoskeletal_Remodeling,
  RHO_GTPase = RHO_GTPase,
  Cytoskeleton = Cytoskeleton,
  Angiogenesis = Angiogenesis,
  Mechanosensing_Stress = Mechanosensing_Stress,
  Inflammation_VEC_Activation = Inflammation_VEC_Activation,
  Innate_Immune_Response = Innate_Immune_Response,
  Metabolic_Reprogramming = Metabolic_Reprogramming,
  Permeability_Barrier_Function = Permeability_Barrier_Function,
  Invasion_EndoMT = Invasion_EndoMT,
  Vasoregulation = Vasoregulation,
  Hypertension_Genes = Hypertension,
  Calcification = Calcification
)

# Use the list of lists to create a table of lists
gene_table <- do.call(rbind, lapply(names(gene_sets), function(set_name) {
  data.frame(Gene = gene_sets[[set_name]], Group = set_name, stringsAsFactors = FALSE)
}))

# Extract limma results into a data frame
limma_df <- data.frame(ensembl_gene_id = rownames(reslimma_static),
                       log2FC = reslimma_static$logFC,
                       pvalue = reslimma_static$P.Value,
                       padj = reslimma_static$adj.P.Val,
                       stringsAsFactors = FALSE)

# Get mapping: Ensembl ID -> HGNC symbol
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mapping <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                 filters = "ensembl_gene_id",
                 values = limma_df$ensembl_gene_id,
                 mart = ensembl)

# Remove entries with empty symbols
mapping <- mapping[mapping$hgnc_symbol != "", ]

# Merge limma_df with mapping to add gene symbols
limma_df <- merge(limma_df, mapping, by = "ensembl_gene_id")

# Create a final table and filter out genes where abs(log2FC)<1.5 and padj>0.05
final_table<-cbind(gene_table, limma_df[match(gene_table$Gene, limma_df$hgnc_symbol), c("log2FC", "pvalue", "padj")])
final_table<- final_table[!is.na(final_table$log2FC), ]
final_table_filtered <- final_table[!(final_table$log2FC > -1.5 & final_table$log2FC < 1.5 & final_table$padj > 0.05), ]

# Plot significant DEGs in list
ggplot(final_table_filtered, aes(x = reorder(Gene, log2FC), y = log2FC, fill = Group)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  labs( x = "Gene", y = "log2FC") +
  theme_minimal()

##################################################Specific Static Gene Box Plots########################################################

# Convert expression matrix to long format for boxplots
for_boxplot <- as.data.frame(expression_matrix)
for_boxplot$sample_name <- rownames(for_boxplot)

# Gather genes into long format
for_boxplot_long <- for_boxplot %>%
  pivot_longer(cols = -sample_name, names_to = "ENSEMBL", values_to = "value")

# Clean sample names if needed
for_boxplot_long$sample_name <- gsub("\\.", "-", for_boxplot_long$sample_name)

# Add sample metadata columns by matching sample_name
for_boxplot_long <- for_boxplot_long %>%
  left_join(samples, by = "sample_name")

# Extract cell_line from sample_name
for_boxplot_long <- for_boxplot_long %>%
  mutate(cell_line_extracted = sub("(_.*)", "", sample_name))
for_boxplot_long$shape <- cell_line_shapes[for_boxplot_long$cell_line_extracted]

# Assign shapes to cell_line
cell_line_shapes <- c(
  "WT1" = 16,  # filled circle
  "WT2" = 17,  # filled triangle
  "CSB1" = 15, # filled square
  "CSB2" = 8   # asterisk
)

# Make cell_type_condition a factor with your desired order
label_order <- c("WT_static", "WT_shear", "CSB_static", "CSB_shear")
for_boxplot_long$cell_type_condition <- factor(for_boxplot_long$cell_type_condition, levels = label_order)

# Rename ENSEMBL to symbol for consistency with other analyses
colnames(for_boxplot_long)[colnames(for_boxplot_long) == "ENSEMBL"] <- "symbol"
for_boxplot_long <- for_boxplot_long[, !duplicated(colnames(for_boxplot_long))]

# Select for only static conditions
for_boxplot_sub <- for_boxplot_long %>%
  filter(condition == "static", cell_line %in% c("WT1", "WT2", "CSB1", "CSB2"))

# Ensure that there are at least 2 samples per cell_type_condition for statistical testing
df_filtered <- for_boxplot_sub %>%
  group_by(cell_type_condition) %>%
  filter(n() > 1) %>%
  ungroup()

# Create pairwise comparisons for statistical testing
results_pairs <- combn(unique(as.character(for_boxplot_sub$cell_type_condition)), 2, simplify = FALSE)

# Select gene subset from gene lists, or select specific genes of interest by symbol
special <- c("MYOD1", "MYF5", "MYOG", "MYF6", "PAX7", "DES", "ACTA1", "TNNT1", "TNNT3", "MYH1")
special <- c("PCDHA1", "PCDHA2", "PCDHA3", "PCDHA4", "PCDHA5", "PCDHA6", "PCDHA7", "PCDHA8", "PCDHA9", "PCDHA10", "PCDHA11", "PCDHAC1", "PCDHAC2", "PCDHB1", "PCDHB2", "PCDHB3", "PCDHB4", "PCDHB5", "PCDHB6", "PCDHB7", "PCDHB8", "PCDHB9", "PCDHB10", "PCDHB11", "PCDHB12", "PCDHB13", "PCDHB14", "PCDHB15", "PCDHB16", "PCDHB17", "PCDHB18", "PCDHB19", "PCDHB20", "PCDHB21", "PCDHGA1", "PCDHGA2", "PCDHGA3", "PCDHGA4", "PCDHGA5", "PCDHGA6", "PCDHGA7", "PCDHGA8", "PCDHGA9", "PCDHGA10", "PCDHGA11", "PCDHGB1", "PCDHGB2", "PCDHGB3", "PCDHGB4", "PCDHGB5", "PCDHGB6", "PCDHGB7", "PCDHGC3", "PCDHGC4", "PCDHGC5", "PCDH1", "PCDH7", "PCDH8", "PCDH9", "PCDH10", "PCDH11X", "PCDH11Y", "PCDH12", "PCDH15", "PCDH17", "PCDH18", "PCDH19", "PCDH20")


# Filter plot_genes to significant genes only
subset_results <-  subset(for_boxplot_sub, symbol %in% special)

# Run t-tests per gene
test_results <- subset_results %>%
  group_by(symbol) %>%
  t_test(value ~ cell_type_condition, comparisons = results_pairs) %>%
  filter(p <= 0.05) %>%
  pull(symbol) %>%
  unique()
plot_genes <- subset_results %>% filter(symbol %in% test_results)

# Optional: Include all genes (not just significant ones)
#plot_genes <- subset_results

# Plot gene boxplots
ggplot(data = plot_genes, aes(x = cell_type_condition, y = value, fill = cell_type_condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 1) + 
  geom_jitter(width = 0.1, size = 1, alpha = 1) + 
  theme_minimal() +
  scale_fill_manual(values = c(
  "WT_static" = "#FF0000",
  "CSB_static" = "#0000FF"
  )) +
  stat_compare_means(comparisons = results_pairs, label = "p.signif", method = "t.test")+
  facet_wrap(~ symbol, scales ="free_y") +
  ylab("Log Mean Expression") +
  theme(
    legend.title = element_blank(),
    axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
    strip.text = element_text(face = "bold", size = 8))

# Merge individual boxplots into one plot (no significance shown)
ggplot(plot_genes, aes(x = symbol, y = value, fill = cell_type_condition)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, position = position_dodge(width = 0.8)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
              size = 1, alpha = 0.6, aes(color = cell_type_condition)) +
  theme_minimal() +
  scale_fill_manual(values = c(
    "WT_static" = "#FF0000",
    "CSB_static" = "#0000FF"
  )) +
  scale_color_manual(values = c(
    "WT_static" = "#FF0000",
    "CSB_static" = "#0000FF"
  )) +
  ylab("Log Mean Expression") +
  xlab("Gene") +
  theme(
    legend.title = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
    axis.text.y = element_text(size = 8),
    axis.title = element_text(size = 10)
  )

####==================================Relative Shear Stress Fold Change Analysis============================================================#### 

# This section is for analyzing relative shear stress responses between CSB and WT cells
# It takes into consideration the original levels of gene expression in CSB and WT static cells, displaying the delta fold change in shear stress conditions
# shear stress conditions relative to their static counterparts, rather than simply comparing the CSB and WT shear stress samples directly.

#####################Create Expression Matrix for Relative Shear Stress Analysis########################################################

# Create expression matrix from the DGEList object
label <- factor(rep(c("WT_static", "WT_shear", "CSB_static", "CSB_shear"), each = 8))
names(label) <- colnames(y)  

# Create design matrix
design <- model.matrix(~0 + label)
colnames(design) <- levels(label)

# Define contrasts
contr.matrix <- makeContrasts(
  cell_line_static = CSB_static - WT_static,
  cell_line_shear  = CSB_shear - WT_shear,
  WT_shear         = WT_shear - WT_static,
  CSB_shear        = CSB_shear - CSB_static,
  Interaction      = (CSB_shear - CSB_static) - (WT_shear - WT_static),
  levels = colnames(design)
)

# Run voom
v <- voom(y, design = design, plot = TRUE)
fit <- lmFit(v, design)

# Fit interaction contrast
cfit_interaction <- contrasts.fit(fit, contrasts = contr.matrix[,"Interaction"])
efit_interaction <- eBayes(cfit_interaction)
tfit_interaction <- treat(efit_interaction, lfc=log2(1.5))
dt_interaction <- decideTests(tfit_interaction)

# Summarize and extract results
summary(dt_interaction)
res_interaction <- topTable(tfit_interaction, coef=1, adjust.method="BH", sort.by="P", n=Inf)

##############################################################Shear Volcano Plot########################################################

# Change which table is set to input!!!
to_plot <- res_interaction

# Clean ENSEMBL IDs: remove version suffix if present
to_plot$ENSEMBL_clean <- sub("\\..*$", "", rownames(to_plot))

# Map ENSEMBL to SYMBOL using org.Hs.eg.db
symbols <- mapIds(org.Hs.eg.db,
                  keys = to_plot$ENSEMBL_clean,
                  column = "SYMBOL",
                  keytype = "ENSEMBL",
                  multiVals = "first")
to_plot$SYMBOL <- symbols

# Add a column to the data frame to specify if they are UP- or DOWN- regulated (log2fc respectively positive or negative)
to_plot$diffexpressed <- "NO"
# If log2Foldchange > 0.6 and pvalue < 0.05, set as "UP"
to_plot$diffexpressed[to_plot$logFC > 1.5 & to_plot$P.Value < 0.05] <- "UP"
# If log2Foldchange < -0.6 and pvalue < 0.05, set as "DOWN"
to_plot$diffexpressed[to_plot$logFC < -1.5 & to_plot$P.Value < 0.05] <- "DOWN"

# Remove rows with NaN or Inf logFC values
to_plot<-to_plot[to_plot$logFC!="NaN",]
to_plot<-to_plot[to_plot$logFC!="Inf",]
to_plot<-to_plot[to_plot$logFC!="-Inf",]

# Create a list of significantly upregulated and downregulated genes
important_genes <- to_plot[abs(to_plot$logFC) > 1.5 & to_plot$P.Value < 0.05, ]
important_genes <- important_genes[!is.na(important_genes$SYMBOL) & important_genes$SYMBOL != "", ]
important_genes_symbols <- list(important_genes$SYMBOL)

# Create volcano plot
options(ggrepel.max.overlaps = Inf)
ggplot(data = to_plot, aes(x = logFC, y = -log10(P.Value), col = diffexpressed)) +
  geom_vline(xintercept = c(-1.5, 1.5), col = "gray", linetype = 'dashed') +
  geom_hline(yintercept = -log10(0.05), col = "gray", linetype = 'dashed') + 
  geom_point(size = 2) + 
  scale_color_manual(values = c("#00AFBB", "grey", "#bb0c00"),
                     labels = c("Downregulated", "Not significant", "Upregulated")) + 
  labs(color = "", x = expression("log"[2]*"FC"), y = expression("-log"[10]*"Pvalue")) + 
  ggtitle("") +
  theme_minimal() + theme(legend.position="none")

##################################################################Shear GO Terms########################################################

# CHANGE LIMMA INPUT HERE
input <- res_interaction

###################################################### 2-column GO Term Dot Plot

# Run enrichGO seperately on upregulated and downregulated genes
genes_up <- rownames(input[input$logFC>1.5 & input$P.Value<.05,])
genes_down <- rownames(input[input$logFC<c(-1.5) & input$P.Value<.05,])
GO_results_up <- enrichGO(gene =genes_up,
                          OrgDb = org.Hs.eg.db, 
                          keyType = "ENSEMBL", 
                          ont = "BP", 
                          pAdjustMethod = "BH", 
                          pvalueCutoff = 0.05, 
                          qvalueCutoff = 0.05, 
                          readable = TRUE)
as.data.frame(GO_results_up)

GO_results_down <- enrichGO(gene = genes_down,
                            OrgDb = org.Hs.eg.db, 
                            keyType = "ENSEMBL", 
                            ont = "BP", 
                            pAdjustMethod = "BH", 
                            pvalueCutoff = 0.05, 
                            qvalueCutoff = 0.05, 
                            readable = TRUE)
as.data.frame(GO_results_down)

# Create table of most upregulated and downregulated GO terms
GO_data_up <- data.frame(GO_results_up@result$Description, GO_results_up@result$ID, GO_results_up@result$GeneRatio, GO_results_up@result$Count, GO_results_up@result$pvalue, GO_results_up@result$p.adjust)
colnames(GO_data_up) <- c("Description", "GO.ID", "GeneRatio", "Count", "pvalue", "adj.p")
GO_data_up$label <- "CSB"
GO_data_up<- GO_data_up[order(GO_data_up$pvalue),]
GO_data_down <- data.frame(GO_results_down@result$Description, GO_results_down@result$ID, GO_results_down@result$GeneRatio, GO_results_down@result$Count, GO_results_down@result$pvalue, GO_results_down@result$p.adjust)
colnames(GO_data_down) <- c("Description", "GO.ID", "GeneRatio", "Count", "pvalue", "adj.p")
GO_data_down$label <- "WT"
GO_data_down<- GO_data_down[order(GO_data_down$pvalue),]
GO_data <- rbind(GO_data_up, GO_data_down)

# Select a collection of GO terms to plot
GO_data_cytoskeleton <- GO_data[grep("cytoskeleton|actin|microtubule|tubulin|kinesin|dynein|spindle|centrosome|cilia|intermediate filament|vimentin|keratin|stress fiber|focal adhesion|lamellipodia|filopodia|cell junction",GO_data$Description, ignore.case = TRUE), ]#GO_data_microtubule <- GO_data[grep("microtubule|tubulin|kinesin|dynein|spindle|centrosome|cilia", GO_data$Description, ignore.case = TRUE), ]
GO_data_ECM <- GO_data[grep("matrix|extracellular matrix|ECM|metalloproteinase|collagen|basement membrane|proteolysis|degradation|remodeling|fibrosis|cell adhesion|integrin|focal adhesion|tissue remodeling|matrix organization", GO_data$Description, ignore.case = TRUE), ]
GO_data_Structure<-rbind(GO_data_cytoskeleton, GO_data_ECM)

# CHANGE GO TERM SELECTION HERE
GO_data_selection <- GO_data_cytoskeleton

# Select top 10 DEG terms
GO_data_sort <- subset(GO_data_selection, adj.p < 0.05)
GO_data_sort <- GO_data_sort[order(GO_data_sort$adj.p),]
GO_data_filtered <- GO_data_sort[1:10,]

# Add comparison labels to DEG lists
label1 <- "CSB" 
label2 <- "WT"

final_df<-GO_data_filtered

# Assign metrics to Selected GO terms for each CSB and WT samples
for (i in 1:nrow(GO_data_filtered)) {
  current_label <- GO_data_filtered$label[i]
  
  if (!is.na(current_label) && current_label == "CSB") {
    new_row <- data.frame(
      Description = GO_data_filtered$Description[i],
      GO.ID = GO_data_filtered$GO.ID[i],
      GeneRatio = 0,
      Count = 0,
      pvalue = 1,
      adj.p = 1,
      label = label2
    )
    final_df <- rbind(final_df, new_row)
  } else if (!is.na(current_label) && current_label == "WT") {
    new_row <- data.frame(
      Description = GO_data_filtered$Description[i],
      GO.ID = GO_data_filtered$GO.ID[i],
      GeneRatio = 0,
      Count = 0,
      pvalue = 1,
      adj.p = 1,
      label = label1
    )
    final_df <- rbind(final_df, new_row)
  }
}
final_df <- na.omit(final_df)

# Create plot
ggplot(data = final_df, aes(x = label, y = Description, color = -log10(pvalue), size = Count)) + 
  geom_point() +
  scale_color_gradient(low = "red", high = "blue", limits = c(0, 10)) +
  theme_bw() + 
  ylab("") + 
  xlab("") + 
  ggtitle("GO enrichment analysis")

#################################################Create Shear Gene Set Box Plots####################################################

# Extract limma results into a data frame
limma_df <- data.frame(ensembl_gene_id = rownames(res_interaction),
                       log2FC = res_interaction$logFC,
                       pvalue = res_interaction$P.Value,
                       padj = res_interaction$adj.P.Val,
                       stringsAsFactors = FALSE)

# Get mapping: Ensembl ID -> HGNC symbol
ensembl <- useMart("ensembl", dataset = "hsapiens_gene_ensembl")
mapping <- getBM(attributes = c("ensembl_gene_id", "hgnc_symbol"),
                 filters = "ensembl_gene_id",
                 values = limma_df$ensembl_gene_id,
                 mart = ensembl)

# Remove entries with empty symbols
mapping <- mapping[mapping$hgnc_symbol != "", ]

# Merge limma_df with mapping to add gene symbols
limma_df <- merge(limma_df, mapping, by = "ensembl_gene_id")

# Gene Sets
gene_table <- tribble(
  ~Gene,      ~Group,
  # Shear stress / Quiescence
  "KLF4",     "Shear stress / Quiescence",
  "RB1",      "Shear stress / Quiescence",

  # TGFβ Signaling
  "TGFB2",    "TGFβ Signaling",
  "FST",      "TGFβ Signaling",
  "NOG",      "TGFβ Signaling",
  
  # WNT signaling
  "WNT5A",    "WNT Signaling",
  "WNT3",     "WNT Signaling",
  "FZD2",     "WNT Signaling",
  "FZD10",    "WNT Signaling",
  "SFRP1",    "WNT Signaling",
  
  # Angiogenesis
  "TMEM100",  "Angiogenesis",
  "VCAM1",    "Angiogenesis",
  "SELE",     "Angiogenesis",
  "MMP1",     "Angiogenesis",
  "MMP9",     "Angiogenesis",
  "SPP1",     "Angiogenesis",
  "LAMA5",    "Angiogenesis",
  "LAMB3",    "Angiogenesis",
  "VCAN",     "Angiogenesis",
  "LOX",      "Angiogenesis",
  "COL1A1",   "Angiogenesis",
  "NEXN",     "Angiogenesis",
  "LUM",      "Angiogenesis",
  "VEGFA",    "Angiogenesis",
  "CLEC14A",  "Angiogenesis",
  "EPHB2",    "Angiogenesis",
  
  # Vascular tone / Hypertension
  "EDNRA",    "Vascular tone",
  "EDNRB",    "Vascular tone",
  "GUCY1A1",  "Vascular tone",
  "KCNMA1",   "Vascular tone",
  "NPR1",     "Vascular tone",
  "REN",      "Vascular tone",
  
  # EndoMT / Mesenchymal transition
  "PRRX1",    "EndoMT",
  "TWIST1",   "EndoMT",
  "THY1",     "EndoMT",
  "ALPL",     "EndoMT",
  "RUNX2",    "EndoMT",
  "SOX9",     "EndoMT"
)
gene_table<- as.data.frame(gene_table)

# Create a final table and filter out genes where abs(log2FC)<1.5 and padj>0.05
final_table<-cbind(gene_table, limma_df[match(gene_table$Gene, limma_df$hgnc_symbol), c("log2FC", "pvalue", "padj")])
final_table<- final_table[!is.na(final_table$log2FC), ]
final_table_filtered <- final_table[!(final_table$log2FC > -1.5 & final_table$log2FC < 1.5 & final_table$padj > 0.05), ]

# Plot significant DEGs in list
ggplot(final_table_filtered, aes(x = reorder(Gene, log2FC), y = log2FC, fill = Group)) +
  geom_bar(stat = "identity", show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ Group, scales = "free_y") +
  labs(title = "Gene Expression in CSB vs WT vECs", x = "Gene", y = "log2FC") +
  theme_minimal()

