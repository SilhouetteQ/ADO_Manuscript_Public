library(kableExtra)
library(DESeq2)
library(dplyr)
library(tibble)
library(org.Mm.eg.db)
dds_study1_and_study2 <- function(count_matrix, filter = TRUE) {
    if(filter){
        # remove lowly expressed genes
        smallestGroupSize <- 7
        # #! default 10
        keep <- rowSums(count_matrix >= 10) >= smallestGroupSize
        count_matrix <- count_matrix[keep, ]
    }
    colnames(count_matrix)
    genotype <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[1]
    }) %>% unlist()
    treatment <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[2]
    }) %>% unlist()
    treat_time <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[3]
    }) %>% unlist()
    batch <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[4]
    }) %>% unlist()
    coldata <- data.frame(
        genotype = factor(genotype),
        treatment = factor(treatment),
        treat_time = factor(treat_time, levels = c("0", "2", "6", "18")),
        batch = factor(batch),
        treat_treat_time = paste0(treatment, "_", treat_time)
    )
    coldata$treatment <- factor(ifelse(coldata$treat_time == "0", "U", as.character(coldata$treatment)))
    coldata$treat_treat_time <- factor(ifelse(coldata$treat_time == "0", "U_0", as.character(coldata$treat_treat_time)))
    dds <- DESeqDataSetFromMatrix(
        countData = round(count_matrix),
        colData = coldata,
        design = ~ batch + treat_treat_time
    )
    if ("U" %in% dds$treatment) {
        dds$treatment <- relevel(dds$treatment, ref = "U")
    }
    # ! collapse technical replicates
    replicates_reduce <- TRUE
    if (replicates_reduce) {
        dds$forcol <- paste0(dds$genotype, "_", dds$treat_time, "_", dds$treatment, "_", dds$batch)
        ddsColl <- collapseReplicates(dds, dds$forcol, renameCols = FALSE)
        dds <- ddsColl
    }
    print(dim(assay(dds)))
    return(dds)
    }
mouse_calcium_genes = c(
    'Cacna1s', 'Cacna1c', 'Cacna1d', 'Cacna1f', 'Cacna1a', 'Cacna1b',
    'Cacna1e', 'Cacna1g', 'Cacna1h', 'Cacna1i', 'Cacnb1', 'Cacnb2', 
    'Cacnb3', 'Cacnb4', 'Cacna2d1', 'Cacna2d2', 'Cacna2d3', 'Cacna2d4',
    'Cacng1', 'Cacng2', 'Cacng3', 'Cacng4', 'Cacng5', 'Cacng6', 'Cacng7', 
    'Cacng8', 'Ryr1', 'Ryr2', 'Ryr3', 'Itpr1', 'Itpr2', 'Itpr3', 'Tpcn1', 
    'Tpcn2', 'Tmem63a', 'Tmem63b', 'Trpc1', 'Trpc2', 'Trpc3', 'Trpc4', 
    'Trpc5', 'Trpc6', 'Trpc7', 'Trpv1', 'Trpv2', 'Trpv3', 'Trpv4', 'Trpv5', 
    'Trpv6', 'Trpm1', 'Trpm2', 'Trpm3', 'Trpm4', 'Trpm5', 'Trpm6', 'Trpm7', 
    'Trpm8', 'Trpa1', 'Mcoln1', 'Mcoln2', 'Mcoln3', 'Pkd2', 'Pkd2l1', 
    'Pkd2l2', 'Orai1', 'Orai2', 'Orai3', 'Stim1', 'Stim2', 'P2rx1', 
    'P2rx2', 'P2rx3', 'P2rx4', 'P2rx5', 'P2rx6', 'P2rx7', 'Piezo1', 
    'Piezo2', 'Grin1', 'Grin2a', 'Grin2b', 'Grin2c', 'Grin2d', 'Grin3a', 
    'Grin3b', 'Gria1', 'Gria2', 'Gria3', 'Gria4', 'Calhm1', 'Calhm2', 
    'Calhm3', 'Calhm4', 'Calhm5', 'Calhm6'
)

count_with_syn <- readRDS("data_output/Read_count/Batch1/count_with_syn.rds")
count_with_syn_Nicole <- readRDS("data_output/Read_count/Batch2/count_with_syn.rds")
count_with_syn_Nicole <- count_with_syn_Nicole %>%
    rownames_to_column("geneid") 
colnames(count_with_syn_Nicole) <- gsub("_4", "_7", colnames(count_with_syn_Nicole))
colnames(count_with_syn_Nicole) <- gsub("_3", "_6", colnames(count_with_syn_Nicole))
colnames(count_with_syn_Nicole) <- gsub("_2", "_5", colnames(count_with_syn_Nicole))
colnames(count_with_syn_Nicole) <- gsub("_1", "_4", colnames(count_with_syn_Nicole))
colnames(count_with_syn_Nicole) <- gsub("G", "", colnames(count_with_syn_Nicole))

count_with_syn <- count_with_syn %>%
    rownames_to_column("geneid") 
count_matrix_all <- count_with_syn %>%
    left_join(count_with_syn_Nicole, by = "geneid") %>%
    dplyr::select("geneid", contains(c("0", "A_2", "C_6", "D_2", "D_6"))) %>%
    dplyr::select(-contains("KO")) %>%
    column_to_rownames("geneid")

dds_all_unfilter <- dds_study1_and_study2(count_matrix_all, FALSE)
dds_all_unfilter <- estimateSizeFactors(dds_all_unfilter)
normalized_counts <- counts(dds_all_unfilter, normalized = TRUE)
dim(normalized_counts)
# mouse_calcium_genes <- c("Adora1", "Adora2a", "Adora2b", "Adora3")
# mouse_calcium_genes <- c("Gnai1", "Gnaq", "Gnas", "Gnai2")

mouse_calcium_genes_ensembl_id <- mapIds(org.Mm.eg.db, keys = mouse_calcium_genes, column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first")
ids <- mouse_calcium_genes_ensembl_id[mouse_calcium_genes_ensembl_id %in% row.names(normalized_counts)] %>%
    as.data.frame() %>%
    rownames_to_column("genename") %>%
    rename(
        ENSEMBL = 2
    )
normalized_counts_mouse_calcium_genes <- normalized_counts[ids$ENSEMBL, ] %>%
    as.data.frame() %>%
    mutate(
        control_mean = rowMeans(across(starts_with("WT_A_0")), na.rm = TRUE),
        ADO_2h_mean = rowMeans(across(starts_with("WT_A_2")), na.rm = TRUE),
        CMP_6h_mean = rowMeans(across(starts_with("WT_C_6")), na.rm = TRUE),
        DNP_2h_mean = rowMeans(across(starts_with("WT_D_2")), na.rm = TRUE),
        DNP_6h_mean = rowMeans(across(starts_with("WT_D_6")), na.rm = TRUE)
    ) %>%
    dplyr::select(control_mean, ADO_2h_mean, CMP_6h_mean, DNP_2h_mean, DNP_6h_mean) %>%
    mutate(across(everything(), ~ round(.x, digits = 1))) %>%
    rownames_to_column("ENSEMBL") %>%
    left_join(ids, by = c("ENSEMBL" = "ENSEMBL")) %>%
    column_to_rownames("genename")

head(normalized_counts_mouse_calcium_genes)

#! give significance
dds_all <- readRDS("data_output/dds_all.rds")
d2 <- results(dds_all, contrast = c("treat_treat_time", "D_2", "U_0"), alpha = 0.05)
d6 <- results(dds_all, contrast = c("treat_treat_time", "D_6", "U_0"), alpha = 0.05)
c6 <-  results(dds_all, contrast = c("treat_treat_time", "C_6", "U_0"), alpha = 0.05)
a2 <- results(dds_all, contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.05)

attach_sign <- function(df) {
    data.frame(ensembl = ids$ENSEMBL) %>%
        left_join(as.data.frame(df) %>% rownames_to_column("ensembl"), by = c("ensembl" = "ensembl")) %>%
        mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
        mutate(significance = ifelse(padj < 0.001, " ***", ifelse(padj < 0.01, " **", ifelse(padj < 0.05, " *", "")))) %>%
        pull(significance)
}

normalized_counts_mouse_calcium_genes_att <- normalized_counts_mouse_calcium_genes %>%
    mutate(
        ADO_2h_mean = paste0(ADO_2h_mean, attach_sign(a2)),
        CMP_6h_mean = paste0(CMP_6h_mean, attach_sign(c6)),
        DNP_2h_mean = paste0(DNP_2h_mean, attach_sign(d2)),
        DNP_6h_mean = paste0(DNP_6h_mean, attach_sign(d6))
    ) %>%
    dplyr::select(-ENSEMBL) %>%
    rownames_to_column("Gene Name")

normalized_counts_mouse_calcium_genes %>%
    rownames_to_column("Gene Name") %>%
    left_join(as.data.frame(a2) %>% rownames_to_column("ensembl"), by = c("ENSEMBL" = "ensembl")) %>%
    filter(padj < 0.05) 


kable(normalized_counts_mouse_calcium_genes_att,
    format = "latex",
    row.names = TRUE,
    booktabs = TRUE
    # digits = c(NA, 1, 1, 1, NA)
)

latex_code <- kable(
  normalized_counts_mouse_calcium_genes_att,
  format = "latex",
  longtable = TRUE,
  booktabs = TRUE,
  caption = "Classes",
  label = "tab:gene-summary",
  escape = FALSE,
) %>%
  column_spec(1:6, width = "3cm")


