library(dplyr)
library(tibble)
library(readr)

load_count_with_syn <- function(filename) {
    count_matrix <- readr::read_tsv(filename)
    count_with_syn <- count_matrix %>%
        mutate(trim_name = gsub("\\.[0-9]*$", "", gene_id)) %>%
        dplyr::select(-c(1, 2)) %>%
        group_by(trim_name) %>%
        column_to_rownames("trim_name")
    return(count_with_syn)
}
#! save preprocessed batch 1 count matrix to an rds file
    count_with_syn1 <- load_count_with_syn("./data_output/Read_count/Batch1/rsem.merged.gene_counts.tsv")
    saveRDS(count_with_syn1, "./data_output/Read_count/Batch1/count_with_syn.rds")

#! save preprocessed batch 2 count matrix to an rds file
    # count_matrix <- readr::read_tsv("./data_output/Read_count/Batch2/rsem.merged.gene_counts.tsv")
    # count_matrix[, grepl("id|WT_(A|C|D)", colnames(count_matrix))] %>%
    #     write_tsv("./data_output/Read_count/Batch2/rsem.merged.gene_counts.tsv")
    count_with_syn2 <- load_count_with_syn("./data_output/Read_count/Batch2/rsem.merged.gene_counts.tsv")
    saveRDS(count_with_syn2, "./data_output/Read_count/Batch2/count_with_syn.rds")

#! combine batch 1 and batch 2 count matrix
    count_with_syn1 <- count_with_syn1 %>%
        rownames_to_column("geneid")

    count_with_syn2 <- count_with_syn2 %>%
        rownames_to_column("geneid") 
    colnames(count_with_syn2) <- gsub("_4", "_7", colnames(count_with_syn2))
    colnames(count_with_syn2) <- gsub("_3", "_6", colnames(count_with_syn2))
    colnames(count_with_syn2) <- gsub("_2", "_5", colnames(count_with_syn2))
    colnames(count_with_syn2) <- gsub("_1", "_4", colnames(count_with_syn2))
    colnames(count_with_syn2) <- gsub("G", "", colnames(count_with_syn2))
    count_matrix_all <- count_with_syn1 %>%
        left_join(count_with_syn2, by = "geneid") %>%
        column_to_rownames("geneid")

    dim(count_matrix_all)

dds_study1_and_study2 <- function(count_matrix, filter = TRUE) {
    if(filter){
        #! remove lowly expressed genes, 7 biological replicates per condition
        smallestGroupSize <- 7
        #! default 10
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
        treat_time = factor(treat_time, levels = c("0", "2", "6")),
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
#! generate dds_all
    dds_all <- dds_study1_and_study2(count_matrix_all)
    dds_all <- DESeq(dds_all)
    saveRDS(dds_all, "data_output/dds_all.rds")