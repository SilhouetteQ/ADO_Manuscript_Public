library(knitr)
library(dplyr)
library(tibble)
normalized_counts <- readRDS("data_output/normalized_counts_A_2_C_6_D_2_D_6.rds")
mean_count <- normalized_counts %>%
    as.data.frame() %>%
    mutate(control_mean = rowMeans(normalized_counts[, grepl("WT_._0", colnames(normalized_counts))], na.rm = TRUE)) %>%
    mutate(ADO_2h_mean = rowMeans(normalized_counts[, grepl("WT_A_2", colnames(normalized_counts))], na.rm = TRUE)) %>%
    dplyr::select(c("control_mean", "ADO_2h_mean")) %>%
    rownames_to_column("geneid")

df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")
res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds") %>%
    as.data.frame() %>%
    rownames_to_column("geneid") %>%
    left_join(df_res_A_2_specific_sym, by = c("geneid" = "ensembl_gene_id")) %>%
    left_join(mean_count, by = c("geneid" = "geneid"))

df_group <- res_A_2_specific %>%
    dplyr::select(external_gene_name, control_mean, ADO_2h_mean, log2FoldChange, padj) %>%
    na.omit() %>%
    mutate(max_mean = pmax(control_mean, ADO_2h_mean)) %>%
    arrange(desc(max_mean)) %>%
    # arrange(desc(log2FoldChange)) %>%
    filter(abs(log2FoldChange) > 0.58) %>%
    dplyr::select(-max_mean) 
head(df_group, 30)    
# df_group$pvalue <- sprintf("%.2e", df_group$pvalue)
df_group$padj <- sprintf("%.1e", df_group$padj)
kable(df_group[1:100,],
    format = "latex",
    row.names = FALSE,
    booktabs = TRUE,
    digits = c(NA, 1, 1, 1, NA)
)
require("biomaRt")
mart <- useMart("ENSEMBL_MART_ENSEMBL")
mart <- useDataset("mmusculus_gene_ensembl", mart)
annolookup1 <- getBM(
    attributes = c("ensembl_gene_id", "external_gene_name", "gene_biotype"),
    filters = "ensembl_gene_id",
    values = res_A_2_specific$geneid,
    mart = mart
)
table(annolookup1$gene_biotype)
df_group <- res_A_2_specific %>%
    dplyr::select(external_gene_name, control_mean, ADO_2h_mean, log2FoldChange, padj) %>%
    left_join(annolookup1, by = c("external_gene_name" = "external_gene_name")) %>%
    # filter(gene_biotype == "protein_coding")  %>%
    dplyr::select(external_gene_name, control_mean, ADO_2h_mean, log2FoldChange, padj) %>%
    mutate(max_mean = pmax(control_mean, ADO_2h_mean)) %>%
    arrange(desc(max_mean)) %>%
    # arrange(desc(log2FoldChange)) %>%
    # filter(abs(log2FoldChange) > 0.58) %>%
    dplyr::select(-max_mean) 
df_group$padj <- sprintf("%.1e", df_group$padj)
kable(df_group[1:349,],
    format = "latex",
    row.names = FALSE,
    booktabs = TRUE,
    digits = c(NA, 1, 1, 1, NA),
    linesep = ""
)
#! add biotype
pie_data <- table(annolookup1$gene_biotype)
names(pie_data) <- gsub("_", "\n", names(pie_data))
library(ggsci)
colors <-  pal_rickandmorty(alpha=0.4)(length(pie_data))
pie(
    x = pie_data,
    col = colors,
    labels = paste0(names(pie_data), "\n", pie_data, "/", round(pie_data / sum(pie_data), 2) * 100, "%"),
    radius = 0.7,
    angle = 90,
    cex = 1.5
)

annolookup1 %>%
    as.data.frame() %>%
    filter(gene_biotype == "TEC")
