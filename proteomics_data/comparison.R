library(readxl)
library(dplyr)

df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")

dim(df_res_A_2_specific_sym)
proteomics <- read_excel("./proteomics_data/mmc5.xls", sheet = 3)
proteomics_human_skin <- read_excel("./proteomics_data/mmc2.xls", sheet = 2) %>%
    as.data.frame() %>%
    dplyr::select(-Surface) %>%
    filter(!is.na(log2FC)) %>%
    arrange(desc(abs(log2FC)))
proteomics_human_fat <- read_excel("./proteomics_data/mmc2.xls", sheet = 4) %>%
    as.data.frame() %>%
    dplyr::select(-Surface) %>%
    filter(!is.na(log2FC)) %>%
    arrange(desc(abs(log2FC)))

proteomics <- as.data.frame(proteomics) %>%
    filter(!is.na(log2FC)) %>%
    dplyr::select(Symbol, log2FC) %>%
    arrange(desc(abs(log2FC))) 

intersect(df_res_A_2_specific_sym$external_gene_name, proteomics$Symbol)

proteomics_human <- as.data.frame(proteomics_human)

proteomics_human
dim(proteomics_human)
#! comparing to Calcium channel expression
#! see calcium_channel_expression.R
intersect(names(mouse_calcium_genes_ensembl_id), proteomics$Symbol)
cat(intersect(names(mouse_calcium_genes_ensembl_id), proteomics$Symbol), sep = ",")
#! comparing to mast cell protease expression
# ! see mast_cell_proteases.R
intersect(mast_cell_protease_sym$symbol, proteomics$Symbol)


library(homologene)
human_genes_skin <- proteomics_human_skin$Symbol
mouse_genes_skin <- homologene::homologene(human_genes_skin, inTax = 9606, outTax = 10090)
intersect(names(mouse_calcium_genes_ensembl_id), mouse_genes_skin$`10090`)
cat(intersect(names(mouse_calcium_genes_ensembl_id), mouse_genes_skin$`10090`), sep = ",")

human_genes_fat <- proteomics_human_fat$Symbol
mouse_genes_fat <- homologene::homologene(human_genes_fat, inTax = 9606, outTax = 10090)
intersect(names(mouse_calcium_genes_ensembl_id), mouse_genes_fat$`10090`)
cat(intersect(names(mouse_calcium_genes_ensembl_id), mouse_genes_fat$`10090`), sep = ",")

