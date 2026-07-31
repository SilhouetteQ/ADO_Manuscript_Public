library(tibble)
library(dplyr)
ori <- read.csv("data_output/hubgenes_top7.csv")
df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")

df_v1 <- read.csv("data_output/hubgenes_top7.csv", header = TRUE) %>%
    full_join(read.csv("data_output/hub_genes_from_stringr_v1.csv") %>%
    dplyr::select(query.term, display.name, stringdb..description), by = c("Name" = "query.term")) %>%
    mutate(display.name = ifelse(display.name == "Atp5d", "Atp5f1d", display.name)) %>%
    mutate(display.name = ifelse(display.name == "Atp5md", "Atp5mk", display.name)) %>%
    dplyr::select(display.name, stringdb..description) %>%
    write.table("data_output/stringdb_annotation.txt",
        row.names = FALSE, quote = FALSE, sep = "\t"
    )
head(df_v1)
