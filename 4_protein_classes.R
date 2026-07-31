library(dplyr)
library(tibble)
library(knitr)
library(kableExtra)

base_path <- "data_output/PantherDB"
#! fig 4c
    int_df <- read.delim(file.path(base_path, "pantherChart_up_proportion.txt"),
            header = FALSE, stringsAsFactors = FALSE,
            sep = "\t"
        ) %>%
        dplyr::select(V2, V3) %>%
        full_join(
            read.table(file.path(base_path, "pantherChart_down_proportion.txt"),
                header = FALSE, stringsAsFactors = FALSE,
                sep = "\t"
            ) %>%
                dplyr::select(V2, V3),
            by = "V2",
            suffix = c("_UP", "_DOWN")
        ) %>%
        filter(V3_UP > 4 | V3_DOWN > 4) %>%
        filter(!grepl("No PANTHER category is assigned", V2)) 

    df_wide <- tibble(
        protein_class = int_df$V2,
        upregulated_count = int_df$V3_UP,
        downregulated_count = int_df$V3_DOWN
    )
    class_order <- df_wide %>%
        arrange(desc(upregulated_count), desc(downregulated_count)) %>%
        mutate(
            dominant_group = factor(ifelse(upregulated_count >= downregulated_count,
                "Upregulated Dominant",
                "Downregulated Dominant"
            ), levels = c("Upregulated Dominant", "Downregulated Dominant"))
        ) %>%
        mutate(up1 = ifelse(upregulated_count >= downregulated_count, upregulated_count, 0)) %>%
        arrange(dominant_group, desc(up1), desc(downregulated_count)) %>%
        pull(protein_class)

    n_with_both <- df_wide %>%
        mutate(
            upregulated_count = replace_na(upregulated_count, 0),
            downregulated_count = replace_na(downregulated_count, 0)
        ) %>%
        filter(upregulated_count > 0 & downregulated_count > 0) %>%
        nrow()

    df_long <- df_wide %>%
        # Convert from wide to long format
        pivot_longer(
            cols = c("upregulated_count", "downregulated_count"),
            names_to = "regulation",
            values_to = "count"
        ) %>%
        mutate(
            count = ifelse(regulation == "downregulated_count", -count, count),
            protein_class = factor(protein_class, levels = rev(class_order)),
            regulation = factor(ifelse(regulation == "upregulated_count", "Upregulated", "Downregulated"), levels = c("Upregulated", "Downregulated"))
        )
    n_total_classes <- n_distinct(df_long$protein_class)        
    p <- ggplot(df_long, aes(x = count, y = protein_class, fill = regulation)) +
        geom_col() +    
        # Add a vertical line at x=0 for clarity
        geom_vline(xintercept = 0, color = "grey20") +
        geom_hline(yintercept = 2.5, color = "grey20", linetype = "dashed") +
        labs(
            # title = "Protein Classes of Annotated ADO-Specific Genes",
            x = "Gene Count",
            y = NULL, 
            fill = NULL
            # fill = "Regulation Status"
        ) +
        scale_x_continuous(labels = function(x) abs(x), limits = c(-25, 25)) +
        scale_fill_manual(values = c("Upregulated" = "#e41a1c", "Downregulated" = "#377eb8"),
            labels = c("Upregulated" = "Upregulated\nADO-Specific Genes", "Downregulated" = "Downregulated\nADO-Specific Genes")
        ) +
        theme_minimal(base_size = 18) +
        theme(
            legend.position = "bottom",
            axis.text.y = element_text(
                color = "black",
                size = 18
            ),
            panel.grid.major.y = element_blank(), 
            panel.grid.minor.x = element_blank(),
            strip.text.y = element_text(size = 18, face = "bold", color = "black", angle = 0),
            axis.text = element_text(color = "black"),
            legend.text = element_text(size = 16),
            legend.title = element_text(size = 18),
            axis.title.x = element_text(size = 18),
            axis.text.x = element_text(size = 18)
        )
    p
    base_path <- "data_output/Figures/"
    ggsave(file.path(base_path, "Fig4c_Protein_Classes.pdf"), plot = p, width = 13, height = 5)

#! Table S2 latex table
base_path <- "data_output/PantherDB"
up_paths <- class_order[1:6]
up_paths[6] <- gsub("/", "_", up_paths[6])
down_paths <- class_order[9:10]
up_path_list <- list()
down_path_list <- list()

for(i in up_paths) {
    up_path_list[[i]] <- read.delim(file.path(base_path, paste0(i, "_up.txt")),
        header = FALSE, stringsAsFactors = FALSE,
        sep = "\t", fill = TRUE
    ) %>%
        mutate(gene_name = unlist(lapply(strsplit(
            V3, ";"
        ), function(x) x[2]))) %>%
        as.data.frame()
}
for (i in down_paths) {
    down_path_list[[i]] <- read.delim(file.path(base_path, paste0(i, "_down.txt")),
        header = FALSE, stringsAsFactors = FALSE,
        sep = "\t", fill = TRUE
    ) %>%
        mutate(gene_name = unlist(lapply(strsplit(
            V3, ";"
        ), function(x) x[2]))) %>%
        as.data.frame()
}
lapply(up_path_list, function(x) {
    x %>%
        group_by(V5) %>%
        summarise(
            Count = n(),
            genes = paste(gene_name, collapse = " ")
        ) %>%
        dplyr::select(-c("Count")) %>%
        rename(
            # 'Protein Classes' = V5,
            # 'Genes' = genes
            V5 = 'Protein Classes',
            genes = 'Genes'
        ) %>%
        as.data.frame()
}) -> up_genes_list

df_group <- do.call(rbind, up_genes_list) %>%
    as_tibble()
    
group_vector <- unlist(lapply(up_genes_list, function(x) nrow(x)))
latex_code <- kable(
  df_group,
  format = "latex",
  longtable = TRUE,
  booktabs = TRUE,
  caption = "Summary of Top 3 Upregulated Genes Dominant Protein Classes",
  label = "tab:gene-summary",
  escape = FALSE,
  col.names = c("Protein Classes", "Associated Genes")
) %>%
  # Use the named vector to create the row groups
  pack_rows(index = group_vector) %>%
  # Set column widths for proper alignment and wrapping
  column_spec(1, width = "8cm") %>%
  column_spec(2, width = "8cm")

lapply(down_path_list, function(x) {
    x %>%
        group_by(V5) %>%
        summarise(
            Count = n(),
            genes = paste(gene_name, collapse = " ")
        ) %>%
        dplyr::select(-c("Count")) %>%
        rename(
            V5 = 'Protein Classes',
            genes = 'Genes'            
        ) %>%
        as.data.frame()
}) -> down_genes_list

df_group <- do.call(rbind, down_genes_list) %>%
    as_tibble()

group_vector <- unlist(lapply(down_genes_list, function(x) nrow(x)))
latex_code <- kable(
  df_group,
  format = "latex",
  longtable = TRUE,
  booktabs = TRUE,
  caption = "Summary of Top 2 Downregulated Genes Dominant Protein Classes",
  label = "tab:gene-summary",
  escape = FALSE,
  col.names = c("Protein Classes", "Associated Genes")
) %>%
  # Use the named vector to create the row groups
  pack_rows(index = group_vector) %>%
  # Set column widths for proper alignment and wrapping
  column_spec(1, width = "8cm") %>%
  column_spec(2, width = "8cm")
latex_code
