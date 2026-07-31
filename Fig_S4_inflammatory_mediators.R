library(dplyr)
library(tibble)
library(org.Mm.eg.db)
library(ggpattern)
library(forcats)
library(ggsci)
library(ggplot2)
create_plot <- function(candid, candid_sym, text_size){
    if (!(candid %in% row.names(normalized_counts))) {
        print(paste("Gene not found:", candid))
        return(NULL)
    }
    candid_df <- normalized_counts[candid, ]
    candid_df_t <- setNames(data.frame(candid_df), "Counts")
    candid_df_t$variable <- row.names(candid_df_t)
    candid_df_t <- give_info(candid_df_t)
    candid_df_t$fil <- ifelse(candid_df_t$treatment == "U"|
    candid_df_t$treatment == "A", candid_df_t$treatment, "T")

    custom_colors <- c("grey", pal_jco()(2))
    names(custom_colors) <- c("U", "A", "T")
    size_in_mm <- text_size / ggplot2::.pt
    p <- ggplot(candid_df_t, aes(x = var, y = Counts, fill = fil)) +
        geom_bar(stat = "summary", fun = "mean", position = position_dodge()) +
        geom_bar_pattern(
        aes(pattern = var),
        stat = "summary",
        pattern_angle = c(0, 45, 90, -45, -45),
        pattern_density = c(0, 0.1, 0.3, 0.1, 0.3),
        fun = "mean",
        pattern_spacing = 0.03,
        position = position_dodge(width = 0.9),
        pattern_fill = "black"
        ) +
        geom_point(position = position_dodge(0.7), size = 2) +
        geom_errorbar(
        stat = "summary",
        fun.data = mean_se,
        position = position_dodge(0.7),
        width = 0.25
        ) +
        scale_pattern_manual(
        values = c(
            "U" = "none", # Blank for WT
            "A_2" = "stripe", # 45-degree left strip for KO
            "C_6" = "circle", # Dot for other genotypes (adjust as needed)
            "D_2" = "stripe", # 45-degree right strip for a specific condition
            "D_6" = "stripe" # Thicker right strip for another condition
        )
        ) +
        scale_x_discrete(
        name = "Condition",
        labels = c("Ctrl\n(0h)", "ADO\n(2h)", "C48/80\n(6h)", "DNP\n(2h)", "DNP\n(6h)")
        ) +
        scale_fill_manual(values = custom_colors) +
        theme_minimal() +
        # theme_set(theme_bw(base_size = 30)) +
        theme(
        axis.text.y = element_text(color = "black", size = text_size),
        axis.text.x = element_text(face = "bold", color = "black", 
        size = text_size, vjust = 1),
        plot.title = element_text(hjust = 0.5, size = text_size+6, face = "bold"),
        legend.position = "none", axis.title.x = element_blank(),
        ) +
        ggtitle(candid_sym) +
        ylab("DESeq2 Normalized Counts")
        p
} 
df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")
res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds") %>%
    as.data.frame() %>%
    arrange(padj) %>%
    rownames_to_column("geneid") %>%
    pull(geneid)

dds_all <- readRDS("data_output/dds_all.rds")
res <- results(dds_all, contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.01) %>%
    as.data.frame() %>%
    filter(padj < 0.01) %>%
    rownames_to_column("geneid")

# ! load gene lists (selfcurated)
cyt_chem <- read.table("./gene_of_interest/cytokines_and_chemokines.txt",
            header = FALSE, stringsAsFactors = FALSE
        )$V1 

lipid_mediators <- read.table("./gene_of_interest/lipid_mediators.txt",
            header = FALSE, stringsAsFactors = FALSE
        )$V1
cyt_chem_receptor <- read.table("./gene_of_interest/cytokines_and_chemokines_receptors.txt",
            header = FALSE, stringsAsFactors = FALSE
        )$V1
cyt_chem_receptor <- unique(unlist(strsplit(cyt_chem_receptor, "/")))
cyt_chem_receptor <- cyt_chem_receptor[-which(cyt_chem_receptor == "Fzd1-10")]
cyt_chem_receptor <- c(cyt_chem_receptor, paste0("Fzd", 1:10))
lipid_mediators_receptor <- read.table("./gene_of_interest/lipid_mediators_receptors.txt",
            header = FALSE, stringsAsFactors = FALSE
        )$V1
#! identify candidates that are significant
    idt_function <- function(x) {
        ensemb_id <- mapIds(org.Mm.eg.db, keys = x, column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first") %>%
            as.data.frame() %>%
            setNames("ensembl_gene_id") %>%
            rownames_to_column("external_gene_name") %>%
            na.omit() 
        those_that_are_in_res <- ensemb_id %>%
            left_join(res, by = c("ensembl_gene_id" = "geneid")) %>%
            na.omit()
        return(those_that_are_in_res)
    }
    cyt_chem_res <- idt_function(cyt_chem)
    lipid_mediators_res <- idt_function(lipid_mediators)
    cyt_chem_receptor_res <- idt_function(cyt_chem_receptor)
    #! nothing detected for this category
    lipid_mediators_receptor_res <- idt_function(lipid_mediators_receptor)

#! identify candidates that are ADO-specific
    cyt_chem_ado <- df_res_A_2_specific_sym %>%
        filter(external_gene_name %in% cyt_chem)

    lipid_mediators_ado <- df_res_A_2_specific_sym %>%
        filter(external_gene_name %in% lipid_mediators)

    cyt_chem_receptor_ado <- df_res_A_2_specific_sym %>%
        filter(external_gene_name %in% cyt_chem_receptor)
    lipid_mediators_receptor_ado <- df_res_A_2_specific_sym %>%
        filter(external_gene_name %in% lipid_mediators_receptor)
#! create plots
give_info <- function(melted_df){
    spr <- strsplit(melted_df$variable, "_")
    melted_df$genotype <- factor(sapply(spr, function(x) x[1]), levels = c("WT", "KO"))
    melted_df$treatment <- sapply(spr, function(x) x[2])
    melted_df$treat_time <- factor(sapply(spr, function(x) x[3]), levels = c("0", "2", "6"))
    melted_df$treatment <- ifelse(melted_df$treat_time == "0", "U", melted_df$treatment)
    # melted_df$treatment <- factor(melted_df$treatment, levels = c("U", "A", "C", "D"))
    melted_df$batch <- sapply(spr, function(x) x[4])
    melted_df$var <- ifelse(melted_df$treatment == "U", "U", paste0(melted_df$treatment, "_", melted_df$treat_time))
    melted_df$var <- factor(melted_df$var, levels = c("U", "A_2", "C_6", "D_2", "D_6"))
    return(melted_df)  
}
four_col_plot <- function(data, title = "Cytokines and Chemokines", pvals){
    custom_colors <- c("grey", pal_jco()(2))
    names(custom_colors) <- c("U", "A", "T")
    label_size <- 18
    p <- ggplot(data, aes(x = var, y = value, fill = fil)) +
        geom_bar(stat = "summary", fun = "mean", position = position_dodge()) +
        geom_bar_pattern(
            aes(pattern = var, pattern_angle = var, pattern_density = var),
            stat = "summary",
            fun = "mean",
            pattern_spacing = 0.03,
            position = position_dodge(width = 0.9),
            pattern_fill = "black"
        ) +
        facet_wrap(~gene_name_ordered, scales = "free_y", ncol = 4) +
        geom_point(position = position_dodge(0.7), size = 2) +
        geom_errorbar(
            stat = "summary",
            fun.data = mean_se,
            position = position_dodge(0.7),
            width = 0.25
        ) +
        scale_pattern_manual(
            values = c(
                "U" = "none",
                "A_2" = "stripe",
                "C_6" = "circle",
                "D_2" = "stripe",
                "D_6" = "stripe"
            )
        ) +
        # Add these new manual scales for angle and density
        scale_pattern_angle_manual(
            values = c("U" = 0, "A_2" = 45, "C_6" = 90, "D_2" = -45, "D_6" = -45)
        ) +
        scale_pattern_density_manual(
            values = c("U" = 0, "A_2" = 0.1, "C_6" = 0.3, "D_2" = 0.1, "D_6" = 0.3)
        ) +
        scale_x_discrete(
            name = "Condition",
            labels = c("CTRL", "ADO\n(2h)", "C48/80\n(6h)", "DNP\n(2h)", "DNP\n(6h)")
        ) +
        scale_fill_manual(values = custom_colors) +
        ylab("DESeq2 Normalized Counts") +
        theme_minimal() +
        theme(
            axis.text.y = element_text(color = "black", size = label_size),
            axis.text.x = element_text(
                face = "bold", color = "black",
                size = label_size,
                vjust = 1
            ),
            axis.title = element_text(size = label_size),
            plot.title = element_text(
                hjust = 0.5,
                size = label_size + 6,
                face = "bold"
            ),
            legend.position = "none",
            axis.title.x = element_blank(),
            strip.text = element_text(color = "black", size = label_size + 2, face = "bold")
        ) +
        ggtitle(title) +
    geom_segment(
        data = pvals,
        aes(
            x = group1, xend = group2,
            y = y.position, yend = y.position,
            group = paste(group1, group2)
        ),
        inherit.aes = FALSE
    ) +
    geom_text(
        data = pvals,
        aes(
            x = (as.numeric(factor(group1)) + 
                as.numeric(factor(group2))) / 2 + 0.5,
            y = y.position + 0.03 * y.position,
            label = label
        ),
        size = 6,
        inherit.aes = FALSE
    )
}
pvals_function <- function(res_A_2_specific, df){
    a2 <- dds_all %>%
        results(contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        filter(rownames(.) %in% res_A_2_specific) %>%
        dplyr::select(padj) %>%
        rownames_to_column("geneid") %>%
        mutate(group1 = "U", group2 = "A_2")
    c6 <- dds_all %>%
        results(contrast = c("treat_treat_time", "C_6", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        filter(rownames(.) %in% res_A_2_specific) %>%
        dplyr::select(padj) %>%
        rownames_to_column("geneid") %>%
        mutate(group1 = "U", group2 = "C_6")
    d2 <- dds_all %>%
        results(contrast = c("treat_treat_time", "D_2", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        filter(rownames(.) %in% res_A_2_specific) %>%
        dplyr::select(padj) %>%
        rownames_to_column("geneid") %>%
        mutate(group1 = "U", group2 = "D_2") 
    d6 <- dds_all %>%
        results(contrast = c("treat_treat_time", "D_6", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        filter(rownames(.) %in% res_A_2_specific) %>%
        dplyr::select(padj) %>%
        rownames_to_column("geneid") %>%
        mutate(group1 = "U", group2 = "D_6") 
    
    pvals <- rbind(a2, c6, d2, d6)
    pvals$label <- cut(
        pvals$padj,
        breaks = c(-Inf, 0.001, 0.005, 0.01, Inf),
        # breaks = c(-Inf, 0.0001, 0.001, 0.01, Inf),
        labels = c("***", "**", "*", "ns")
    )
    pvals <- pvals %>%
        group_by(geneid) %>%
        arrange(group1, group2) %>%
        mutate(comp_id = row_number()) %>%
        ungroup()    
    pvals <- pvals %>%
        left_join(
            df %>% group_by(geneid) %>%
                summarize(ymax = max(value, na.rm = TRUE), gene_name_ordered = first(gene_name_ordered)),
            by = "geneid"
        ) %>%
        mutate(y.position = ymax * (1.05 + 0.1 * comp_id))
    return(pvals)
}
normalized_counts <- readRDS("data_output/normalized_counts_A_2_C_6_D_2_D_6.rds")

#! plot ADO-specific lipid mediators
lipid_mediators_ado_anno <- lipid_mediators_res %>%
    filter(external_gene_name %in% lipid_mediators_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U"| treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(lipid_mediators_ado_anno)[1] <- "geneid"
pvals <- pvals_function(lipid_mediators_ado_anno$geneid, lipid_mediators_ado_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(lipid_mediators_ado_anno, title = "ADO-specific differentially expressed lipid mediators", pvals = pvals)
p <- p + theme(plot.margin = margin(t = 20, r = 300, b = 20, l = 300, unit = "pt"))
ggsave("data_output/Figures/FigS4A_ADO_Specific_DEGs_Lipid_Mediators.pdf", plot = p, width = 18, height = 5.5, dpi = 300)
#! plot ADO-specific cytokines and chemokines
cyt_chem_ado_anno <- cyt_chem_res %>%
    filter(external_gene_name %in% cyt_chem_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U"| treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(cyt_chem_ado_anno)[1] <- "geneid"
pvals <- pvals_function(cyt_chem_ado_anno$geneid, cyt_chem_ado_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(cyt_chem_ado_anno, title = "ADO-specific differentially expressed cytokines and chemokines", pvals = pvals)
ggsave("data_output/Figures/FigS4B_ADO_Specific_DEGs_Cytokines_Chemokines.pdf", plot = p, width = 18, height = 5.5, dpi = 300)
#! plot ADO-specific inflammatory receptors
cyt_chem_receptor_ado_anno <- cyt_chem_receptor_res %>%
    filter(external_gene_name %in% cyt_chem_receptor_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U" | treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(cyt_chem_receptor_ado_anno)[1] <- "geneid"
pvals <- pvals_function(cyt_chem_receptor_ado_anno$geneid, cyt_chem_receptor_ado_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(cyt_chem_receptor_ado_anno, title = "ADO-specific differentially expressed immune receptors", pvals = pvals)
ggsave("data_output/Figures/FigS4C_ADO_Specific_DEGs_Cytokine_Chemokine_Receptors.pdf", plot = p, width = 18, height = 10.5, dpi = 300)
#! plot significant non-ADO-specific lipid mediators
lipid_mediators_res_anno <- lipid_mediators_res %>%
    filter(!external_gene_name %in% lipid_mediators_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U"| treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(lipid_mediators_res_anno)[1] <- "geneid"
pvals <- pvals_function(lipid_mediators_res_anno$geneid, lipid_mediators_res_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(lipid_mediators_res_anno, title = "Non-ADO-specific differentially expressed lipid mediators", pvals = pvals)
p <- p + theme(plot.margin = margin(t = 20, r = 300, b = 20, l = 300, unit = "pt"))
ggsave("data_output/Figures/FigS4D_Non_ADO_Specific_DEGs_Lipid_Mediators.pdf", plot = p, width = 18, height = 5.5, dpi = 300)
#! plot significant non-ADO-specific cytokines and chemokines
cyt_chem_res_anno <- cyt_chem_res %>%
    filter(!external_gene_name %in% cyt_chem_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U"| treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(cyt_chem_res_anno)[1] <- "geneid"
pvals <- pvals_function(cyt_chem_res_anno$geneid, cyt_chem_res_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(cyt_chem_res_anno, title = "Non-ADO-specific differentially expressed cytokines and chemokines", pvals = pvals)
ggsave("data_output/Figures/FigS4E_Non_ADO_Specific_DEGs_Cytokines_Chemokines.pdf", plot = p, width = 18, height = 15.5, dpi = 300)
#! plot significant non-ADO-specific inflammatory receptors
cyt_chem_receptor_res_anno <- cyt_chem_receptor_res %>%
    filter(!external_gene_name %in% cyt_chem_receptor_ado$external_gene_name) %>%
    arrange(desc(log2FoldChange)) %>%
    dplyr::select(ensembl_gene_id, external_gene_name, log2FoldChange, padj) %>%
    inner_join(normalized_counts %>% as.data.frame() %>% rownames_to_column("ensembl_gene_id"), by = "ensembl_gene_id") %>%
    reshape2::melt(id.vars = c("ensembl_gene_id", "external_gene_name", "log2FoldChange", "padj")) %>%
    mutate(variable = as.character(variable)) %>%
    give_info() %>%
    mutate(fil = ifelse(treatment == "U"| treatment == "A", treatment, "T")) %>%
    mutate(
        gene_name_ordered = fct_reorder(external_gene_name, log2FoldChange, .desc = TRUE)
    )
colnames(cyt_chem_receptor_res_anno)[1] <- "geneid"
pvals <- pvals_function(cyt_chem_receptor_res_anno$geneid, cyt_chem_receptor_res_anno) %>%
    mutate(label = ifelse(is.na(padj), "ns", as.character(label))) %>%
    mutate(padj = ifelse(is.na(padj), 1, padj)) %>%
    na.omit()
p <- four_col_plot(cyt_chem_receptor_res_anno, title = "Non-ADO-specific differentially expressed immune receptors", pvals = pvals)
ggsave("data_output/Figures/FigS4F_Non_ADO_Specific_DEGs_Cytokine_Chemokine_Receptors.pdf", plot = p, width = 18, height = 20.5, dpi = 300)