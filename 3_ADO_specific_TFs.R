library(cowplot)
library(decoupleR)
library(dplyr)
library(ggvenn)
library(tibble)
library(ggplot2)
library(ggrepel)
library(tidyverse)
library(ggsci)
library(DESeq2)
library("gridExtra")
library(ggplot2)
library(org.Mm.eg.db)
dds_all <- readRDS("data_output/dds_all.rds")
dds_all_ensembl <- mapIds(org.Mm.eg.db,
    keys = rownames(assay(dds_all)),
    column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
)
df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")

net <- get_collectri(organism = "mouse", split_complexes = FALSE)

get_deg_treat <- function(target) {
    res <- results(dds_all, contrast = c("treat_treat_time", target, "U_0"), alpha = 0.01)
    deg <- res %>%
        as.data.frame() %>%
        mutate(symbol = mapIds(org.Mm.eg.db,
            keys = row.names(.),
            column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
        )) %>%
        na.omit() %>%
        group_by(symbol) %>%
        summarise(
            stat = mean(stat, na.rm = TRUE),
            padj = mean(padj, na.rm = TRUE),
            log2FoldChange = mean(log2FoldChange, na.rm = TRUE)
        ) %>%
        remove_rownames() %>%
        column_to_rownames("symbol") %>%
        dplyr::select(stat, padj, log2FoldChange) %>%
        filter(!is.na(stat)) %>%
        as.matrix()
    dim(deg)
    return(deg)
}

single_pl <- function(treat = "A_2", tf = "Nfat5", th = 0.5, score, pval, score1, pval1) {
    deg_tib <- data.frame(get_deg_treat(treat))
    deg_tib$Treatment <- treat
    deg_tib$Gene <- row.names(deg_tib)
    df <- net %>%
        filter(source %in% tf) %>%
        arrange(target) %>%
        mutate(ID = target, color = "3")
    deg1 <- deg_tib %>%
        dplyr::select(stat, padj, log2FoldChange) %>%
        rownames_to_column("target") %>%
        filter(target %in% unique(df$target))
    colnames(deg1)[2:4] <- c("t_value", "p_value", "logfc")
    df1 <- df %>%
        left_join(deg1, by = "target") %>%
        na.omit()

    df1 <- df1 %>%
        mutate(color = if_else(mor > 0 & t_value > 0, "1", color)) %>%
        mutate(color = if_else(mor > 0 & t_value < 0, "2", color)) %>%
        mutate(color = if_else(mor < 0 & t_value > 0, "2", color)) %>%
        mutate(color = if_else(mor < 0 & t_value < 0, "1", color)) %>%
        mutate(padj_for_volcano = ifelse(
            -log10(p_value) < 10 & !is.na(-log10(p_value)),
            -log10(p_value),
            10
        )) %>%
        mutate(padj_for_volcano = ifelse(
            padj_for_volcano > 4, 4, padj_for_volcano
        ))
    si <- 30
    size_in_mm <- 30 / ggplot2::.pt
    label_data <- subset(df1, p_value < 0.01) %>%
        filter(ID %in% df_res_A_2_specific_sym$external_gene_name) %>%
        filter(abs(logfc) > th)

    annotation_text <- paste0("activity score: ", score, " p-value: ", pval, " (ADO-Specific)")
    full_title <- paste(tf, annotation_text, sep = "\n")
    annotation_text1 <- paste0("activity score: ", score1, " p-value: ", pval1, " (All)")
    full_title <- paste(full_title, annotation_text1, sep = "\n")

    plot <- ggplot(df1, aes(x = logfc, y = padj_for_volcano, color = color, size = abs(mor))) +
        geom_point(size = 5) +
        geom_abline(intercept = 1.3, slope = 0, linetype = "dashed", color = "grey") +
        geom_vline(xintercept = -th, linetype = "dashed", color = "grey") +
        geom_vline(xintercept = th, linetype = "dashed", color = "grey") +
        scale_colour_manual(
            name = "Regulation Status", values = c("1" = "red2", "2" = "royalblue"),
            labels = c("Activating", "Deactivating")
        ) +
        # scale_colour_manual(values = c(rev(RColorBrewer::brewer.pal(n = 11, name = "RdBu")[c(2, 10)]), "grey")) +
        geom_label_repel(
            data = label_data,
            aes(label = ID), size = size_in_mm,
            max.overlaps = 20
        ) +
        theme_minimal() +
        theme(
            legend.position = "none",
            # legend.position = "right",
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_blank(),
            # Add back ONLY the x and y axis lines to create the L-shape
            axis.line = element_line(color = "black", linewidth = 1)
        ) +
        ggtitle(full_title) +     
        xlab(bquote(~ Log[2] ~ "fold change")) +
        ylab(bquote(~ -Log[10] ~ italic(padj))) +
        theme(
            text = element_text(size = si),
            axis.text = element_text(size = si), # Adjust axis label size
            legend.text = element_text(size = si), # Adjust legend text size
            plot.title = element_text(hjust = 0.5, size = 36, face = "bold"),
            plot.title.position = "plot"
        )
    plot
    filename <- file.path("data_output", "Figures", "TF_and_targeted_genes", paste0(tf, ".pdf"))
    ggsave(filename, plot = plot, width = 13, height = 8, dpi = 300)
}

#! calculate TF activity for A_2 specific genes    
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    deg <- res_A_2_specific %>%
        as.data.frame() %>%
        mutate(symbol = mapIds(org.Mm.eg.db,
            keys = row.names(.),
            column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
        )) %>%
        na.omit() %>%
        group_by(symbol) %>%
        summarise(
            stat = mean(stat, na.rm = TRUE),
            padj = mean(padj, na.rm = TRUE),
            log2FoldChange = mean(log2FoldChange, na.rm = TRUE)
        ) %>%
        remove_rownames() %>%
        column_to_rownames("symbol") %>%
        dplyr::select(stat, padj, log2FoldChange) %>%
        filter(!is.na(stat)) %>%
        as.matrix()
    contrast_acts <- run_ulm(
                mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                .mor = "mor",
                minsize = 5
            )
    f_contrast_acts <- contrast_acts %>%
        mutate(rnk = NA)
    msk <- f_contrast_acts$score > 0
    f_contrast_acts[msk, "rnk"] <- rank(-f_contrast_acts[msk, "score"])
    f_contrast_acts[!msk, "rnk"] <- rank(-abs(f_contrast_acts[!msk, "score"]))
    tf_ado <- f_contrast_acts %>%
        filter(p_value < 0.05) %>%
        arrange(desc(abs(score))) 

#! obtain overall score
# ! get deg_treat.rds
    dds_all <- readRDS("Combining_Study1_Study2/dds_all.rds")
        treat_tib_list <- list()
    library(huge)
    for (method in c("ulm", "mlm", "vmean", "viper", "consensus", "ora")) {
        treat_tib <- tibble()
        for (candid_column in c("A_2", "C_6", "D_2", "D_6")) {
            set.seed(42)
            res <- results(dds_all, contrast = c("treat_treat_time", candid_column, "U_0"), alpha = 0.01)
            deg <- res %>%
                as.data.frame() %>%
                mutate(symbol = mapIds(org.Mm.eg.db,
                    keys = row.names(.),
                    column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
                )) %>%
                na.omit() %>%
                group_by(symbol) %>%
                summarise(
                    stat = mean(stat, na.rm = TRUE),
                    padj = mean(padj, na.rm = TRUE),
                    log2FoldChange = mean(log2FoldChange, na.rm = TRUE)
                ) %>%
                remove_rownames() %>%
                column_to_rownames("symbol") %>%
                dplyr::select(stat, padj, log2FoldChange) %>%
                filter(!is.na(stat)) %>%
                as.matrix()
            
            if (method == "ulm") {
                contrast_acts <- run_ulm(
                    mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                    .mor = "mor",
                    minsize = 5
                )
            } else if (method == "mlm") {
                contrast_acts <- run_mlm(
                    mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                    .mor = "mor",
                    # .mor = "weight",  
                    minsize = 5
                )
            } else if (method == "viper") {
                contrast_acts <- run_viper(
                    mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                    .mor = "mor", minsize = 5
                )
            } else if (method == "vmean") {
                contrast_acts <- run_wmean(
                    mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                    .mor = "mor", minsize = 5
                )
            } else if (method == "ora") {
                contrast_acts <- run_ora(
                    mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                    minsize = 5
                )
            } else if (method == "wsum") {
            contrast_acts <- run_wsum(
                mat = deg[, "stat", drop = FALSE], net = net, .source = "source", .target = "target",
                .mor = "mor", minsize = 5
            )
            }
            else {
            results <- decouple(
                mat = deg[, "stat", drop = FALSE],
                network = net,
                .source = "source",
                .target = "target",
                minsize = 5,
                statistics = c("mlm", "wsum", "ulm")
                # args = list(
                #     wmean = list(.mor = "mor", .likelihood = "likelihood"),
                #     wsum = list(.mor = "mor"),
                #     ulm = list(.mor = "mor")
                # )
            )
            contrast_acts <- run_consensus(results)
            }
            f_contrast_acts <- contrast_acts %>%
                mutate(rnk = NA)
            msk <- f_contrast_acts$score > 0
            f_contrast_acts[msk, "rnk"] <- rank(-f_contrast_acts[msk, "score"])
            f_contrast_acts[!msk, "rnk"] <- rank(-abs(f_contrast_acts[!msk, "score"]))
            f_contrast_acts$Treatment <- candid_column
            treat_tib <- bind_rows(treat_tib, f_contrast_acts)
        } 
        treat_tib_list[[method]] <- treat_tib
    }
    names(treat_tib_list)
    saveRDS(treat_tib_list, file.path("data_output", "TF_activity", "deg_treat_all.rds"))

    treat_tib_list <- readRDS(file.path("data_output", "TF_activity", "deg_treat_all.rds"))
    tf_all <- treat_tib_list[["ulm"]] %>%
        filter(Treatment == "A_2") %>%
        filter(source %in% c("Ctnnb1", "E2f1")) 

#! plot for specific TFs
    tf <- "Ctnnb1"
    tf_all_and_ado <- rbind(tf_all[which(tf_all$source == tf), -7], tf_ado[which(tf_ado$source == tf), ])
    plot <- single_pl("A_2", tf, th = 0, score = round(tf_all_and_ado$score[2],2), pval = round(tf_all_and_ado$p_value[2],2), 
        score1 = round(tf_all_and_ado$score[1],2), pval1 = round(tf_all_and_ado$p_value[1],2))
    tf <- "E2f1"
    tf_all_and_ado <- rbind(tf_all[which(tf_all$source == tf), -7], tf_ado[which(tf_ado$source == tf), ])
    plot <- single_pl("A_2", tf,  th = 0, score = round(tf_all_and_ado$score[2],2), pval = round(tf_all_and_ado$p_value[2],2), 
        score1 = round(tf_all_and_ado$score[1],2), pval1 = formatC(tf_all_and_ado$p_value[1], format = "e", digits = 2))
