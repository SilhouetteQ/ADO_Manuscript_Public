library(DESeq2)
library(dplyr)
library(tibble)
library(ggvenn)
library(sva)
library(ggplot2)
library(ggtext)
library(RColorBrewer)
library(ComplexHeatmap)
library(ggsci)
library(org.Mm.eg.db)
library(ggpattern)

require("biomaRt")
mart <- useMart("ENSEMBL_MART_ENSEMBL")
mart <- useDataset("mmusculus_gene_ensembl", mart)
dds_study1_and_study2 <- function(count_matrix, filter = TRUE) {
    if(filter){
        #! remove lowly expressed genes, 7 biological replicates per condition
        smallestGroupSize <- 7
        #! default 10
        keep <- rowSums(count_matrix >= 10) >= smallestGroupSize
        count_matrix <- count_matrix[keep, ]
    }
    colnames(count_matrix)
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
        dds$forcol <- paste0(dds$treat_time, "_", dds$treatment, "_", dds$batch)
        ddsColl <- collapseReplicates(dds, dds$forcol, renameCols = FALSE)
        dds <- ddsColl
    }
    print(dim(assay(dds)))
    return(dds)
    }

four_col_plot <- function(data, title = "Cytokines and Chemokines", colnum = 2, pvals) {
        custom_colors <- c("grey", pal_jco()(2))
        names(custom_colors) <- c("U", "A", "T")
        label_size <- 18
        comparisons <- list(
            c("U", "A_2"),
            c("U", "C_6"),
            c("U", "D_2"),
            c("U", "D_6")
        )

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
        facet_wrap(~gene_name_ordered, scales = "free_y", ncol = colnum) +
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
            axis.text.y = element_text(
                color = "black",
                size = label_size
            ),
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
            strip.text = element_text(
                color = "black",
                size = label_size + 2, face = "bold"
            )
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
    p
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
                summarize(ymax = max(value, na.rm = TRUE),gene_name_ordered = first(gene_name_ordered)),
            by = "geneid"
        ) %>%
        mutate(y.position = ymax * (1.05 + 0.1 * comp_id))            
}
give_info <- function(melted_df){
            spr <- strsplit(melted_df$variable, "_")
            melted_df$treatment <- sapply(spr, function(x) x[2])
            melted_df$treat_time <- factor(sapply(spr, function(x) x[3]), levels = c("0", "2", "6"))
            melted_df$treatment <- ifelse(melted_df$treat_time == "0", "U", melted_df$treatment)
            # melted_df$treatment <- factor(melted_df$treatment, levels = c("U", "A", "C", "D"))
            melted_df$batch <- sapply(spr, function(x) x[4])
            melted_df$var <- ifelse(melted_df$treatment == "U", "U", paste0(melted_df$treatment, "_", melted_df$treat_time))
            melted_df$var <- factor(melted_df$var, levels = c("U", "A_2", "C_6", "D_2", "D_6"))
            return(melted_df)  
        }


#! figure 2a, 2b (ggvenn plot)
    dds_all <- readRDS("data_output/dds_all.rds")
    sam_list <- c("A_2", "C_6", "D_2", "D_6")
    up_list <- d_list <- list()
    for (target in sam_list) {
        res <- results(dds_all, contrast = c("treat_treat_time", target, "U_0"), alpha = 0.01)
        up_list[[target]] <- res %>%
            as.data.frame() %>%
            filter(log2FoldChange > 0 & padj < 0.01) %>%
            rownames_to_column("geneid") %>%
            pull(geneid) 
            
        d_list[[target]] <- res %>%
            as.data.frame() %>%
            filter(log2FoldChange < 0 & padj < 0.01) %>%
            rownames_to_column("geneid") %>%            
            pull(geneid)
    }
    names(up_list) <- names(d_list) <- c("ADO (2h)", "C48/80 (6h)", "DNP (2h)", "DNP (6h)")
    # p1 <- ggvenn(up_list,
    #     set_name_size = 2, text_size = 2.5,
    #     stroke_size = 0,
    #     stroke_alpha = 0,
    #     set_name_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),
    #     fill_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),
    #     show_percentage = FALSE
    # ) + ggtitle("Upregulated by Agonists") + theme(plot.title = element_text(hjust = 0.5, size = 8))
    # p2 <- ggvenn(d_list, set_name_size = 3, text_size = 3.5,
    #         stroke_size = 0,
    #         stroke_alpha = 0, 
    #         set_name_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),
    #         fill_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),        
    #         show_percentage = FALSE)+ ggtitle("Downregulated by Agonists") + theme(plot.title = element_text(hjust = 0.5, size = 12))
    # filename <- file.path("data_output", "Figures", "Fig2_ggvenn_DEGs_up.png")
    # ggsave(filename, p1, width = 2.8, height = 2, dpi = 600, units = "in", bg = "white")
    # filename <- file.path("data_output", "Figures", "Fig2_ggvenn_DEGs_down.png")
    # ggsave(filename, p2, width = 3.33, height = 3, dpi = 600, units = "in", bg = "white")

    p1 <- ggvenn(up_list, set_name_size = 18, text_size = 20, 
            stroke_size = 0,
            stroke_alpha = 0, 
            set_name_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),
            fill_color = c("#da4c39", "#d3d019",  "#98cbf5", "#0056f5"),        
            show_percentage = FALSE) + ggtitle("Upregulated by Agonists")  + theme(plot.title = element_text(hjust = 0.5, size = 45))
    p2 <- ggvenn(d_list, set_name_size = 18, text_size = 20, 
            stroke_size = 0,
            stroke_alpha = 0, 
            set_name_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),
            fill_color = c("#da4c39", "#d3d019", "#98cbf5", "#0056f5"),        
            show_percentage = FALSE) + ggtitle("Downregulated by Agonists") + theme(plot.title = element_text(hjust = 0.5, size = 45))
    filename <- file.path("data_output", "Figures", "Fig2_ggvenn_DEGs_up.svg")
    ggsave(filename, p1, width = 20, height = 15, device = "svg", dpi = 300, bg = "white")
    filename <- file.path("data_output", "Figures", "Fig2_ggvenn_DEGs_down.svg")
    ggsave(filename, p2, width = 20, height = 15, device = "svg", dpi = 300, bg = "white")

#! obtain res_A_2_specific genes: res_A_2_specific
    choose_ADO_specific <- function(dds, fc, pval) {    
        sam_list <- c("A_2", "C_6", "D_2", "D_6")
        up_list <- d_list <- list()
        for (target in sam_list) {
            res <- results(dds, contrast = c("treat_treat_time", target, "U_0"), alpha = pval)
            up_list[[target]] <- res %>%
                as.data.frame() %>%
                filter(log2FoldChange > 0 & abs(log2FoldChange) > fc & padj < pval) %>%
                rownames_to_column("geneid") %>%
                pull(geneid) 
                
            d_list[[target]] <- res %>%
            as.data.frame() %>%
            filter(log2FoldChange < 0 & abs(log2FoldChange) > fc & padj < pval) %>%
            rownames_to_column("geneid") %>%            
            pull(geneid)
        }
        names(up_list) <- names(d_list) <- c("ADO 2h", "CMP 6h", "DNP 2h", "DNP 6h")
        cads_up <- setdiff(
            up_list$`ADO 2h`,
            c(up_list$`CMP 6h`, up_list$`DNP 2h`, up_list$`DNP 6h`)
        )
        cads_down <- setdiff(
            d_list$`ADO 2h`,
            c(d_list$`CMP 6h`, d_list$`DNP 2h`, d_list$`DNP 6h`)
        )      

        res_A_2_specific_gene <- c(cads_up, cads_down)
        res_A_2 <- results(dds, contrast = c("treat_treat_time", "A_2", "U_0"), alpha = pval)
        res_A_2_specific <- res_A_2[res_A_2_specific_gene, ]
        return(res_A_2_specific)
    }
    #! 393 genes found, this is the default
    res_A_2_specific <- choose_ADO_specific(dds_all, 0, 0.01)
    saveRDS(res_A_2_specific, "data_output/res_A_2_specific.rds")
    
#! annotate ADO-specific genes
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    res_A_2_specific_sym <- mapIds(org.Mm.eg.db, keys = row.names(res_A_2_specific), column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first")
    #! need to use mart
    annotLookup <- getBM(
        mart = mart,
        attributes = c("ensembl_gene_id", "external_gene_name"),
        filter = "ensembl_gene_id",
        values = names(res_A_2_specific_sym)[is.na(res_A_2_specific_sym)],
        uniqueRows = TRUE
    )
    df_res_A_2_specific_sym <- data.frame(
        ensembl_gene_id = names(res_A_2_specific_sym),
        external_gene_name = res_A_2_specific_sym
    ) %>%
        left_join(annotLookup, by = "ensembl_gene_id") %>%
        mutate(external_gene_name = ifelse(is.na(external_gene_name.x), external_gene_name.y, external_gene_name.x)) %>%
        dplyr::select(ensembl_gene_id, external_gene_name) %>%
        na.omit() %>%
        filter(external_gene_name != "")
    saveRDS(df_res_A_2_specific_sym, "data_output/df_res_A_2_specific_sym.rds")
#! figure 2c (heatmap of ADO specific genes)
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    count_matrix_all <- assay(dds_all)
    #! generate dds_combat_all
    batch <- unlist(lapply(strsplit(colnames(count_matrix_all), "_"), function(x) x[4]))
    groups <- gsub("_.$", "", colnames(count_matrix_all))
    count_matrix_combat_all <- ComBat_seq(count_matrix_all %>% as.matrix(), batch = batch, group = groups, full_mod = TRUE)

    dds_combat_all <- dds_study1_and_study2(count_matrix_combat_all, FALSE)
    dds_combat_all <- DESeq(dds_combat_all)    
    rld_combat <- tryCatch(rlog(dds_combat_all), error = function(e) {
        rlog(dds_combat, fitType = "mean")
    })
    res_A_2_specific_geneid <- res_A_2_specific %>%
        as.data.frame() %>%
        arrange(desc(log2FoldChange)) %>%
        rownames_to_column("geneid") %>%
        pull(geneid)
    t_fc <- assay(rld_combat)[res_A_2_specific_geneid[res_A_2_specific_geneid %in% row.names(assay(rld_combat))], ]
    colnames(t_fc) <- gsub("WT_._0", "WT_U_0", colnames(t_fc))
    t_fc <- t_fc[,c(paste0("WT_U_0_", 1:7), 
        paste0("WT_A_2_", 1:7), 
        paste0("WT_C_6_", 1:7), 
        paste0("WT_D_2_", 1:7), 
        paste0("WT_D_6_", c(1:4,6,7)))]
    t_fc <- t(scale(t(t_fc)))
    treat <- c("CONTROL", "ADO (2h)", "C48/80 (6h)", "DNP (2h)", "DNP (6h)")
    Treatment <- factor(rep(treat, c(7, 7, 7, 7, 6)), 
        levels = treat)
    Treatment_colors <- c("grey", "#da4c39", "#d3d019", "#98cbf5", "#0056f5")
    names(Treatment_colors) <- treat
    # batch_name <- c(paste0("Batch1_REP", 1:3), paste0("Batch2_REP", 1:4))
    batch_name <- c(paste0("1.", 1:3), paste0("2.", 1:4))
    Batch <- factor(rep(batch_name, 5),
        levels = batch_name
    )
    #! remove DNP_6h rep study2_2
    Batch <- Batch[-33]
    batch_color <- pal_startrek()(7)
    names(batch_color) <- batch_name
    fontS <- 22
    set.seed(42)
    column_annotation <- HeatmapAnnotation(
        Treatment = Treatment,
        'Biological Replicates' = Batch,
        show_legend = TRUE,
        show_annotation_name = FALSE,
        col = list(
            Treatment = Treatment_colors,
            'Biological Replicates' = batch_color
        ),
        gp = gpar(fontsize = fontS),
        annotation_name_gp = gpar(fontsize = fontS),
        annotation_legend_param = list(
            Treatment = list(
                title_gp = gpar(fontsize = fontS - 4), 
                labels_gp = gpar(fontsize = fontS - 4) 
            ),
        'Biological Replicates' = list( 
            title_gp = gpar(fontsize = fontS - 4),
            labels_gp = gpar(fontsize = fontS - 4)
        )
    )
    )
    p <- Heatmap(t_fc,
        name = "Expression",
        col = colorRampPalette(rev(brewer.pal(n = 7, name = "RdYlBu")))(100),
        cluster_rows = TRUE,
        cluster_columns = FALSE,
        top_annotation = column_annotation,
        column_split = Treatment,
        column_title_gp = gpar(fontsize = fontS),
                split = 2,
        show_column_names = FALSE,
        show_row_names = FALSE,
        show_row_dend = FALSE,
        row_title = NULL,
        heatmap_legend_param = list(
            title_gp = gpar(
                fontsize = fontS - 4
            ),
            labels_gp = gpar(fontsize = fontS - 4), direction = "horizontal"
        ),
        row_names_gp = gpar(fontface = "italic", fontsize = fontS, col = "blue", fontfamily = "Helvetica")
    )    
    filename <- file.path("data_output", "Figures", "Fig2c_heatmap_DEGs.pdf")
    pdf(filename, width = 12, height = 10)
    draw(p,
        heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
        height = unit(18, "cm"),
        merge_legends = TRUE,
        legend_gap = unit(3, "cm")
    )    
    dev.off()    
    # png(filename, width = 30, height = 28, units = "cm", res = 600)
    # draw(p,
    #     heatmap_legend_side = "bottom", annotation_legend_side = "bottom",
    #     height = unit(18, "cm"),
    #     merge_legends = TRUE,
    #     legend_gap = unit(3, "cm")
    # )    
    # dev.off()   

# ! Figure 3a volcano plot
    library("EnhancedVolcano")
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")
    cat(res_A_2_specific_sym$external_gene_name, sep = "\n")
    dds_all <- readRDS("data_output/dds_all.rds")
    res_df <- dds_all %>%
        results(contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        rownames_to_column("ensembl_gene_id") %>%
        filter(ensembl_gene_id %in% rownames(res_A_2_specific)) %>%
        left_join(res_A_2_specific_sym, by = c("ensembl_gene_id" = "ensembl_gene_id")) %>%
        na.omit() %>%
        filter(!grepl(".*Rik$|^Gm.*|AI.*", external_gene_name)) %>%
        arrange(padj)

    res_df_degs <- res_df %>%
        filter(-log10(padj) > 5) %>%
        filter(abs(log2FoldChange) > 1) %>%
        pull(external_gene_name)
    dim(res_df)
    y_axis_cap <- 15
    p_value_at_cap <- 10^(-y_axis_cap) 
    #! cap the p-value for volcano plot
    res_df$padj_for_volcano <- ifelse(
        res_df$padj < p_value_at_cap & !is.na(res_df$padj),
        p_value_at_cap,
        res_df$padj
    )
    p <- EnhancedVolcano(res_df,
        lab = res_df$external_gene_name,
        # lab = res_df$ensembl_gene_id,
        # optional
        selectLab = res_df_degs,
        pCutoff = 0.01,
        FCcutoff = 1,
        title = NULL,
        caption = NULL,
        subtitle = NULL,
        ylab = bquote(~ -Log[10] ~ italic(padj)),
        xlim = c(min(res_df$log2FoldChange, na.rm = TRUE), max(res_df$log2FoldChange, na.rm = TRUE)),
        ylim = c(0, 15),
        y = "padj_for_volcano",
        # yCutoff = 20,
        x = "log2FoldChange",
        # y = "padj",
        # cutoffLineCol = "red",
        cutoffLineType = "blank",
        pointSize = 4,
        labSize = 8.5,
        labFace = "bold",
        captionLabSize = 24,
        axisLabSize = 24,
        boxedLabels = TRUE,
        drawConnectors = TRUE,
        widthConnectors = 1.0,
        colConnectors = "black",
        colAlpha = 1,
        # legendLabels = NULL,
        legendIconSize = 5,
        legendLabSize = 20,
        max.overlaps = 10,
        legendLabels = c('NS',
                 bquote(~'|'~Log[2]~'FC|'~'> 1'),
                 bquote(~italic(p)[adj]~'< 0.01'),
                 bquote(~italic(p)[adj]~'< 0.01 & '~'|'~Log[2]~'FC|'~'> 1'))
    )
    p
    filename <- file.path("data_output", "Figures", "Fig3a_volcano_plot_A_2_specific_v2.pdf")
    pdf(filename, width = 10, height = 12)
    p
    dev.off()

#! figure 3b expression of example genes 
    #! prepare normalized_counts        
        dds_all <- readRDS("data_output/dds_all.rds")
        count_matrix_all <- assay(dds_all)
        #! generate dds_combat_all 
        batch <- unlist(lapply(strsplit(colnames(count_matrix_all), "_"), function(x) x[4]))
        groups <- gsub("_.$", "", colnames(count_matrix_all))
        count_matrix_combat_all <- ComBat_seq(count_matrix_all %>% as.matrix(), batch = batch, group = groups, full_mod = TRUE)

        dds_combat_all <- dds_study1_and_study2(count_matrix_combat_all, FALSE)
        dds_combat_all <- DESeq(dds_combat_all)
        normalized_counts <- counts(dds_combat_all, normalized = TRUE)
        # saveRDS(normalized_counts, "data_output/normalized_counts_A_2_C_6_D_2_D_6.rds")
    dds_all <- readRDS("data_output/dds_all.rds")
    normalized_counts <- readRDS("data_output/normalized_counts_A_2_C_6_D_2_D_6.rds")
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    res_A_2_specific <- res_A_2_specific %>%
        as.data.frame() %>%
        arrange(desc(abs(log2FoldChange))) %>%
        rownames_to_column("geneid") %>%
        filter(baseMean > 100) %>%
        head(4) %>%
        pull(geneid)
    # res_A_2_specific_sym <- mapIds(org.Mm.eg.db, keys = res_A_2_specific, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first") %>%
    #     as.data.frame() %>%
    #     rownames_to_column("geneid")
    res_A_2_specific_sym <- mapIds(org.Mm.eg.db, keys = res_A_2_specific, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first") %>%
        as.data.frame() %>%
        rownames_to_column("geneid")
    colnames(res_A_2_specific_sym)[2] <- "symbol"

    df <- normalized_counts %>%
        as.data.frame() %>%
        rownames_to_column("geneid") %>%
        inner_join(res_A_2_specific_sym, by = c("geneid" = "geneid")) %>%
        reshape2::melt(id.vars = c("geneid", "symbol")) %>%
        mutate(variable = as.character(variable)) %>%
        give_info() %>%
        mutate(fil = ifelse(treatment == "U" | treatment == "A", treatment, "T")) %>%
        mutate(
            geneid =
                factor(geneid, levels = res_A_2_specific)
        ) %>% 
        arrange(geneid) %>%
        mutate(
            gene_name_ordered =
                factor(symbol, levels = unique(symbol))
        )


    pvals <- pvals_function(res_A_2_specific, df)
    p <- four_col_plot(df, title = "Top ADO-induced genes with abundant expression", colnum = 2, pvals = pvals)
    filename <- file.path("data_output", "Figures", "Fig3b_high_FC_DEGs.pdf")
    ggsave(filename, plot = p, width = 9.5, height = 10.5,  dpi = 300)

#! figure 3c expression of mast cell-specific genes
    mcs <- read.table("data_output/Comparing_with_mast_cell_signature_genes/mast_cell_signature.txt")
    df_res_A_2_specific_sym <- readRDS("data_output/df_res_A_2_specific_sym.rds")
    new_interest <- df_res_A_2_specific_sym %>%
        filter(external_gene_name %in% mcs$V1)
    dds_all <- readRDS("data_output/dds_all.rds")
    new_interest_gene <- dds_all %>%
        results(contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.01) %>%
        as.data.frame() %>%
        rownames_to_column("ensembl_gene_id") %>%
        inner_join(new_interest, by = c("ensembl_gene_id" = "ensembl_gene_id")) %>%
        arrange(padj) %>%
        head(4) %>%
        pull(external_gene_name)

    new_interest_gene_sym <- mapIds(org.Mm.eg.db,
        keys = new_interest_gene,
        column = "ENSEMBL", keytype = "SYMBOL", multiVals = "first"
    ) %>%
        as.data.frame() %>%
        rownames_to_column("symbol")
    colnames(new_interest_gene_sym)[2] <- "geneid"
    df <- normalized_counts %>%
        as.data.frame() %>%
        rownames_to_column("geneid") %>%
        inner_join(new_interest_gene_sym, by = c("geneid" = "geneid")) %>%
        reshape2::melt(id.vars = c("geneid", "symbol")) %>%
        mutate(variable = as.character(variable)) %>%
        give_info() %>%
        mutate(fil = ifelse(treatment == "U" | treatment == "A", treatment, "T")) %>%
        mutate(
            gene_name_ordered = 
                factor(symbol, levels = c("Rab27b", "Lxn", "Nckap1", "Ednra"))
        )

    pvals <- pvals_function(new_interest_gene_sym$geneid, df)
        
    p <- four_col_plot(df, title = "ADO-specific genes that are also mast cell-specific", 4, pvals = pvals)
    filename <- file.path("data_output", "Figures", "Fig3c_mast_cell_signature_DEGs.pdf")
    ggsave(filename, plot = p, width = 18, height = 5.5, dpi = 300)
