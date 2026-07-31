library("EnhancedVolcano")
dds_all <- readRDS("data_output/dds_all.rds")
#! A_2, C_6, D_2, D_6
condit <- "A_2"
condit <- "C_6"
condit <- "D_2"
condit <- "D_6"
#! 2-hour ADO, 6-hour C48/80, 2-hour DNP, 6-hour DNP
condition <- "2-hour ADO"
condition <- "6-hour C48/80"
condition <- "2-hour DNP"
condition <- "6-hour DNP"

res_df <- dds_all %>%
    results(contrast = c("treat_treat_time", condit, "U_0"), alpha = 0.01) %>%
    as.data.frame() %>%
    rownames_to_column("ensembl_gene_id") %>%
    mutate(external_gene_name = mapIds(
        org.Mm.eg.db,
        keys = ensembl_gene_id, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"
    )) %>%
    group_by(external_gene_name) %>%
    reframe(
        log2FoldChange = log2FoldChange[which.min(padj)],
        padj = padj[which.min(padj)]
    ) %>%
    arrange(padj)

res_df_degs <- res_df %>%
    filter(-log10(padj) > 5) %>%
    filter(abs(log2FoldChange) > 1) %>%
    na.omit() %>%
    pull(external_gene_name) %>%
    unique()

dim(res_df)
y_axis_cap <- 20
x_axis_cap <- 8
p_value_at_cap <- 10^(-y_axis_cap) # This will be 10^-20
#! cap the p-value for volcano plot
res_df$padj_for_volcano <- ifelse(
    res_df$padj < p_value_at_cap & !is.na(res_df$padj),
    p_value_at_cap,
    res_df$padj
)
res_df$log2FoldChange_for_volcano <- ifelse(
    res_df$log2FoldChange > x_axis_cap,
    x_axis_cap,
    ifelse(res_df$log2FoldChange < -x_axis_cap, -x_axis_cap, res_df$log2FoldChange)
)
p <- EnhancedVolcano(res_df,
    lab = res_df$external_gene_name,
    # lab = res_df$ensembl_gene_id,
    # optional
    selectLab = res_df_degs,
    pCutoff = 0.01,
    FCcutoff = 1,
    title = paste0(condition, " vs CONTROL"),
    caption = NULL,
    subtitle = NULL,
    ylab = bquote(~ -Log[10] ~ italic(padj)),
    # xlim = c(min(res_df$log2FoldChange, na.rm = TRUE), max(res_df$log2FoldChange, na.rm = TRUE)),
    xlim = c(-x_axis_cap, x_axis_cap),
    ylim = c(0, y_axis_cap),
    y = "padj_for_volcano",
    # yCutoff = 20,
    x = "log2FoldChange_for_volcano",
    # y = "padj",
    # cutoffLineCol = "red",
    cutoffLineType = "blank",
    pointSize = 4,
    labSize = 8.5,
    labFace = "bold",
    captionLabSize = 24,
    titleLabSize = 30,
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
filename <- file.path("data_output", "Figures", paste0("FigS3_volcano_plot_", condit, ".pdf"))
pdf(filename, width = 10, height = 12)
p
dev.off()
