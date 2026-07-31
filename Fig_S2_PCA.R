library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggsci)
library(cowplot)
dds_all <- readRDS("data_output/dds_all.rds")
count_matrix <- readRDS("data_output/count_matrix.rds")

generate_pca_df <- function(count_matrix) {
    pca_data <- prcomp(t(count_matrix))
    pca_df <- as.data.frame(pca_data$x)
    pca_df$batch <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[4]
    }) %>% unlist()

    pca_df$treat_time <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[3]
    }) %>% unlist()
    pca_df$treatment <- lapply(strsplit(colnames(count_matrix), "_"), function(x) {
        x[2]
    }) %>% unlist()
    pca_df$treatment <- factor(ifelse(pca_df$treat_time == "0", "U", as.character(pca_df$treatment)))
    pca_df$treat_treat_time <- paste0(pca_df$treatment, "_", pca_df$treat_time)
    pca_df$batch_text <- ifelse(pca_df$batch %in% c(1, 2, 3), paste0("Study1_", pca_df$batch), paste0("Study2_", as.numeric(pca_df$batch) - 3))
    pca_df$studies <- ifelse(pca_df$batch %in% c(1, 2, 3), "Study1", "Study2")
    pca_results <- list(
        pca_data = pca_data,
        pca_df = pca_df
    )
    return(pca_results)
}
    # PCA plot
rld <- tryCatch(rlog(dds_all), error = function(e) {
    rlog(dds_all, fitType = "mean")
})

count_matrix_all <- assay(dds_all)
#! all samples 
    count_matrix_all_treated <- count_matrix_all
    count_matrix_all_treated <- vst(count_matrix_all_treated)
    count_matrix_all_treated <- limma::removeBatchEffect(count_matrix_all_treated, dds_all$batch)

    pca_results <- generate_pca_df(count_matrix_all_treated)
    pca_results[[2]]$treatment <- factor(pca_results[[2]]$treatment, levels = c("U", "A", "C", "D"))
    default_colors <- c("#da4c39", "#d3d019", "#98cbf5")
    custom_colors <- c("grey", default_colors)
    p_all <- ggplot(pca_results[[2]], aes(
        x = PC1, y = PC2,
        color = treatment, shape =  treat_time
    )) +
        geom_point(size = 5) +
        theme_bw(base_size = 20) +
        labs(
            color = "Treatment",
            shape = "Treat Time",
            x = paste0("PC1 (", round(summary(pca_results[[1]])$importance[2, 1] * 100, 2), "% variance)"),
            y = paste0("PC2 (", round(summary(pca_results[[1]])$importance[2, 2] * 100, 2), "% variance)")
        ) +
        scale_color_manual(values = custom_colors, labels = c("CONTROL", "ADO", "C48/80", "DNP")) +
        scale_shape_manual(values = c(15, 16, 17), labels = c("0 hour", "2 hours", "6 hours"))
    p_all
    filename <- file.path("data_output", "Figures", "FigS2A.png")
    ggsave(filename, plot = p_all, width = 10, height = 8)

#! untreated compound and ADO
    condition <- grepl("A|C", colnames(count_matrix_all))
    count_matrix_all_treated <- count_matrix_all[, condition]
    count_matrix_all_treated <- vst(count_matrix_all_treated)
    count_matrix_all_treated <- limma::removeBatchEffect(count_matrix_all_treated, dds_all$batch[condition])
    pca_results <- generate_pca_df(count_matrix_all_treated)
    pca_results[[2]]$treatment <- factor(pca_results[[2]]$treatment, levels = c("U", "A", "C"))
    custom_colors <- c("grey", default_colors[c(1,2)])
    p_uca <- ggplot(pca_results[[2]], aes(
        x = PC1, y = PC2,
        color = treatment, shape =  treat_time
    )) +
        geom_point(size = 5) +
        theme_bw(base_size = 20) +
        labs(
            color = "Treatment",
            shape = "Treat Time",
            x = paste0("PC1 (", round(summary(pca_results[[1]])$importance[2, 1] * 100, 2), "% variance)"),
            y = paste0("PC2 (", round(summary(pca_results[[1]])$importance[2, 2] * 100, 2), "% variance)")
        ) +
        scale_color_manual(values = custom_colors, labels = c("CONTROL", "ADO", "C48/80")) +
        scale_shape_manual(values = c(15, 16, 17), labels = c("0 hour", "2 hours", "6 hours"))
    p_uca
    filename <- file.path("data_output", "Figures", "FigS2B.png")
    ggsave(filename, plot = p_uca, width = 10, height = 8)

#! untreated DNP
    condition <- grepl("0|D", colnames(count_matrix_all))
    count_matrix_all_treated <- count_matrix_all[, condition]
    count_matrix_all_treated <- vst(count_matrix_all_treated)
    count_matrix_all_treated <- limma::removeBatchEffect(count_matrix_all_treated, dds_all$batch[condition])
    pca_results <- generate_pca_df(count_matrix_all_treated)
    pca_results[[2]]$treatment <- factor(pca_results[[2]]$treatment, levels = c("U", "D"))
    custom_colors <- c("grey", default_colors[3])
    p_dnp_untreated <- ggplot(pca_results[[2]], aes(
        x = PC1, y = PC2,
        color = treatment, shape =  treat_time
    )) +
        geom_point(size = 5) +
        theme_bw(base_size = 20) +
        labs(
            color = "Treatment",
            shape = "Treat Time",
            x = paste0("PC1 (", round(summary(pca_results[[1]])$importance[2, 1] * 100, 2), "% variance)"),
            y = paste0("PC2 (", round(summary(pca_results[[1]])$importance[2, 2] * 100, 2), "% variance)")
        ) +
        scale_color_manual(values = custom_colors, labels = c("CONTROL", "DNP")) +
        scale_shape_manual(values = c(15, 16, 17), labels = c("0 hour", "2 hours", "6 hours"))
    p_dnp_untreated
    filename <- file.path("data_output", "Figures", "FigS2C.png")
    ggsave(filename, plot = p_dnp_untreated, width = 10, height = 8)