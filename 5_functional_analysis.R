library(clusterProfiler)
library(ggsci)
library(dplyr)
library(ggplot2)
library(DESeq2)
library(tibble)
library(org.Mm.eg.db)
library(ReactomePA)
library(ggvenn)
library(stringr)

res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
dds_all <- readRDS("data_output/dds_all.rds")
dim(assay(dds_all))
res <- results(dds_all, contrast = c("treat_treat_time", "A_2", "U_0"), alpha = 0.01)

set.seed(42)
#! input: sig_gene_up, sig_gene_down
res_A_2_specific %>%
    as.data.frame() %>%
    select(log2FoldChange)
sig_gene_up <- row.names(res_A_2_specific %>%
    as.data.frame() %>%
    filter(log2FoldChange > 0))

sig_gene_down <- row.names(res_A_2_specific %>%
    as.data.frame() %>%
    filter(log2FoldChange < 0))
# ! ego BP
# ! UP ego_up_bp (0 findings)
    ego_up_bp <- enrichGO(sig_gene_up,
        keyType = "ENSEMBL",
        OrgDb = org.Mm.eg.db,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        minGSSize = 10,
        maxGSSize = 2000,
        readable = TRUE,
        universe = row.names(res),
        # universe = row.names(res %>% as.data.frame() %>% filter(log2FoldChange > 0)),
        ont = "BP"
    )
    ego_up_bp@result %>%
        arrange(p.adjust) %>%
        head() 
        filter(p.adjust < 0.5)
        arrange(desc(Count)) 
# ! ego BP
# ! DOWN ego_down_bp (too many to count, signal transduction, development, differentiation, morphogenesis)
    ego_down_bp <- enrichGO(sig_gene_down,
        keyType = "ENSEMBL",
        OrgDb = org.Mm.eg.db,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        readable = TRUE,
        universe = row.names(res),
        # universe = row.names(res %>% as.data.frame() %>% filter(log2FoldChange < 0)),
        ont = "BP",
        maxGSSize = 2000
    )
    a <- ego_down_bp@result %>%
        filter(p.adjust < 0.05) %>%
        filter(!grepl("development", Description)) %>%
        filter(!grepl("differentiation|morphogenesis", Description)) %>%
        head(20)
    intersect(
        a[grepl("signal transduction", a$Description), "geneID"] %>%
            str_split(pattern = "/") %>%
            unlist() %>%
            unique(),
        a[grepl("transcription", a$Description), "geneID"] %>%
            str_split(pattern = "/") %>%
            unlist() %>%
            unique()
    )

# ! ego MF
# ! UP ego_up_mf (lipid binding)
    ego_up_mf <- enrichGO(sig_gene_up,
        keyType = "ENSEMBL",
        OrgDb = org.Mm.eg.db,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        minGSSize = 10,
        maxGSSize = 2000,
        readable = TRUE,
        universe = row.names(res),
        # universe = row.names(res %>% as.data.frame() %>% filter(log2FoldChange > 0)),
        ont = "MF"
    )
    ego_up_mf@result %>%
        filter(p.adjust < 0.1) %>%
        pull(geneID) %>%
        str_split(pattern = "/") %>%
        unlist() %>%
        unique()
# ! ego MF
# ! down ego_down_mf (2 findings, DNA binding)
    ego_down_mf <- enrichGO(sig_gene_down,
        keyType = "ENSEMBL",
        OrgDb = org.Mm.eg.db,
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        minGSSize = 10,
        maxGSSize = 2000,
        readable = TRUE,
        universe = row.names(res),
        # universe = row.names(res %>%
        #     as.data.frame() %>% filter(log2FoldChange < 0)),
        ont = "MF"
    )
    ego_down_mf@result %>%
        filter(p.adjust < 0.1) %>%
        pull(geneID) %>%
        str_split(pattern = "/") %>%
        unlist() %>%
        unique()
    
# ! for others, we need to use ENTREZID
#! res_entrez_up, res_entrez_down, sig_gene_entrez_up, sig_gene_entrez_down
    res_entrez_up <- mapIds(
        org.Mm.eg.db,
        keys = row.names(res %>% as.data.frame() %>% filter(log2FoldChange > 0)),
        column = "ENTREZID", keytype = "ENSEMBL"
    ) %>%
        unlist(use.names = TRUE) %>%
        na.omit()

    sig_gene_entrez_up <- mapIds(
        org.Mm.eg.db,
        keys = sig_gene_up,
        column = "ENTREZID", keytype = "ENSEMBL",
        multiVals = list
    ) %>%
        unlist(use.names = TRUE) %>%
        na.omit()
    res_entrez_down <- mapIds(
        org.Mm.eg.db,
        keys = row.names(res %>% as.data.frame() %>% filter(log2FoldChange < 0)),
        column = "ENTREZID", keytype = "ENSEMBL"
    ) %>%
        unlist(use.names = TRUE) %>%
        na.omit()

    sig_gene_entrez_down <- mapIds(
        org.Mm.eg.db,
        keys = sig_gene_down,
        column = "ENTREZID", keytype = "ENSEMBL",
        multiVals = list
    ) %>%
        unlist(use.names = TRUE) %>%
        na.omit()
    cat(sig_gene_entrez_up, sep = "\n")
#! KEGG 
#! UP edo_kegg_up (1 finding PlD)
    edo_kegg_up <- enrichKEGG(sig_gene_entrez_up,
        organism = "mmu",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        maxGSSize = 500,
        universe = res_entrez
    )
    edo_kegg_up@result %>%
        head(20)
        filter(p.adjust < 0.1) 
#! KEGG
# ! DOWN edo_kegg_down (0 finding)
    edo_kegg_down <- enrichKEGG(sig_gene_entrez_down,
        organism = "mmu",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        maxGSSize = 500,
        universe = res_entrez
    )
    edo_kegg_down@result %>%
        head()
        
#! Reactome
# ! UP edo_reactome_up (7 findings, GPCR and PI)
    edo_reactome_up <- enrichPathway(sig_gene_entrez_up,
        organism = "mouse",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        readable = TRUE,
        universe = res_entrez
    )
    edo_reactome_up@result %>%
        # filter(grepl("Glycolysis", Description))
        head(20) 
        filter(p.adjust < 0.1) 
#! Reactome
# ! DOWN edo_reactome_down (0 finding)
    edo_reactome_down <- enrichPathway(sig_gene_entrez_down,
        organism = "mouse",
        pAdjustMethod = "BH",
        pvalueCutoff = 1,
        readable = TRUE,
        universe = res_entrez
    )
    edo_reactome_down@result %>%
        head()
        filter(p.adjust < 0.1)

#! WP
# ! UP edo_wp_up (0 finding)
    edo_wp_up <- enrichWP(sig_gene_entrez_up,
        organism = "Mus musculus",
        universe = res_entrez,
        pAdjustMethod = "BH",
        pvalueCutoff = 1
    )
    edo_wp_up@result %>%
        head()
        
#! WP
# ! DOWN edo_wp_down (0 finding)
    edo_wp_down <- enrichWP(sig_gene_entrez_down,
        organism = "Mus musculus",
        pvalueCutoff = 1,
        universe = res_entrez,
        pAdjustMethod = "BH"
    )

# save(ego_up_mf, ego_down_mf, edo_kegg_up, edo_reactome_up, file = "data_output/functional_analysis_A2_vs_untreated.RData") 

#! plot generation
    load("data_output/functional_analysis_A2_vs_untreated.RData")
    filter_fun <- function(x) {
        x@result %>%
            filter(pvalue < 3e-03) %>%
            arrange(p.adjust) %>%
            filter(!duplicated(geneID)) %>%
            dplyr::select(Description, p.adjust, pvalue, Count, ID, geneID, GeneRatio)
    }
    df <- rbind(
        filter_fun(ego_up_mf) %>% mutate(Type = "ego_up_mf") %>% 
            filter(Description == "lipid binding"),
        filter_fun(ego_down_mf) %>% mutate(Type = "ego_down_mf") %>% 
            filter(Description %in% c("DNA binding", "transcription regulator activity", "protein serine/threonine kinase activity")),
        filter_fun(edo_kegg_up) %>% mutate(Type = "edo_kegg_up"),
        filter_fun(edo_reactome_up) %>% mutate(Type = "edo_reactome_up")
    ) 
    df <- df %>%
        arrange(pvalue) %>%
        mutate(Description = paste0(Description, " (", ID, ")")) %>%
        filter(ID != "GO:1902936") %>%
        filter(ID != "R-MMU-388396") %>%        
        mutate(geneID = ifelse(Type == "edo_kegg_up", mapIds(
            org.Mm.eg.db,
            #! convert kegg id to gene symbol
            keys = df %>% filter(ID == "mmu04072") %>% pull(geneID) %>%
                str_split(pattern = "/") %>%
                unlist() %>%
                unique(),
            column = "SYMBOL", keytype = "ENTREZID"
        ) %>% paste(collapse = "/"), geneID))

    new_facet_labels <- c("Up" = "Upregulated\nADO-Specific Genes", "Down" = "Downregulated\nADO-Specific Genes")
    p <- df %>%
        mutate(updown = factor(ifelse(Type == "ego_down_mf", "Down", "Up"), levels = c("Up", "Down"))) %>%
        # mutate(qscore = -log(p.adjust, base = 10)) %>%
        mutate(qscore = -log(pvalue, base = 10)) %>%
        # mutate(Description_fixed = reorder(Description_fixed, qscore)) %>%
        mutate(Description = reorder(Description, qscore)) %>%
        ggplot() +
        geom_bar(aes(x = Description, y = qscore, fill = Count),
            stat = "identity",
            width = 0.8
        ) +
        coord_flip(clip = "off") +
        labs(x = NULL, y = "-log10(p value)") +
        # ggtitle("Pathway Enrichment Analysis for ADO-Specific Genes") +
        facet_grid(
            rows = vars(updown),
            scales = "free_y",
            space = "free_y",  
            labeller = labeller(updown = new_facet_labels)
        ) +
        theme_minimal() +
        theme(
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            # panel.border = element_blank(),
            panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5),
            # strip.text = element_text(size = 18, face = "bold", color = "black", angle = 0),
            strip.text.y = element_text(size = 18, face = "bold", color = "black", angle = 0),
            plot.margin = margin(0, 0, 0, 1, "cm"),
            axis.text = element_text(color = "black"),
            axis.title = element_text(color = "black"),
            legend.position = "bottom",
            legend.text = element_text(size = 16),        
            legend.title = element_text(size = 18),
            axis.title.x = element_text(size = 18),
            axis.text.y = element_text(
                color = "black",
                size = 18
            ),
            axis.text.x = element_text(size = 18)
        ) +
        scale_fill_bs5("indigo") +
            guides(fill = guide_colorbar(barwidth = unit(8, "cm")))
    p
    base_path <- "data_output/Figures/"
    ggsave(file.path(base_path, "Fig4c_pathways.pdf"), plot = p, width = 13, height = 5)
