library(sva)
library(tibble)
library(dplyr)
library(huge)
library(SEMgraph)
library(org.Mm.eg.db)
library(igraph)
library(DESeq2)
library(cowplot)
library(graphite)
loadPathwayData <- function(organism, db, id_type = "ENTREZID", lcc = TRUE, ...) {
    pathways <- pathways(organism, db)
    pathway.list <- list()
    n <- length(pathways)
    for (i in 1:n) {
        
        pw.name <- names(pathways)[[i]]
        message(paste0("Pathway ", i, " of ", n, ": ", pw.name))
        
        # Node ID conversion
        pw <- graphite::convertIdentifiers(pathways[[i]], id_type)
        
        # Conversion pathway -> GraphNEL -> igraph
        G <- igraph::igraph.from.graphNEL(pathwayGraph(pw))
        
        # Removing node name prefix
        V(G)$name <- sub(paste0(id_type, ":"), "", V(G)$name)
        
        # Adding graph to the list
        pathway.list[[i]] <- G
        names(pathway.list)[[i]] <- pw.name
    }
    
    # Generating reference network
    reference <- igraph::graph.union(pathway.list)
    if (lcc) {
        reference <- SEMgraph::properties(reference)[[1]]
    }
    return(list(pathways = pathway.list, network = reference))
}
one_dir_ig <- function(union_ig){
    #! choose nodes that are in the data.npn
    equal_node <- intersect(colnames(data.npn), V(union_ig)$name)
    new_graph_equal_node <- induced_subgraph(union_ig, equal_node)
    #! remove nodes with no edges 
    new_graph_equal_node <- delete_vertices(new_graph_equal_node, which(degree(new_graph_equal_node) == 0))
    #! remove bidirectional edges
    bidirectional_edges <- which(which_mutual(new_graph_equal_node))
    new_graph_equal_node_no_bidirectional_edges <- delete_edges(new_graph_equal_node, bidirectional_edges)
    return(new_graph_equal_node_no_bidirectional_edges)
}
combine_graphs_with_edgeType <- function(graph_list) {
    all_edges <- do.call(rbind, lapply(graph_list, function(g) {            
    edgelist <- igraph::as_data_frame(g, what = "edges")
    return(edgelist)
    }))
    # Create combined graph from merged edge list
    combined_graph <- graph_from_data_frame(all_edges, directed = is_directed(graph_list[[1]]))

    return(combined_graph)
}
#! Steiner tree extraction
# ! the method find a connected subgraph of the input graph such that the additional nodes (called the Steiner or connector nodes)
# ! connecting seed nodes (called the terminal nodes) minimize the sum of the weight of every edge in the subgraph
# ! (i.e., maximizing edge perturbation between disease nodes).
plot_tree <- function(w_graph, seeds){
    w_graph_df <- igraph::as_data_frame(w_graph, what = "both")
    w_graph_df_edges <- w_graph_df$edges %>%
        na.omit()
    w_graph_df$edges <- w_graph_df_edges
    new_w_graph <- graph_from_data_frame(w_graph_df$edges, directed = TRUE, w_graph_df$vertices)
    if(length(intersect(V(new_w_graph)$name, seeds)) < 2){
        # print("Not enough seeds for the Steiner tree extraction.")
        return(NULL) 
    }
    ST <- SEMtree(
        # default is ST
        type = "ST",
        new_w_graph,
        seed = seeds,
        # CAT, CPDAG
        # these two are data-driven and require no graph
        # MST doesn't need seeds
        # seed = NULL,
        data = data.npn,
        # default is NULL, kegg, zsign, pvalue, custom
        eweight = "zsign"
    )
    ag <- properties(ST)[[1]]  
    set.seed(42)
    pert <- SEMrun(ag, data.npn, n_coldata,
        # start works well with fixed weight
        # start = 100,
        fit = 1
    )
    V(pert$graph)$label <- mapIds(org.Mm.eg.db, V(pert$graph)$name,
        column = "SYMBOL",
        keytype = "ENTREZID"
    )
    # par(mfrow = c(2, 1))
    # gplot(pert$graph, cex.main = 2.5, fontsize = 35)
    return(pert)
}
plot_graph <- function(graph, main_titie = "", main_cex = 1.2, cex = 0.8, annotation_text = NULL) {  
    V(graph)$shape <- "ellipse"
    a <- igraph::as_data_frame(graph, what = "vertices")
    a <- ifelse(row.names(a) %in% res_A_2_specific1$entrez, "black", "gray70")
    # E(graph)$width <- E(graph)$width +1
    gplot(graph,
        lwd = 1,
        lty = 1,
        # lty = 5,
        color = a,
        cex.main = main_cex,
        cex = cex,
        w = 100,
        h = 30,
        main = main_titie
    )
}
gplot <- function(graph, l = "dot", main = "", cex.main = 1, font.main = 1,
                  color.txt = "black", fontsize = 16, cex = 0.6,                   
                  shape = "circle", color = "gray70", lty = 1, lwd = 1,
                  w = "auto", h = "auto", psize = 80, ...){
	# Set graphNEL object
	if(is_igraph(graph)){
	 g <- as_graphnel(graph)
	} else {
	 g <- graph
	 graph <- graph_from_graphnel(graph)
	}
	
	vcol <- V(graph)$color
	vshape <- V(graph)$shape
	vsize <- V(graph)$size
	vlab <- V(graph)$label
	ecol <- E(graph)$color
	elwd <- E(graph)$width
	elab <- E(graph)$label
	
	if (length(vcol) > 0) {
		names(vcol) <- V(graph)$name
		vcol <- vcol[graph::nodes(g)]
	}
	if (length(vshape) > 0) {
		names(vshape) <- V(graph)$name
		vshape <- vshape[graph::nodes(g)]
	}
	if (length(vsize) > 0) {
		names(vsize) <- V(graph)$name
		vsize <- 10*vsize[graph::nodes(g)]
	} else {
		vsize <- rep(psize, length = vcount(graph))
		names(vsize) <- V(graph)$name
	}
	if (length(vlab) > 0) {
		names(vlab) <- V(graph)$name
		vlab <- vlab[graph::nodes(g)]
	}
	if (length(color) > 1) {
		names(color) <- V(graph)$name
		color <- color[graph::nodes(g)]
	}
	if (length(ecol) > 0) {
        #! manually changed
        ecol <- ifelse(grepl("royalblue3|red2", E(graph)$color), "black", "gray70")
		names(ecol) <- gsub("\\|", "~", attr(E(graph), "vnames"))
		ecol <- ecol[graph::edgeNames(g, recipEdges = "distinct")]
	}
	if (length(elwd) > 0) {
		names(elwd) <- gsub("\\|", "~", attr(E(graph), "vnames"))
		elwd <- elwd[graph::edgeNames(g, recipEdges = "distinct")]
	}
	if (length(elab) > 0) {
		names(elab) <- gsub("\\|", "~", attr(E(graph), "vnames"))
		elab <- elab[graph::edgeNames(g,recipEdges = "distinct")]
	} else {
		elab <- rep("", ecount(graph))
		names(elab) <- gsub("\\|", "~", attr(E(graph), "vnames"))
	}
    # Create a vector for arrowhead styles based on edge color
    edge_arrowhead <- ifelse(E(graph)$color == "royalblue3", "tee", "vee")
    names(edge_arrowhead) <- gsub("\\|", "~", attr(E(graph), "vnames"))
    edge_arrowhead <- edge_arrowhead[graph::edgeNames(g, recipEdges = "distinct")]
    
    lty <- ifelse(color == "black", lty, 1)
    names(lty) <- V(graph)$name
    lty <- lty[graph::nodes(g)]
    
    if (graph::isDirected(g)) {
        g <- Rgraphviz::layoutGraph(g, layoutType = l,
                                    edgeAttrs = list(label = elab, arrowhead = edge_arrowhead))
    } else {
        g <- Rgraphviz::layoutGraph(g, layoutType = "fdp",
                                    edgeAttrs = list(label = elab))
    }
    if (w == "auto") w <- vsize
    if (h == "auto") h <- vsize

    g<- Rgraphviz::layoutGraph(g, layoutType=l, edgeAttrs=list(label=elab))
    graph::nodeRenderInfo(g)<- list(col = color, fill = vcol, label = vlab,
                                     lwd = lwd, lty = lty,
                                     textCol = color.txt,
                                     fontsize = fontsize, cex = cex,
                                     shape = vshape, width = w, height = h)
    # Set edge render info including the custom arrowheads
    graph::edgeRenderInfo(g) <- list(col = ecol, lty = lty, lwd = elwd, arrowhead = edge_arrowhead)
    graph::graphRenderInfo(g) <- list(main = main, cex.main = cex.main,
                                       font.main = font.main)
    Rgraphviz::renderGraph(g)

	return(invisible(g))
}

#! load database
    # pathwayDatabases()
    # mm_reactome <- loadPathwayData("mmusculus", "reactome", id_type = "ENTREZID", lcc = TRUE)
    # save(mm_reactome, file = "data_output/SEM/mm_reactome.rda")
    load("data_output/SEM/mm_reactome.rda")
#! load data
    normalized_counts <- readRDS("data_output/normalized_counts_A_2_C_6_D_2_D_6.rds")
    normalized_counts_A_2 <- normalized_counts %>%
        as.data.frame() %>%
        dplyr::select(grep("._0|A_2", colnames(.))) %>%
        mutate(ENTREZ = mapIds(org.Mm.eg.db,
            keys = row.names(.),
            column = "ENTREZID", keytype = "ENSEMBL"
        )) %>%
        na.omit() %>%
        group_by(ENTREZ) %>%
        summarise(across(everything(), ~ sum(.x, na.rm = TRUE))) %>%
        column_to_rownames("ENTREZ")
    data.npn <- huge.npn(t(normalized_counts_A_2), npn.func = "shrinkage")
    n_coldata <- rep(c(0, 1), each = length(row.names(data.npn)) / 2)

# edo_reactome_sig <- readRDS("data_output/edo_reactome_sig.rds")
#! build data-driven weighted graph
    union_ig <- combine_graphs_with_edgeType(mm_reactome$pathways)
    reactome_graph <- one_dir_ig(union_ig)
    set.seed(42)
    reactome_w_graph <- weightGraph(reactome_graph, data.npn, group = n_coldata)
    reactome_w_graph_df <- igraph::as_data_frame(reactome_w_graph, what = "both")
    table(reactome_w_graph_df$vertices$zsign)
    table(reactome_w_graph_df$edges$zsign)
#! edo_reactome_paths_df
    edo_reactome_paths_df <- data.frame(Description = NULL, dev = NULL, srmr = NULL, seeds = NULL)
    for (i in names(mm_reactome$pathways)) {
        candids <- V(mm_reactome$pathways[[i]])$name
        seeds <- res_A_2_specific1 %>%
            filter(entrez %in% candids) %>%
            arrange(desc(abs(log2FoldChange))) %>%
            filter(baseMean > 50) %>%
            pull(entrez)
        if(length(seeds) < 3){
            next
        }
        output_text <- capture.output(reactome_pert <- plot_tree(reactome_w_graph, seeds))
        if(length(output_text) < 1){
            next
        }
        output_text <- output_text[grep("srmr", output_text)]
        dev <- as.numeric(strsplit(output_text, " ")[[1]][2])
        srmr <- as.numeric(strsplit(output_text, " ")[[1]][5])
        if(srmr < 0.1 & dev < 3){
            edo_reactome_paths_df <- rbind(edo_reactome_paths_df, data.frame(Description = i, dev = dev, srmr = srmr, seeds = paste(seeds, collapse = "/")))
            print(i)
            print(length(seeds))
            print(output_text)
        }
    }
    # saveRDS(edo_reactome_paths_df, "data_output/SEM/edo_reactome_paths_df.rds")

#! edo_reactome_paths_df plots
    res_A_2_specific <- readRDS("data_output/res_A_2_specific.rds")
    res_A_2_specific1 <- res_A_2_specific %>%
        as.data.frame() %>%
        mutate(entrez = mapIds(org.Mm.eg.db,
            keys = row.names(.),
            column = "ENTREZID", keytype = "ENSEMBL"
        )) %>%
        na.omit() %>%
        group_by(entrez) %>%
        summarise(
            stat = mean(stat, na.rm = TRUE),
            padj = mean(padj, na.rm = TRUE),
            baseMean = mean(baseMean, na.rm = TRUE),
            log2FoldChange = mean(log2FoldChange, na.rm = TRUE)
        )    
    edo_reactome_paths_df <- readRDS("data_output/SEM/edo_reactome_paths_df.rds")
    #! idx 1, 2, 5, 6, 17, 20
    for (idx in c(1, 2, 5, 6, 17, 20)) {
        candids <- V(mm_reactome$pathways[[edo_reactome_paths_df$Description[idx]]])$name
        seeds <- res_A_2_specific1 %>%
                filter(entrez %in% candids) %>%
                arrange(desc(abs(log2FoldChange))) %>%
                filter(baseMean > 50) %>%
                pull(entrez)

        output_text <- capture.output(reactome_pert <- plot_tree(reactome_w_graph, seeds))
        act <- as.numeric(strsplit(grep("activation", output_text, value = TRUE), " ")[[1]][7])
        inh <- as.numeric(strsplit(grep("inhibition", output_text, value = TRUE), " ")[[1]][7])
        pNodeAct <- ifelse(act < 0.05, formatC(act, format = "e", digits = 2), round(act, 2))
        pNodeInh <- ifelse(inh < 0.05, formatC(inh, format = "e", digits = 2), round(inh, 2))
        output_text <- output_text[grep("srmr", output_text)]
        output_text <- gsub(" ", "_", output_text)
        output_text <- gsub("/", "_", output_text)
        output_text <- gsub(":", "", output_text)
        dev_df <- round(as.numeric(strsplit(output_text, "_")[[1]][3]), 2)
        srmr <- round(as.numeric(strsplit(output_text, "_")[[1]][6]), 2)
        #? reactome 1, 5, 6, 17, 20 
        i <- gsub(" ", "_", edo_reactome_paths_df$Description[[idx]])
        i <- gsub("\\(|\\)", "", i)
        print(i)
        print(output_text)
        pdf(paste0("data_output/Figures/SEM/Fig6_reactome_db_", i, output_text, ".pdf"), width = 5, height = 3)
        annotext <- paste0(edo_reactome_paths_df$Description[[idx]], "\n", "pNodeAct = ", pNodeAct, ", pNodeInh = ", pNodeInh, "\n",
        "dev/df = ", dev_df, ", srmr = ", srmr)
        plot_graph(reactome_pert$graph, annotext, main_cex = 1, cex = 0.8)
        dev.off()
    }