suppressPackageStartupMessages({
  library(tidyverse)
  library(Seurat)
})

droplet_to_seurat <- function(data.dir, FDR = 0.01, project = "Seurat", min.cells = 3, min.features = 0) {
  require(Seurat)
  suppressPackageStartupMessages(require(DropletUtils))
  X_mat <- Read10X(data.dir = data.dir)
  set.seed(1723425)
  emptydrops <- emptyDrops(X_mat)
  filtered_cells <- rownames(emptydrops)[emptydrops$FDR < FDR]
  filtered_cells <- na.omit(filtered_cells)
  filtered_matrix <- X_mat[,filtered_cells]
  Seurat <- CreateSeuratObject(filtered_matrix, project = project,
                               min.cells = min.cells, min.features = min.features)
  
  Seurat$perc_mito <- PercentageFeatureSet(Seurat, pattern = "^MT-")
  # filtering of genes:
  #Seurat <- subset(Seurat, nFeature_RNA >= 500 & perc_mito <= 10)
  Seurat <- subset(Seurat, nCount_RNA >= 500 & nFeature_RNA >= 200)
  
  return(Seurat)
}

#Stacked violin plot fn
MW_stacked_violin <- function(seurat_obj, genes, ident, aspect.ratio = 0.05, 
                              dashed_median = FALSE, colrs = NULL, x.label = 2){
  df <- FetchData(seurat_obj, c(genes, ident))
  
  df <- df %>% reshape2::melt(id.vars = paste0(ident), variable.name = "gene")
  
  colnames(df) <- c("ident", "gene", "value")
  
  if(dashed_median){
    plot <- df %>% 
      ggplot(aes(ident, value)) +
      geom_violin(scale = "width",aes(fill = ident), draw_quantiles = 0.5, lty = 2) +
      geom_violin(scale = "width",fill = "transparent") +
      facet_grid(gene~., scales = "free")
  }
  else{
    plot <- df %>% 
      ggplot(aes(ident, value)) +
      geom_violin(scale = "width",aes(fill = ident)) +
      facet_grid(gene~., scales = "free")
  }
  if(is.null(colrs)){
    plot <- plot 
  }
  else{
    plot <- plot +
      scale_fill_manual(values = colrs, limits = force)
  }
  
  plot <- plot +
    scale_y_continuous(expand = c(0,0), breaks = 3,#expands violin plots so they are flush with axis
                       name = "Expression",
                       minor_breaks = c(0:10000),
                       guide = ggprism::guide_prism_minor()) + #to add minor tick marks
    coord_cartesian(clip = "off") + ##allow label to fit. Paired with plot.margin below
    theme(legend.position = "none",
          panel.spacing=unit(0,'npc'),
          panel.border = element_rect(color = "black", fill = NA),
          strip.background = element_blank(),
          strip.text.y = element_text(face = "italic", size = rel(1.6), angle = 0, hjust = 0),
          panel.background  = element_rect(fill = "NA"),
          axis.text.x = element_text(angle = 45, hjust = 1, size = rel(x.label)),
          axis.text.y = element_text(size = rel(0.8)),
          axis.title.x = element_blank(),
          axis.title.y = element_text(size = rel(1.3)),
          axis.ticks.x = element_blank(),
          plot.margin = margin(t =0.1, r = 0.1, b = 0.1, l = 0.2, "in"),
          legend.key.size = unit(0.5,"line"),
          legend.text = element_text(size = rel(0.75)),
          aspect.ratio = aspect.ratio)
  
  return(plot)
}

# Barplot percentages
MW_stacked_barplot <- function(seurat_obj, X, Y, colrs = NULL, legend_ncol = 1, facet = NA){
  df <- seurat_obj@meta.data
  
  if(!is.na(facet)) {
    df <- df %>% 
      group_by(sample = get(X), cluster = get(Y), facet = get(facet)) %>% 
      summarise(size = length(cluster)) %>% 
      group_by(sample, facet) %>% 
      mutate(total = sum(size), perc = size / total * 100)
  }
  else{
    df <- df %>% 
      group_by(sample = get(X), cluster = get(Y)) %>% 
      summarise(size = length(cluster)) %>% 
      group_by(sample) %>% 
      mutate(total = sum(size), perc = size / total * 100)
  }
  
  plot <- df %>% 
    ggplot(aes(sample, perc, fill = cluster)) +
    geom_col(position = "stack", color = "white", linewidth = 0.2) +
    scale_y_continuous(expand = c(0.0, 0.1)) +
    labs(y = "% of sample", fill = "", x = "")+
    ggpubr::theme_pubr(legend = "right") + 
    guides(fill = guide_legend(ncol = legend_ncol)) + 
    theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
          legend.key.size = unit(12, "points"))
  
  if(is.null(colrs)){
    plot <- plot
  }
  else{
    plot <- plot + scale_fill_manual(values = colrs, limits = force) 
  }
  
  if(!is.na(facet)){
    plot <- plot + facet_grid(~facet, scales = "free", space = "free") +
      theme(strip.background = element_blank())
  }
  else{
    plot <- plot
  }
  return(plot)
}


#Heatmap function
# order is an integer for which column to order the genes by
scHeatmap <- function(seurat_obj, columns, genes, cells = NULL, order = NULL, order.rev = FALSE){
  if(is.null(cells)){
    df <- FetchData(seurat_obj, vars = c(paste0(columns), genes))
  }
  else{
    df <- FetchData(seurat_obj, vars = c(paste0(columns), genes),
                    cells = cells)
  }
  if(is.null(order)){
    plot <- df %>% reframe(across(where(is.numeric), scale), get(columns)) %>% 
      group_by(`get(columns)`) %>% 
      reframe(across(where(is.numeric), mean)) %>% 
      reshape2::melt() %>% 
      ggplot() + 
      geom_tile(aes(x = `get(columns)`, y = variable, fill = value), color = "gray70") +
      scale_fill_gradient2(low = "blue3", high = "red3") +
      theme_minimal() + theme(axis.text.y = element_text(face = "italic"),
                              axis.text.x = element_text(angle = 45, hjust = 1)) +
      coord_fixed(ratio = 0.25) +
      labs(x = "", y = "", fill = "Z-score")
    
  }
  
  else{
    genelevels <- df %>% reframe(across(where(is.numeric), scale), get(columns)) %>% group_by(`get(columns)`) %>% 
      reframe(across(where(is.numeric), mean)) %>% 
      reshape2::melt() %>% group_by(variable) %>% filter(`get(columns)` == `get(columns)`[order]) %>% arrange(desc(value)) %>% 
      .$variable
    
    if(isTRUE(order.rev)){
      genelevels <- rev(genelevels) 
    }
    plot <- df %>% reframe(across(where(is.numeric), scale), get(columns)) %>% group_by(`get(columns)`) %>% 
      reframe(across(where(is.numeric), mean)) %>% 
      reshape2::melt() %>% 
      mutate(variable = factor(variable, levels = genelevels)) %>% 
      ggplot() + 
      geom_tile(aes(x = `get(columns)`, y = variable, fill = value), color = "gray70") +
      scale_fill_gradient2(low = "blue3", high = "red3") +
      theme_minimal() + theme(axis.text.y = element_text(face = "italic"),
                              axis.text.x = element_text(angle = 45, hjust = 1)) +
      coord_fixed(ratio = 0.25) +
      labs(x = "", y = "", fill = "Z-score")
  }
  return(plot)
}

MW_fgsea_barplot <- function(fgsea_df){
  plot <- fgsea_df %>% 
    ggplot(aes(NES, reorder(pathway, NES), fill = ifelse(padj <= 0.05, -log10(padj), NA))) +
    geom_col() + 
    theme_bw() +
    scale_fill_gradientn(colors = RColorBrewer::brewer.pal(3,"YlOrRd"),
                         na.value = "gray85") +
    labs(x = "Normalized Enrichment Score", y = "",
         fill = "-log10(p-adj)") +
    theme(plot.title = element_text(hjust = 0.5),
          plot.subtitle = element_text(hjust = 0.5),
          strip.background = element_blank())
  return(plot)
}


# same as gtools::stars.pval except an additional **** for <0.0001
MW_star_pval <- function (p.value) 
{
  unclass(symnum(p.value, corr = FALSE, na = FALSE,
                 cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 0.1, 1),
                 symbols = c("****", "***", "**", "*", ".", " ")))
}

# Violin plot with significance
MW_violin_signif <- function(seurat_obj, 
                             genes,
                             signif_df,
                             facet.by,
                             gene.levels = NULL,
                             p.star = FALSE){
  
    signif_df_filt <- signif_df %>% 
    filter(gene %in% genes &
             p_val_adj <= 0.05) %>% 
    mutate(cluster = factor(cluster, levels(seurat_obj[[facet.by]][,1])))
  
  plot_df <- FetchData(seurat_obj,
            vars = c(facet.by, "health_status", genes)) %>% 
    reshape2::melt(id.vars = c("health_status", facet.by), variable.name = "gene") %>% 
    mutate(health_status = ifelse(health_status == "Healthy", "H", as.character(health_status)),
           health_status = factor(health_status, c("H", "CG")),
           cluster = factor(get(facet.by), levels(seurat_obj[[facet.by]][,1])))
  
  if(!is.null(gene.levels)){
    signif_df_filt$gene <- factor(signif_df_filt$gene, levels = gene.levels)
    plot_df$gene <- factor(plot_df$gene, levels = gene.levels)
    
  }
  plot <- plot_df %>% 
    ggplot(aes(health_status, value)) +
    geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2, linewidth = 0.4) +
    geom_violin(scale = "width", fill = "transparent", linewidth = 0.4)
  
  if(nrow(signif_df_filt) > 0){
    if(p.star){
      lab_df <- plot_df %>% 
        group_by(cluster, gene) %>% 
        reframe(m = max(value))
      
      signif_df_filt <- left_join(signif_df_filt, lab_df, by = c("gene", "cluster"))
      plot <- plot + 
        geom_text(data = signif_df_filt, aes(x = 2, y = m - 0.25, label = MW_star_pval(p_val_adj))) 
    } else{
      plot <- plot +
        geom_text(data = signif_df_filt, aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                                                            signif(avg_log2FC, 2))), size = 3) 
    }
  }
  plot <- plot +
    facet_grid(gene~cluster, scales = "free_y") +
    labs(y = "Normalized Expression", x = "") +
    annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
    annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
    scale_fill_manual(values = c("CG" = "red3", "Healthy" = "gray75"))+
    scale_y_continuous(expand = c(0, 0 )) +
    ggpubr::theme_pubr(legend = "none") +
    theme(strip.background = element_blank(),
          strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
          strip.clip = "off")
  
  return(plot)
}


# Bar plot with significance
MW_bar_signif <- function(seurat_obj, 
                          genes,
                          signif_df,
                          facet.by,
                          gene.levels = NULL){
  
  signif_df_filt <- signif_df %>% 
    filter(gene %in% genes &
             p_val_adj <= 0.05) %>% 
    mutate(cluster = factor(cluster, levels(seurat_obj[[facet.by]][,1])))
  
  plot_df <- FetchData(seurat_obj,
                       vars = c(facet.by, "health_status", genes)) %>% 
    reshape2::melt(id.vars = c("health_status", facet.by), variable.name = "gene") %>% 
    mutate(health_status = ifelse(health_status == "Healthy", "H", as.character(health_status)),
           health_status = factor(health_status, c("H", "CG")),
           cluster = factor(get(facet.by), levels(seurat_obj[[facet.by]][,1]))) %>% 
    group_by(health_status, cluster, gene) %>% 
    reframe(avg = mean(value))
  
  if(!is.null(gene.levels)){
    signif_df_filt$gene <- factor(signif_df_filt$gene, levels = gene.levels)
    plot_df$gene <- factor(plot_df$gene, levels = gene.levels)
    
  }
  if(nrow(signif_df_filt) > 0){
    signif_df_filt$health_status <- "CG"
    plot_df <- left_join(plot_df, signif_df_filt, by = c("cluster", "gene", "health_status"))
    plot_df$health_status <- factor(plot_df$health_status, c("H", "CG"))
    
    plot <- plot_df %>% 
      ggplot(aes(health_status, avg)) +
      geom_col(aes(fill = health_status)) +
      geom_text(aes(y = avg  + 0.25, label = MW_star_pval(p_val_adj)))
    
  } else{
    plot <- plot_df %>% 
      ggplot(aes(health_status, avg)) +
      geom_col(aes(fill = health_status)) 
    
  }
  plot <- plot +
    facet_grid(gene~cluster) +
    labs(y = "Average Expression", x = "") +
    annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
    annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
    scale_y_continuous(expand = c(0, 0 ), breaks = scales::breaks_pretty(n = 2)) +
    scale_fill_manual(values = c("CG" = "red3", "Healthy" = "gray75")) +
    ggpubr::theme_pubr(legend = "none") +
    theme(strip.background = element_blank(),
          strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0, hjust = 0),
          strip.clip = "off",
          axis.text.x = element_text(size = rel(0.8)))
  
  return(plot)
}



# TCR utilities ---------------------------------------------------------

#filter just makes a less clutered df
read_tcrs <- function(file, prefix, valid_barcodes, filter = T){
  tcr_chain_df <- read.csv(paste0("CG_10x/", file, "/all_contig_annotations.csv"))
  tcr_chain_df$barcode <- paste0(prefix, "_", tcr_chain_df$barcode)
  tcr_chain_df <- tcr_chain_df %>% 
    filter(productive == "true" & high_confidence == "true" &
             barcode %in% valid_barcodes)
  if(filter){
    tcr_chain_df <- tcr_chain_df[,c("barcode", "contig_id", "chain", "v_gene", "j_gene", "c_gene",
                                    "cdr3", "cdr3_nt", "raw_clonotype_id", "raw_consensus_id")]
  }
  else{ tcr_chain_df <- tcr_chain_df}
  
  
  return(tcr_chain_df)
}


aggregate_tcr_chains_by_cell <- function(tcr_chain_df) {
  #remove barcodes with >4 TCR contigs
  invalid_barcodes <- tcr_chain_df$barcode[grep("contig_[5-9]", tcr_chain_df$contig_id)]
  tcr_chain_df <- subset(tcr_chain_df, !barcode %in% invalid_barcodes)
  tcr_cell_df <- data.frame(Cell = unique(tcr_chain_df$barcode))
  tcr_cell_df$Chain1 <- NA
  tcr_cell_df$Chain2 <- NA
  tcr_cell_df$Chain3 <- NA
  tcr_cell_df$Chain4 <- NA
  print("Finding chains...")
  for (i in 1:nrow(tcr_cell_df)) {
    current_cell <- tcr_cell_df$Cell[i]
    current_chain_df <- subset(tcr_chain_df, barcode == current_cell)
    for (j in 1:nrow(current_chain_df)) {
      if (j > 4) {
        print(paste0("Warning! More than 4 chains for ", current_cell))
      }
      full_chain <- paste0(current_chain_df$chain[j], ":", current_chain_df$v_gene[j], "_")
      if (length(current_chain_df$d_gene[j]) > 1) {
        full_chain <- paste0(full_chain, current_chain_df$d_gene[j], "_")
      }
      full_chain <- paste0(full_chain,
                           current_chain_df$j_gene[j], "_", 
                           current_chain_df$c_gene[j], "_", 
                           current_chain_df$cdr3[j])
      tcr_cell_df[i, paste0("Chain", j)] <- full_chain
    }
  }
  
  rownames(tcr_cell_df) <- tcr_cell_df$Cell
  return(tcr_cell_df)
}

annotate_cell_tcr_chains <- function(tcr_cell_df) {
  all_unique_chains <- unique(na.omit(c(tcr_cell_df$Chain1, tcr_cell_df$Chain2, tcr_cell_df$Chain3, tcr_cell_df$Chain4)))
  unique_a_chains <- all_unique_chains[startsWith(all_unique_chains, "TRA")]
  unique_b_chains <- all_unique_chains[startsWith(all_unique_chains, "TRB")]
  chain_ids_a <- paste0("A", 1:length(unique_a_chains))
  chain_ids_b <- paste0("B", 1:length(unique_b_chains))
  names(chain_ids_a) <- unique_a_chains
  names(chain_ids_b) <- unique_b_chains
  all_chain_ids <- c(chain_ids_a, chain_ids_b)
  
  tcr_cell_df$ChainID1 <- all_chain_ids[tcr_cell_df$Chain1]
  tcr_cell_df$ChainID2 <- all_chain_ids[tcr_cell_df$Chain2]
  tcr_cell_df$ChainID3 <- all_chain_ids[tcr_cell_df$Chain3]
  if(all(is.na(all_chain_ids[tcr_cell_df$Chain4]))){
    tcr_cell_df$ChainID4 <- as.factor(NA)
  } else{
    tcr_cell_df$ChainID4 <- all_chain_ids[tcr_cell_df$Chain4]}
  
  tcr_cell_df$ChainSet <- paste0(tcr_cell_df$ChainID1, "-",
                                 ifelse(is.na(tcr_cell_df$ChainID2), "", tcr_cell_df$ChainID2), "-",
                                 ifelse(is.na(tcr_cell_df$ChainID3), "", tcr_cell_df$ChainID3), "-",
                                 ifelse(is.na(tcr_cell_df$ChainID4), "", tcr_cell_df$ChainID4))
  
  tcr_cell_df$ChainSet <- gsub("\\-+$", "", tcr_cell_df$ChainSet)
  
  order_chain_set <- function(chain_set) {
    chains <- unlist(strsplit(chain_set, split = "-", fixed = T))
    sorted_chains <- sort(chains)
    return(paste0(sorted_chains, collapse = "-"))
  }
  
  
  tcr_cell_df$ChainSet <- unlist(lapply(tcr_cell_df$ChainSet, order_chain_set))
  
  return(tcr_cell_df)
}

assign_clonotypes <- function(tcr_cell_df) {
  all_chain_sets <- unique(tcr_cell_df$ChainSet)
  prefix <- paste0(unlist(lapply(strsplit(tcr_cell_df$Cell[1], "_|-"), `[`, c(1,2))), collapse = "_")
  raw_clonotypes_df <- data.frame(OriginalClonotype = paste0(prefix, "_clone", 1:length(all_chain_sets)))
  rownames(raw_clonotypes_df) <- all_chain_sets
  split_chains <- strsplit(rownames(raw_clonotypes_df), split = "-")
  
  max_chain_length <- max(sapply(split_chains, length))
  
  raw_clonotypes_df[, paste0("Chain", 1:max_chain_length)] <- NA
  raw_clonotypes_df[, paste0("Chain", 1:max_chain_length)] <- data.table::transpose(split_chains)
  raw_clonotypes_df$FinalClonotype <- raw_clonotypes_df$OriginalClonotype
  raw_clonotypes_df$ChainCount <- rowSums(!is.na(raw_clonotypes_df[, paste0("Chain", 1:max_chain_length)]))
  raw_clonotypes_df <- raw_clonotypes_df[order(raw_clonotypes_df$ChainCount, decreasing = T),]
  
  all_chains <- unname(unlist(raw_clonotypes_df[, paste0("Chain", 1:max_chain_length)]))
  singleton_chains <- names(table(all_chains))[table(all_chains) == 1]
  
  for(i in 1:max_chain_length){
    raw_clonotypes_df[, paste0("Chain", i, "Singleton")] <- raw_clonotypes_df[, paste0("Chain", i)] %in% singleton_chains
  }
  raw_clonotypes_df$SingletonChainCount <- rowSums(raw_clonotypes_df[, paste0("Chain", 1:max_chain_length, "Singleton")])
  
  nonmatchable_clonotypes_df <- subset(raw_clonotypes_df, SingletonChainCount == ChainCount)
  matchable_clonotypes_df <- subset(raw_clonotypes_df, SingletonChainCount != ChainCount)
  
  print("Assigning clonotypes...")
  for (i in 1:nrow(matchable_clonotypes_df)) {
    chain_set_i <- na.omit(unlist(matchable_clonotypes_df[i, paste0("Chain", 1:max_chain_length)]))
    candidate_size <- matchable_clonotypes_df$ChainCount - matchable_clonotypes_df$SingletonChainCount
    candidate_indices <- which(matchable_clonotypes_df$ChainCount <= candidate_size 
                               & matchable_clonotypes_df$FinalClonotype == matchable_clonotypes_df$OriginalClonotype)
    candidate_indices <- candidate_indices[candidate_indices > i]
    for (j in candidate_indices) {
      chain_set_j <- na.omit(unlist(matchable_clonotypes_df[j, paste0("Chain", 1:max_chain_length)]))
      len_j <- length(chain_set_j)
      common_chain_len <- length(intersect(chain_set_i, chain_set_j))
      if (common_chain_len == len_j) {
        matchable_clonotypes_df$FinalClonotype[j] <- matchable_clonotypes_df$OriginalClonotype[i]
      }
    }
  }
  
  processed_clonotypes_df <- rbind(matchable_clonotypes_df, nonmatchable_clonotypes_df)
  processed_clonotypes_df <- processed_clonotypes_df[, c("FinalClonotype", "ChainCount")]
  
  return(processed_clonotypes_df)
}

summarize_tcr_by_cell <- function(tcr_chain_df) {
  tcr_cell_df <- aggregate_tcr_chains_by_cell(tcr_chain_df)
  tcr_cell_df <- annotate_cell_tcr_chains(tcr_cell_df)
  chain_clonotype_df <- assign_clonotypes(tcr_cell_df)
  tcr_cell_df$Clonotype <- chain_clonotype_df[tcr_cell_df$ChainSet, "FinalClonotype"]
  return(tcr_cell_df)
}

# Pretty specific to CG and patients. Sample needs to be CD45_X format for all
MW_TCR_expansion_UMAP <- function(seurat_obj, facet = F, pt.size = 0.5){
  df <- data.frame(Embeddings(seurat_obj, reduction = "umap")) %>% 
    mutate(CloneFrequency = seurat_obj$CloneFrequency,
           sample = seurat_obj$sample) %>% 
    filter(sample %in% grep("CD45", sample, value = T)) #keep only CD45+ samples
  maxT <- max(df$CloneFrequency, na.rm = T)
  max_UMAP1 <- max(df$UMAP_1)
  min_UMAP1 <- min(df$UMAP_1)
  max_UMAP2 <- max(df$UMAP_2)
  min_UMAP2 <- min(df$UMAP_2)
  if(facet){
    plots <- lapply(c("A", "Apost", LETTERS[2:4], "D2", "E", "F", "G", 
                      paste0("h", 1:6)), function(x){
      df %>%
        filter(sample == paste0("CD45_", x)) %>% #  keep only CD45 samples (double check that all are kept)
        ggplot(aes(UMAP_1, UMAP_2)) +
        geom_point(data = ~subset(., is.na(CloneFrequency) | CloneFrequency == 0), color = "grey90", shape = 16, alpha = 0.95, size = pt.size) +
        geom_point(data = ~subset(., CloneFrequency == 1 & sample == paste0("CD45_", x)), color = "darkseagreen2", shape = 16, alpha = 0.95, size = pt.size) +
        geom_point(data = ~subset(., CloneFrequency > 1 & sample == paste0("CD45_",x)), aes(color = CloneFrequency), shape = 16, alpha = 0.95, size = pt.size) +
        scale_color_gradient(low = "lightsteelblue2", high = "steelblue4", name = "Clonotype\nSize (Cells)",
                             na.value = "black", limits = c(2, maxT)) +
        guides(color = guide_colorbar(ticks.colour = "black", frame.colour = "black")) +
        ggtitle(x) +
        lims(x = c(min_UMAP1, max_UMAP1), y = c(min_UMAP2, max_UMAP2)) +
        ggpubr::theme_pubr(legend = "none") +
        theme(plot.title = element_text(face = "bold", hjust = 0.5),
              axis.text = element_blank(),
              axis.title = element_blank(),
              axis.ticks = element_blank())
    })
    
    plot <- cowplot::plot_grid(plotlist = plots)
  }
  else{
    plot <- df %>% 
      ggplot(aes(UMAP_1, UMAP_2)) +
      geom_point(aes(fill = "1"), color = "black", alpha = 0, size = 0) +
      geom_point(data = ~subset(., is.na(CloneFrequency) | CloneFrequency == 0), color = "grey90", shape = 16, alpha = 0.95, size = pt.size) +
      geom_point(data = ~subset(., CloneFrequency == 1), color = "darkseagreen2", shape = 16, alpha = 0.95, size = pt.size) +
      geom_point(data = ~subset(., CloneFrequency > 1), aes(color = CloneFrequency), shape = 16, alpha = 0.95, size = pt.size) +
      
      scale_color_gradient(low = "lightsteelblue2", high = "steelblue4", name = "Clonotype\nSize (Cells)",
                           na.value = "black", oob = scales::squish, limits = c(2, maxT)) +
      guides(color = guide_colorbar(ticks.colour = "black", frame.colour = "black", order = 1),
             fill = guide_legend(order = 2, override.aes = list(shape = 22, size = 8, color = "black",
                                                                fill = "darkseagreen2", alpha = 1), title = "")) +
      ggpubr::theme_pubr(legend = "right",base_size = 15) +
      theme(plot.title = element_text(hjust = 0.5),
            legend.background = element_blank(),
            legend.spacing = unit(-0.5, "cm"),
            axis.ticks = element_blank(),
            axis.text = element_blank(),
            aspect.ratio = 1)
  }
  return(plot)
}

MW_TCR_unique_bar <- function(tcr_cell_df_final, 
                              filter.cells = NULL, 
                              levels = NULL){
  #tcr_cell_df_final is output of summarize_tcr_by_cell()
  # CG SPECIFIC
  dfTCR <- tcr_cell_df_final %>% 
    group_by(Clonotype) %>% 
    mutate(CloneFrequency = length(Clonotype))
  
  if(is.null(filter.cells)){ 
    expansion <- dfTCR %>% 
      filter(!is.na(Clonotype)) %>% 
      group_by(CloneFrequency > 1, sample) %>% 
      summarise(expanded = length(unique(Clonotype))) %>% 
      mutate(Expanded = ifelse(`CloneFrequency > 1`, "Expanded", "Not"))
  }
  else{
    expansion <- dfTCR %>% 
      filter(Cell %in% filter.cells & 
               !is.na(Clonotype)) %>% 
      group_by(sample, Clonotype) %>% 
      summarise(CloneFrequency = n()) %>% # must "re-do" CloneFrequency for filtered dataframe
      group_by(CloneFrequency > 1, sample) %>%  
      summarise(expanded = length(unique(Clonotype))) %>% 
      mutate(Expanded = ifelse(`CloneFrequency > 1`, "Expanded", "Not"))
  }
  
  # specific to CG
  expansion$sample <- str_remove(expansion$sample, "CD45_")
  expansion$sample <- factor(expansion$sample, 
                             levels = c(c(paste0("h", 1:6),
                                          "A", "Apost", LETTERS[2:4], "D2", "E", "F", "G")))
  
  expansionlabel <- expansion %>% 
    group_by(sample) %>% 
    mutate(sum = sum(expanded),
           perc = round(expanded/sum * 100, 1)) %>% 
    filter(Expanded == "Expanded")
  
  y.lim <- max(expansionlabel$sum, na.rm = T)
  
  if(!is.null(levels)){
    expansion <- expansion %>% 
      mutate(sample = factor(sample, levels = levels))
  }
  
  plot <- expansion %>% 
    ggplot(aes(sample, expanded, fill = Expanded)) +
    geom_col() +
    geom_text(data = expansionlabel, aes(label = paste0(perc,"%"), y = sum), vjust = -0.2) +
    labs(x = "", y = "Unique TCR Clonotypes", fill = "") +
    scale_fill_manual(values = c("steelblue4", "darkseagreen3"), limits = force) +
    theme_bw(base_size = 15) +
    scale_y_continuous(expand = c(0, 0), limits = c(0, y.lim * 1.1)) +
    theme(legend.position = c(0.7, 0.9),
          legend.background  = element_rect(fill = "transparent"),
          plot.title = element_text(hjust = 0.5))
  
  return(plot)
}

# expanded TCRs function ==========================
Shared_expanded_TCRs <- function(ExpandedTCR_df, health, annotation, cell_type_col = "cluster",
                                 clonotype_col = "Clonotype",
                                 number_mat = FALSE){
  shared_df <- subset(ExpandedTCR_df, health_status == health)
  
  sharing_matrix <- matrix(data = 0, ncol = length(table(annotation[,cell_type_col])),
                           nrow = length(table(annotation[,cell_type_col])))
  rownames(sharing_matrix) <- names(table(annotation[,cell_type_col]))
  colnames(sharing_matrix) <- names(table(annotation[,cell_type_col]))
  
  for(i in 1:nrow(sharing_matrix)){
    for(j in 1:ncol(sharing_matrix)){
      if(i == j){
        sharing_matrix[i, j] <- 0
      }
      else{
        i_clonotypes <- subset(shared_df, get(cell_type_col) == rownames(sharing_matrix)[i])[[clonotype_col]] 
        j_clonotypes <- subset(shared_df, get(cell_type_col) == colnames(sharing_matrix)[j])[[clonotype_col]]
        all_shared_clonotypes <- intersect(i_clonotypes, j_clonotypes)
        sharing_matrix[i, j] <- paste(all_shared_clonotypes, collapse = ",")
      }
    }
  }
  if(isFALSE(number_mat)){
    return(sharing_matrix)
  }
  if(number_mat){
    for(i in 1:nrow(sharing_matrix)){
      for(j in 1:ncol(sharing_matrix)){
        if(sharing_matrix[i, j] == 0){
          sharing_matrix[i, j] <- 0
        }
        else{
          sharing_matrix[i, j] <- length(unlist(str_split(sharing_matrix[i, j], ",")))
          sharing_matrix[i, j] <- as.numeric(sharing_matrix[i, j])
        }
        
      }
    }
    num_mat <- matrix(as.numeric(sharing_matrix),
                      ncol = ncol(sharing_matrix))
    rownames(num_mat) <- names(table(annotation[,cell_type_col]))
    colnames(num_mat) <- names(table(annotation[,cell_type_col]))
    return(num_mat)
  }
}


