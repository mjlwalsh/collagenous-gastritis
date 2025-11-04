source("scripts/CG-00-utils.R")

# read files in ########################

combined_integrated <- readRDS(file = "rda/new_combined_integrated.rds")

# T_integ_filt <- readRDS("rda/new_T_subclustered.rds") # Seurat object created below


# Subclustering T cells based on a priori T cell clusters #############################

# Including cycling as they likely are T cells 
filtered_cells <- subset(combined_integrated, clusters_combined %in% c("CD8", "CD4", "gd T",
                                                                "T (Cycling)"))

DefaultAssay(filtered_cells) <- "RNA"
# A few samples (CD45_h5, CD45_D2, and total_A) have too few cells to integrate properly, 
# so we will merge them together with their most similar sample
# CD45_h2 + total_h2; CD45_D2 + total_D2; total_A + CD45_A

T_table <- table(filtered_cells$sample)

filtered_cells@meta.data$sampleT <- case_when(as.character(filtered_cells$sample) %in% c("CD45_A","total_A") ~ "CD45_At", 
                                              as.character(filtered_cells$sample) %in% c("CD45_h5", "total_h5") ~ "total_h5t",
                                              as.character(filtered_cells$sample) %in% c("CD45_D2", "total_D2") ~ "total_D2t",
                                              TRUE ~ as.character(filtered_cells$sample))


# split by sample (or merged sample)
filtered_cells <- SplitObject(filtered_cells, split.by = "sampleT") 

#Remove TCR/IG genes from variable features
for(i in 1:length(filtered_cells)){
  x <- filtered_cells[[i]]
  x <- NormalizeData(x, verbose = F)
  x <- FindVariableFeatures(x, verbose = F)
  varfeat <- VariableFeatures(x)
  varfeat <- varfeat[!grepl("TR[ABDG][VJ]|IG[HK]", varfeat)]
  VariableFeatures(filtered_cells[[i]]) <- varfeat
  print(paste(unique(filtered_cells[[i]]$sampleT), "done"))
}

# combined variable features
featuresT <- SelectIntegrationFeatures(object.list = filtered_cells)

# integration anchors
anchorsT <- FindIntegrationAnchors(object.list = filtered_cells,
                                   anchor.features = featuresT) 

# integrate & standard workflow
T_integ <- IntegrateData(anchorset = anchorsT)

# standard processing
DefaultAssay(T_integ) <- "integrated"
T_integ <- ScaleData(T_integ)
T_integ <- RunPCA(T_integ, npcs = 30)
ElbowPlot(T_integ, ndims = 30)
T_integ <- RunUMAP(T_integ, reduction = "pca", dims = 1:20)
T_integ <- FindNeighbors(T_integ, reduction = "pca", dims = 1:20)
T_integ <- FindClusters(T_integ, resolution = 0.3)

saveRDS(T_integ, "rda/T_initial.rds")

DimPlot(T_integ, label = T, repel = T) + NoLegend()
DimPlot(T_integ, split.by = "sampleT", ncol = 3) # good integration

rm(anchorsT, filtered_cells) # free up memory

# # # # # # 
# Remove contaminating clusters ################################## 
# # # # # #

# Using a mathematical approach to find contaminating clusters:
# any cluster with above average expression of these contaminating genes
# will be removed
remove <- AverageExpression(T_integ, assays = "RNA", features = c("MUC6", "COL3A1", "PGC"))$RNA %>% 
  t() %>%
  scale() %>%
  as.data.frame() %>% 
  rownames_to_column(var = "seurat_clusters")

#Clusters with average gene expression above the mean are removed
contam <- remove %>% 
  mutate(across(where(is.numeric), .fns = function(x) ifelse(x > 0, 1, 0))) %>% 
  mutate(remove = ifelse(rowSums(across(where(is.numeric))) > 0, TRUE, FALSE)) %>% 
  filter(remove) %>% .$seurat_clusters

contam
# cluster 5, 8, 9 which are mostly non-T cell genes (e.g. fibroblasts) like doublets

T_integ_filt <- subset(T_integ, seurat_clusters %in% contam, invert = TRUE)

# remake UMAP
DefaultAssay(T_integ_filt) <- "integrated"
T_integ_filt <- ScaleData(T_integ_filt, vars.to.regress = "perc_mito") 
T_integ_filt <- RunPCA(T_integ_filt, npcs = 30)
ElbowPlot(T_integ_filt, ndims = 30)
T_integ_filt <- RunUMAP(T_integ_filt, reduction = "pca", dims = 1:20)
T_integ_filt <- FindNeighbors(T_integ_filt, reduction = "pca", dims = 1:20)
T_integ_filt <- FindClusters(T_integ_filt, resolution = 0.31)

DimPlot(T_integ_filt, label = T, repel = T) + NoLegend() #UMAP

saveRDS(T_integ_filt, "rda/new_T_subclustered.rds")

# cluster defining genes and determining cluster identities ################################## 

DefaultAssay(T_integ_filt) <- "RNA"
T_clusters_df <- FindAllMarkers(T_integ_filt, only.pos = T, min.pct = 0.3)

# save as CSV
write.csv(T_clusters_df, "output excel/Tcell_cluster_defining_genes.csv", row.names = F)


# Assign T cell clusters (and add metadata) ===================
# T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
 
# METADATA
# make this a permanent metadata column
T_integ_filt$T_clusters_numbers <- T_integ_filt$integrated_snn_res.0.31
# make sample a factor again
T_integ_filt$sample <- factor(T_integ_filt$sample,
                              levels = levels(combined_integrated$sample))

T_integ_filt$health_status <- factor(T_integ_filt$health_status,
                                     c("Control", "CG"))

# cluster idents
T_cl_idents <- data.frame(T_clusters_numbers = 0:6,
                          T_clusters = c("IFNG+ CD8", "Trm CD8",
                                         "LTB+ CD4", "\u03b3\u03b4",
                                         "Granzyme+ CTL", "CTLA4+ CD4",
                                         "Cycling"))
# levels for factor
lvls_T <- c("Trm CD8", "IFNG+ CD8", "Granzyme+ CTL",
            "LTB+ CD4", "CTLA4+ CD4", "\u03b3\u03b4", "Cycling")

T_cl_idents$T_clusters <- factor(T_cl_idents$T_clusters,
                                 levels = lvls_T)

# Assign clusters to Seurat object
T_integ_filt$T_clusters <- T_cl_idents$T_clusters[T_integ_filt$T_clusters_numbers]

DefaultAssay(T_integ_filt) <- "RNA"
Idents(T_integ_filt) <- "T_clusters"
# re-save
saveRDS(T_integ_filt, "rda/new_T_subclustered.rds")

# T cell percentages =======================================
T_perc_df <- T_integ_filt@meta.data %>% 
  {table(.$sample, .$T_clusters)} %>% 
  prop.table(margin = 1) %>%
  as.data.frame() %>% 
  dplyr::rename("sample" = "Var1", "cluster" = "Var2") %>% 
  mutate(Freq = Freq * 100, 
         CD45 = ifelse(str_detect(sample, "CD45"), "CD45 sort", "Unsorted"),
         sample = str_remove_all(sample, "CD45_|total_"),
         sample = factor(sample, levels = unique(str_remove(levels(T_integ_filt$sample), "CD45_|total_"))),
         health_status = ifelse(str_detect(sample, "h"), "Control", "CG"),
         health_status = factor(health_status, levels = c("Control", "CG")))

# p values for above
Tcell_signif <- T_perc_df %>% 
  group_by(cluster) %>%
  rstatix::wilcox_test(Freq ~ health_status) %>% 
  mutate(padj = p.adjust(p, method = "BH")) %>% 
  rstatix::add_y_position() %>% 
  dplyr::select(cluster, p, padj, y.position) %>% 
  mutate(health_status = "CG")

# change the position of cycling P value label
Tcell_signif$y.position[Tcell_signif$cluster == "Cycling"] <- median(Tcell_signif$y.position)

save(T_perc_df, Tcell_signif,
     file = "rda/Tcell_percentages.RData")


# DEGs =======================================
# DEG for loop across all T cell clusters

# # remove CPG from T cell object

# which clusters have at least 10 cells in them
T_bool <- (table(T_integ_filt$health_status, T_integ_filt$T_clusters) > 10)["CG",]

T_degs_cg_each_cluster <- data.frame()
for (cl in levels(T_integ_filt$T_clusters)[T_bool]){
  degs <- FindMarkers(T_integ_filt, group.by = "health_status",
                      ident.1 = "CG",
                      ident.2 = "Control",
                      subset.ident = cl,
                      assay = "RNA")
  degs$gene <- rownames(degs)
  degs$cluster <- cl
  T_degs_cg_each_cluster <- rbind(T_degs_cg_each_cluster, degs)
}

write.csv(T_degs_cg_each_cluster, "output excel/Tcell_DEGs_eachcluster_ctrl_v_CG.csv", row.names = F)

## DEGs A vs Apost =================
# Steroids changes across T cell clusters  

# patient A vs Apost DEG across each T cell cluster
T_bool_A <- (table(T_integ_filt$sample, T_integ_filt$T_clusters) > 10)[c("CD45_A", "CD45_Apost"),]
T_bool_A <- levels(T_integ_filt$T_clusters)[colSums(T_bool_A) == 2]
PatientA_Tcell_degs_each_cluster <- data.frame()
for (cl in T_bool_A){
  degs <- FindMarkers(T_integ_filt, group.by = "sample",
                      ident.1 = "CD45_Apost",
                      ident.2 = "CD45_A",
                      subset.ident = cl,
                      assay = "RNA")
  degs$gene <- rownames(degs)
  degs$cluster <- cl
  PatientA_Tcell_degs_each_cluster <- rbind(PatientA_Tcell_degs_each_cluster, degs)
}

write.csv(PatientA_Tcell_degs_each_cluster, "output excel/Tcell_steroids_across_clusters.csv")


# PROCEED TO NEXT SCRIPT ("CG-07-CD4_subclustering.R") for CD4 cell subclustering
# 
# 

