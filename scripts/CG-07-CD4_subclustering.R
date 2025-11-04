source("scripts/CG-00-utils.R")

# read files in ########################

T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
DefaultAssay(T_integ_filt) <- "RNA"

CD4 <- readRDS("rda/new_CD4_subclustering.rds") # object created below

# Subset based on CD4 T cell clusters  #################
# from T cell subclustering (4-CG-T-cell_subclustering.R), and other cells expressing CD4, but not CD8A
CD4 <- subset(T_integ_filt, T_clusters %in% c("LTB+ CD4", 
                                               "CTLA4+ CD4") & CD8A == 0 | CD4 >= 1 & CD8A == 0 & CD8B == 0)

CD4 <- NormalizeData(CD4)

# find variable features for CD4 using RNA
CD4 <- FindVariableFeatures(CD4, nfeatures  = 3000, assay = "RNA") 
cd4_rna_varfeat <- VariableFeatures(CD4, assay = "RNA")

DefaultAssay(CD4) <- "integrated"

# get integrated variable features
cd4_int_varfeat <- VariableFeatures(CD4, assay = "integrated") 

# what are in common b/n integrated and rna variable features
cd4_varfeat <- intersect(cd4_int_varfeat, cd4_rna_varfeat) 

CD4 <- ScaleData(CD4, features = cd4_varfeat, vars.to.regress = "perc_mito")

CD4 <- RunPCA(CD4, features = cd4_varfeat)
ElbowPlot(CD4)

CD4 <- RunUMAP(CD4, dims = 1:15)
CD4 <- FindNeighbors(CD4, dims = 1:15)
CD4 <- FindClusters(CD4, resolution = 1) # high resolution to find more clusters

saveRDS(CD4, file = "rda/new_CD4_subclustering.rds")

# Find markers, identify clusters ==============================
DefaultAssay(CD4) <- "RNA"
CD4_clusters_df <- FindAllMarkers(CD4, only.pos = T, assay = "RNA")

write.csv(CD4_clusters_df, file = "output excel/CD4_cluster_defining_genes.csv")

# # Assign CD4 clusters =============================================
CD4$CD4_cluster_nums <- CD4$integrated_snn_res.1


CD4_cl_idents <- data.frame(CD4_cluster_nums = 0:9,
                            CD4_clusters = factor(c("CD4 Tem", "Naive CD4", "Cytotoxic CD4",
                                                    "Th17/Tem", "Treg",
                                                    "Th1", "Activated Treg",
                                                    "Naive CD4", "Th2",
                                                    "Cycling CD4"),
                                                  levels = c("Naive CD4", "CD4 Tem",
                                                             "Th17/Tem",
                                                             "Cytotoxic CD4", "Th1", "Th2",
                                                             "Treg", "Activated Treg", "Cycling CD4")))

CD4$CD4_clusters <- CD4_cl_idents$CD4_clusters[CD4$CD4_cluster_nums]

Idents(CD4) <- "CD4_clusters"
saveRDS(CD4, file = "rda/new_CD4_subclustering.rds")


# CD4 Percentages ===============================================


# filter out samples with fewer than 20 cells (total_A, CD45_h5)
cd4_filt <- names(which(table(CD4$sample) < 20))

# Barplot with significance
CD4_perc_df <- CD4@meta.data %>% 
  {table(.$sample, .$CD4_clusters)} %>% 
  prop.table(margin = 1) %>%
  as.data.frame() %>% 
  rename("sample" = "Var1", "cluster" = "Var2") %>% 
  filter(!sample %in% cd4_filt) %>%  # FILTER out sample with < 20 cells
  mutate(Freq = Freq * 100, 
         CD45 = ifelse(str_detect(sample, "CD45"), "CD45 sort", "Unsorted"),
         sample = str_remove_all(sample, "CD45_|total_"),
         sample = factor(sample, levels = unique(str_remove(levels(CD4$sample), "CD45_|total_"))),
         health_status = ifelse(str_detect(sample, "h"), "Control", "CG"),
         health_status = factor(health_status, levels = c("Control", "CG")))

CD4_signif <- CD4_perc_df %>% 
  group_by(cluster) %>%
  rstatix::wilcox_test(Freq ~ health_status) %>% 
  mutate(padj = p.adjust(p, method = "BH")) %>% 
  rstatix::add_y_position() %>% 
  dplyr::select(cluster, p, padj, y.position) %>% 
  mutate(health_status = "CG")


# SAVE 
save(CD4_perc_df,
     CD4_signif, file = "rda/CD4_percentages.RData")

# DEGS ==================================================

# which clusters have at least 10 cells in them
cd4_filt_cl <- table(CD4$health_status, CD4$CD4_clusters) %>% 
  as.data.frame() %>% 
  filter(Freq < 10) %>% 
  .$Var2

cd4_cl <- setdiff(levels(CD4$CD4_clusters), cd4_filt_cl)

CD4_degs_cg_each_cluster <- data.frame()
for (cl in cd4_cl){
  degs <- FindMarkers(CD4, group.by = "health_status",
                      ident.1 = "CG",
                      ident.2 = "Control",
                      subset.ident = cl,
                      assay = "RNA")
  degs$gene <- rownames(degs)
  degs$cluster <- cl
  CD4_degs_cg_each_cluster <- rbind(CD4_degs_cg_each_cluster, degs)
}

write.csv(CD4_degs_cg_each_cluster, "output excel/CD4_DEGs_eachcluster_ctrl_v_CG.csv", row.names = F)

# PROCEED TO NEXT SCRIPT ("CG-08-TCRseq.R") for T cell Clonotype analysis
# 
# 

