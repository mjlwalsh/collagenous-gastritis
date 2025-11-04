source("scripts/CG-00-utils.R")
library(fgsea)

# read files in ########################

combined_integrated <- readRDS(file = "rda/new_combined_integrated.rds")


# Assigning clusters ==================================================================

cluster_calls <- data.frame(seurat_clusters = 0:36,
                            clusters_detailed = c("CD8 1 (ANXA1+)", "CD4 1", "CD8 2 (GZMK+)",
                                                  "Endothelium 1 (CA4+)", "CD8 3 (MALAT1+)", "Fibroblast", "gd T",
                                                  "IgA+ Plasma 1 (JUN+)", "CD4 2 (CTLA4+)", "Mucus (MUC6+)",
                                                  "Foveolar 1", "Mast", "Chief 1 (MT1G+)", "CD8 4 (TIGIT+)",
                                                  "Chief 2 (ACTB+)", "T (Cycling)", "B", "Macrophage", 
                                                  "Parietal", "NK", "P/D1", "ECL", "Mucosal Glia",
                                                  "Doublets 1", "Foveolar (Cycling)", "Smooth muscle",
                                                  "IgA+ Plasma 2", "Foveolar 2 (CA2+)", "Endothelium 2 (SELP+)",
                                                  "Endothelium 3 (CRIP1+)", "Tuft", "Neutrophil", "Schwann", 
                                                  "Doublets 2", "Doublets 3", 
                                                  "Doublets 4", "Doublets 5"),
                            clusters_combined = c("CD8", "CD4", "CD8", "Endothelium", "CD8", 
                                                  "Fibroblast", "gd T", "IgA+ Plasma", "CD4",
                                                  "Mucus (MUC6+)", "Foveolar", "Mast", "Chief", 
                                                  "CD8", "Chief", "T (Cycling)", "B", "Macrophage",
                                                  "Parietal", "NK", "P/D1", "ECL", "Mucosal Glia", "Doublets",
                                                  "Foveolar (Cycling)", "Smooth muscle", "IgA+ Plasma", 
                                                  "Foveolar", "Endothelium", "Endothelium", 
                                                  "Tuft", "Neutrophil", "Schwann", rep("Doublets", 4)))

# Assign levels to make factors
lvls_detailed <- c("CD8 1 (ANXA1+)", "CD8 2 (GZMK+)", "CD8 3 (MALAT1+)", "CD8 4 (TIGIT+)",
                  "CD4 1", "CD4 2 (CTLA4+)", "gd T", "T (Cycling)", 
                  "IgA+ Plasma 1 (JUN+)",  "IgA+ Plasma 2", "B", "NK",
                  "Mast",   "Macrophage",  "Neutrophil",
                  "Chief 1 (MT1G+)", "Chief 2 (ACTB+)", "Foveolar 1", "Foveolar 2 (CA2+)", "Foveolar (Cycling)", "Mucus (MUC6+)",  
                  "Parietal", "P/D1", "ECL", "Tuft",
                  "Endothelium 1 (CA4+)", "Endothelium 2 (SELP+)", "Endothelium 3 (CRIP1+)",
                  "Fibroblast", "Smooth muscle",
                  "Mucosal Glia", "Schwann",
                  "Doublets 1","Doublets 2", "Doublets 3","Doublets 4", "Doublets 5")

lvls_combined <- c("CD8",  "CD4", "gd T", "T (Cycling)",
                   "IgA+ Plasma", "B", "NK",
                   "Mast", "Macrophage",  "Neutrophil",
                   "Chief", "Foveolar", "Foveolar (Cycling)", "Mucus (MUC6+)",  "Parietal",
                   "P/D1", "ECL", "Tuft",
                   "Endothelium","Fibroblast", "Smooth muscle",
                   "Mucosal Glia", "Schwann",
                      "Doublets")

cluster_calls$clusters_detailed <- factor(cluster_calls$clusters_detailed, levels = lvls_detailed)
cluster_calls$clusters_combined <- factor(cluster_calls$clusters_combined, levels = lvls_combined)

# Assign clusters to Seurat object
combined_integrated$clusters_detailed <- cluster_calls$clusters_detailed[combined_integrated$seurat_clusters]
combined_integrated$clusters_combined <- cluster_calls$clusters_combined[combined_integrated$seurat_clusters]

# save again
Idents(combined_integrated) <- "clusters_combined"
saveRDS(combined_integrated, file = "rda/new_combined_integrated.rds")

# Remove doublets from combined integrated ##########
ci_no_doublets <- subset(combined_integrated, clusters_combined != "Doublets")
ci_no_doublets$clusters_combined <- droplevels(ci_no_doublets$clusters_combined)
ci_no_doublets$clusters_detailed <- droplevels(ci_no_doublets$clusters_detailed)


# DEGs ---------------------------------

## Unsorted -----------------------
# Logical to find clusters with enough cells (> 10) to run DEG
log <- (table(ci_no_doublets$clusters_combined, ci_no_doublets$CD45_health_status) > 10)[,"Unsorted_CG"] &
  (table(ci_no_doublets$clusters_combined, ci_no_doublets$CD45_health_status) > 10)[,"Unsorted_Control"]

cl_w_enough_cells <- levels(ci_no_doublets$clusters_combined)[log]

Idents(ci_no_doublets) <- "clusters_combined"

# for loop across clusters with enough cells
DEG_unsorted <- data.frame()
for(cl in cl_w_enough_cells){
  deg <- FindMarkers(ci_no_doublets, ident.1 = "Unsorted_CG",
                     ident.2 = "Unsorted_Control", 
                     group.by = "CD45_health_status",
                     subset.ident = cl)
  deg$cluster <- cl
  deg$gene <- rownames(deg)
  DEG_unsorted <- rbind(DEG_unsorted, deg)
}
# save ouput
write.csv(DEG_unsorted, file = "output excel/Unsorted_DEG_all_clusters.csv", row.names = F)


## CD45+ --------------------------------------------
# CD45+ sorted DEG # # # #
# This reduces the background from any CD45- cells that might cause off-target DEGs
cd45_clusters <- c("CD8", "CD4", "gd T", "T (Cycling)", "IgA+ Plasma",
                   "B", "NK", "Mast", "Macrophage") # Neutrophil with too few cells 
DEG_cd45 <- data.frame()
for(cl in cd45_clusters){
  deg <- FindMarkers(ci_no_doublets, ident.1 = "CD45 sort_CG",
                     ident.2 = "CD45 sort_Control", 
                     group.by = "CD45_health_status",
                     subset.ident = cl)
  deg$cluster <- cl
  deg$gene <- rownames(deg)
  DEG_cd45 <- rbind(DEG_cd45, deg)
}
# save ouput
write.csv(DEG_cd45, file = "output excel/CD45sort_DEG_all_clusters.csv", row.names = F)
# # # # # # # # # #

DEG_cd45_neg <- DEG_unsorted %>% 
  filter(cluster %in% setdiff(DEG_unsorted$cluster, DEG_cd45$cluster))

write.csv(DEG_cd45_neg, file = "output excel/CD45_negative_DEG_all_clusters.csv", row.names = F)


## CD8 total -------------------------------------

# CD8 For loop across patients (CD45+)
CD8_patient_DEG_df <- data.frame()
for(sample in paste0("CD45_", c("A", "Apost", "B", "C", "D", "D2", "E", "F", "G"))){
  deg <- FindMarkers(ci_no_doublets, ident.1 = sample, 
                     ident.2 = paste0("CD45_h", 1:6),
                     group.by = "sample", 
                     subset.ident = "CD8")
  deg$gene <- rownames(deg)
  deg$sample <- sample
  CD8_patient_DEG_df <- rbind(CD8_patient_DEG_df, deg)
}

write.csv(CD8_patient_DEG_df, "output excel/All_CD8_sample_by_sample_heatmap.csv")

## CD4 total -------------------------------------

# CD4 For loop across patients (CD45+)
CD4_patient_DEG_df <- data.frame()
for(sample in paste0("CD45_", c("A", "Apost", "B", "C", "D", "D2", "E", "F", "G"))){
  deg <- FindMarkers(ci_no_doublets, ident.1 = sample, 
                     ident.2 = paste0("CD45_h", 1:6),
                     group.by = "sample", 
                     subset.ident = "CD4")
  deg$gene <- rownames(deg)
  deg$sample <- sample
  CD4_patient_DEG_df <- rbind(CD4_patient_DEG_df, deg)
}

write.csv(CD4_patient_DEG_df, "output excel/All_CD4_sample_by_sample_heatmap.csv")


# Percentages of cells in samples ================================
perc <- table(ci_no_doublets$sample, ci_no_doublets$clusters_combined) %>% 
  as.data.frame.matrix() %>% 
  mutate(total = rowSums(across(where(is.numeric))),
         across(CD8:Schwann  , .fns = function(X){X / total * 100})) %>% 
  rownames_to_column(var = "sample") %>% 
  reshape2::melt(id.vars = "sample", variable.name = "cluster") %>% 
  filter(cluster != "total" & !str_detect(sample, "total"))

# percentage of T cells
perc_T <- perc %>% 
  mutate(health_status = ifelse(str_detect(sample, "_h"), "Control", "CG"),
         health_status = factor(health_status, c("Control", "CG"))) %>% 
  filter(cluster %in% c("CD8", "CD4", "gd T"))

# percentages of cells contributing to unsorted samples
unsorted_perc <- table(ci_no_doublets$sample, ci_no_doublets$clusters_combined) %>% 
  as.data.frame.matrix() %>% 
  mutate(total = rowSums(across(where(is.numeric))),
         across(CD8:Schwann  , .fns = function(X){X / total * 100},
                .names = "{.col} %")) %>% 
  rownames_to_column(var = "sample") %>% 
  reshape2::melt(id.vars = "sample", variable.name = "cluster") %>% 
  filter(cluster %in% grep("%", .$cluster, value = T),
         sample %in% grep("total", .$sample, value = T)) %>% 
  mutate(cluster = str_remove(cluster, " %"),
         health_status = ifelse(str_detect(sample, "_h"), "Control","CG"),
         health_status = factor(health_status, c("Control", "CG")))

cd45_neg_clusters <- levels(ci_no_doublets$clusters_combined)[11:23]

# Generate percentage of patient sample for CD45+ cells
combined_cd45_perc <- table(ci_no_doublets$sample, ci_no_doublets$clusters_combined) %>% 
  as.data.frame.matrix() %>% 
  rownames_to_column(var = "sample") %>% 
  reshape2::melt(variable.name = "cluster") %>% 
  mutate(patient_sample = str_remove_all(sample, "total_|CD45_")) %>% 
  filter(!cluster %in% cd45_neg_clusters) %>% 
  group_by(patient_sample, cluster) %>% 
  reframe(cluster_total = sum(value)) %>% 
  group_by(patient_sample) %>% 
  mutate(total = sum(cluster_total)) %>% 
  group_by(patient_sample, cluster) %>% 
  mutate(perc = cluster_total / total * 100,
         health_status = ifelse(str_detect(patient_sample, "^h"), "Control","CG"),
         health_status = factor(health_status, c("Control", "CG")))

# All cells up/down genes from steroids ########################
all_fc <- FoldChange(subset(combined_integrated, clusters_combined != "Doublets"),
                     ident.1 = "CD45_Apost", ident.2 = "CD45_A",
                     group.by = "sample")
all_fc <- all_fc$avg_log2FC %>% 
  setNames(rownames(all_fc))

hallmark <- gmtPathways("../../../Downloads/gmt_files/h.all.v7.2.symbols.gmt")

set.seed(219181)
all_steroids_gsea <- fgsea(pathways = hallmark, stats = all_fc, eps = 0.0)

# Save ######
save(perc_T,
     unsorted_perc, combined_cd45_perc,
     file = "rda/percentages.RData")
save(all_steroids_gsea, 
     file = "rda/Patient_A_GSEA.RData")


# PROCEED TO NEXT SCRIPT ("CG-03-fresh.v.frozen_correlations.R") for
# Fresh vs. frozen sample correlation
# 
# 

