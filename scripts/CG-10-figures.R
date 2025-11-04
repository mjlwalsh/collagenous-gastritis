source("scripts/CG-00-utils.R")
library(ggalluvial)

# read files in ########################

## Seurat objects ######################
combined_integrated <- readRDS(file = "rda/new_combined_integrated.rds")
T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
CD4 <- readRDS("rda/new_CD4_subclustering.rds") 

## Spreadsheets and objects ###########################

# Created in "CG-02-cluster-identities.R":
# Unsorted DEGs 
DEG_unsorted <- read.csv("output excel/Unsorted_DEG_all_clusters.csv")
# Total CD8 DEGs across patients 
CD8_patient_DEG_df <- read.csv("output excel/All_CD8_sample_by_sample_heatmap.csv")
# Total CD4 DEGs across patients 
CD4_patient_DEG_df <- read.csv("output excel/All_CD4_sample_by_sample_heatmap.csv")
# Percentages of cells
load("rda/percentages.RData")
# GSEA dataframe from Patient a pre vs. post steroids
load("rda/Patient_A_GSEA.RData")

# Created in "CG-06-T-cell_subclustering.R":
# T cell DEGs 
T_degs_cg_each_cluster <- read.csv("output excel/Tcell_DEGs_eachcluster_ctrl_v_CG.csv")
# T cell DEGs A vs. Apost steroids
PatientA_Tcell_degs_each_cluster <- read.csv("output excel/Tcell_steroids_across_clusters.csv")
# T cell percentages / p-values
load("rda/Tcell_percentages.RData")

# Created in "CG-07-CD4_subclustering":
# CD4 T percentages / pvalues
load("rda/CD4_percentages.RData")
# CD4 DEGs
CD4_degs_cg_each_cluster <- read.csv("output excel/CD4_DEGs_eachcluster_ctrl_v_CG.csv")

# Created in "CG-08-TCRseq.R":
# TCRs
TCRs <- read.csv(file = "output excel/TCRs_clonotypes_combined.csv")
# Patient A shared 
load("rda/TCR_patient_A.RData")

# Remove doublets from combined integrated ##########
ci_no_doublets <- subset(combined_integrated, clusters_combined != "Doublets")
ci_no_doublets$clusters_combined <- droplevels(ci_no_doublets$clusters_combined)
ci_no_doublets$clusters_detailed <- droplevels(ci_no_doublets$clusters_detailed)

# Colors ===================================================================

colors_detailed <- c("#72ADE4", "#87C0F8", "#A9D2FF", "#CDE4FF",
                     "#557399", "#9DB7DE", "#B13F79", "#74BF9F",
                     "#8C5C3D", "#BE8C71", "#CB8043", "#77307A",
                     "#7DE3E5", "#AC69EF", "#d0acf4",
                     "#D26BD5", "#F28DF5", "#DDA371", "#FFC69B", "#AABA65", "#C253A0",
                     "#BCB94E", "#7870D4", "#e39308", "#ff4bb2",
                     "#d3024f", "#d14471", "#ee6e98",
                     "#D37B6E", "#E146B5",
                     "#1c8e5a", "#7ABCB4",
                     "gray50", "gray60", "gray70", "gray80", "gray90") %>% 
  setNames(levels(combined_integrated$clusters_detailed))


colors_combined <- c("#72ADE4", "#557399", "#B13F79", "#74BF9F",
                     "#8C5C3D", "#CB8043", "#77307A",
                     "#7DE3E5", "#AC69EF", "#d0acf4",
                     "#E27CE5", "#DDA371", "#AABA65", "#C253A0",
                     "#BCB94E", "#7870D4", "#e39308", "#ff4bb2",
                     "#a61c48", "#D37B6E", "#E146B5",
                     "#1c8e5a", "#7ABCB4", "gray90") %>% 
  setNames(levels(combined_integrated$clusters_combined))


Tcolrs <- c("Trm CD8" = "#3A7ABE", "IFNG+ CD8" =  "#57a9be", "Granzyme+ CTL" =  "#d3beeb", 
            "\u03b3\u03b4" = "#84661d", "LTB+ CD4" = "#F16667", "CTLA4+ CD4" = "#ba0101",
            "Cycling" = "#B2D097")

CD4colrs <- c("Naive CD4" = "#A6CEE3", "CD4 Tem" = "#1F78B4",
              "Th17/Tem" =  "#E6AB02", "Cytotoxic CD4" = "#1B9E77", 
              "Th1" = "#b0155f", "Th2" = "#D000FF", "Treg" = "#F9BCBC",
              "Activated Treg" = "#F54F4F", "Cycling CD4" = "#B2DF8A")


# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
#  Figure 1 (UMAP, Barplot, Violin) #############################################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

## Figure 1C ============================================

# UMAP without doublets (COMBINED clusters) NO cluster labels
png("plots/total_UMAP_combined_NOlabels.png", height = 6, width = 6, res = 500, units = "in")
DimPlot(ci_no_doublets, group.by = "clusters_combined", label = F) +
  scale_color_manual(values = colors_combined) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank())
dev.off()

## Figure 1D =============================================

# Violin COMBINED clusters
png("plots/total_violin_combined.png", height = 7, width = 9, res = 500, units = "in")
MW_stacked_violin(ci_no_doublets, c("CD8A", "CD4", "TRDV1", "MKI67", 
                                         "IGHA1", "MS4A1", "PRF1", "CPA3", "HLA-DRA", "CSF3R", "PGA5",
                                         "MUC5AC", "MUC6", "ATP4B", "GHRL", "CHGA", "POU2F3",
                                         "VWF", "COL3A1", "MYL9",
                                         "NFIA", "MPZ"), 
                  ident = "clusters_combined", 
                  colrs = colors_combined, 
                  x.label = 1.5,
                  aspect.ratio = 0.035) +
  scale_x_discrete(labels = c("gd T" = "\u03b3\u03b4 T"))+
  theme(axis.text = element_text(color = "black"))
dev.off()

## Figure 1E =============================================
# Barplot by COMBINED clusters (no doublets)
cairo_pdf("plots/total_barplot_nodoublets.pdf", height = 5, width = 8)
ci_no_doublets@meta.data %>% 
  group_by(sample, cluster = clusters_combined) %>% 
  summarise(size = length(cluster)) %>% 
  group_by(sample) %>% 
  mutate(total = sum(size), perc = size / total * 100,
         CD45 = ifelse(str_detect(sample, "CD45"), "CD45 sort", "Unsorted"),
         sample = str_remove_all(sample, "CD45_|total_"),
         sample = factor(sample, levels = unique(str_remove(levels(ci_no_doublets$sample), "CD45_|total_")))) %>% 
  ggplot(aes(sample, perc, fill = forcats::fct_rev(cluster))) +
  geom_col(position = "stack", color = "white", linewidth = 0.2) +
  facet_grid(CD45~., scales = "free", space = "free") +
  scale_fill_manual(values = colors_combined, limits = rev,
                    labels = c("gd T" = "\u03b3\u03b4 T"))+
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(labels = function(x){ifelse(str_detect(x, "^h"), toupper(x), x)}, limits = rev) +
  labs(y = "% of sample", fill = "", x = "")+
  ggpubr::theme_pubr(legend = "right") + 
  guides(fill = guide_legend(ncol = 1)) + 
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.key.size = unit(12, "points"),
        strip.background = element_blank(),
        strip.text.y.right = element_text(angle = 0))+
  coord_flip()
dev.off()

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# Figure 2 (Unsorted cell clusters DEG) ################################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 

## Figure 2A =============================================

# UMAP grouped by health status (split into 2 UMAPs)
png("plots/total_UMAP_health_status_split.png", height = 6, width = 12, res = 500, units = "in")
DimPlot(ci_no_doublets, 
        group.by = "clusters_combined", split.by = "health_status", pt.size = 0.05) +
  annotate(geom = "segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  scale_color_manual(values = colors_combined) +
  ggpubr::theme_pubr(base_size = 20, legend = "right") + 
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank(),
        strip.background = element_blank(),
        legend.position = "none")
dev.off()

## Figure 2B ==============================================

# fibroblast percentages 
fib_perc <- unsorted_perc %>% 
  filter(cluster == "Fibroblast")

# Wilcox (or t) test
fib_perc %>%  
  group_by(cluster) %>%
  rstatix::wilcox_test(value ~ health_status) %>%
  dplyr::select(cluster, p)

# P value : 0.00866
pdf("plots/unsorted_fib_barplot.pdf", height = 3, width = 3)
fib_perc %>% 
  ggplot(aes(health_status, value)) +
  stat_summary(geom = "bar", fun = mean, aes(fill = health_status), color = "black") +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) +
  geom_point(position = position_jitter(height = 0, width = 0.2, seed = 2)) +
  scale_y_continuous(expand = c(0,0), limits = c(0, NA)) +
  scale_fill_manual(values = c("Gray60", "red3")) +
  coord_cartesian(clip = "off") +
  ggpubr::theme_pubr(legend = "none") +
  labs(x = "", y = "% of unsorted sample") +
  theme(aspect.ratio = 3)
dev.off()


## Figure 2C ============================================
# Collagen genes 
col_signif <- DEG_unsorted[grep("^COL", DEG_unsorted$gene),] %>% 
  filter(cluster == "Fibroblast" & p_val_adj <= 0.05 & avg_log2FC >= 0.8)

# COLLAGEN expression
pdf("plots/Unsorted_fibroblast_collagen_violin.pdf", width = 6, height = 4)
FetchData(ci_no_doublets,  
          vars = c(col_signif$gene, "CD45_health_status", "clusters_combined")) %>% 
  filter(clusters_combined == "Fibroblast" & 
           CD45_health_status %in% c("Unsorted_CG", "Unsorted_Control")) %>% 
  reshape2::melt(id.vars = c("CD45_health_status", "clusters_combined"), 
                 variable.name = "gene") %>%
  mutate(health_status = str_remove(CD45_health_status, "Unsorted_"),
         health_status = factor(health_status, levels = c("Control", "CG"))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  #geom_jitter(width = 0.3, size = 0.3) +
  geom_text(data = col_signif,
            aes(x = 1.5, y = 1, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_wrap(~gene, scales = "free_y", nrow = 2) +
  labs(y = "Normalized Expression", x = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" =  "gray75"))+
  scale_y_continuous(expand = c(0, 0)) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "italic", size = rel(1.2)))
dev.off()

## Figure 2D ============================================

# gastric cells percentages 
gastric_perc <- unsorted_perc %>% 
  filter(cluster %in% c("Chief", "Mucus (MUC6+)", "Foveolar", "Parietal", "ECL", "P/D1", "Tuft"))

# T-tests (P-adj = 0.12 for parietal)
gast_p <- gastric_perc %>% 
  group_by(cluster) %>% 
  rstatix::wilcox_test(value ~ health_status) %>% 
  dplyr::select(cluster, p) %>% 
  mutate(padj = p.adjust(p))

pdf("plots/unsorted_gastric_barplot.pdf", height = 6, width = 6)
gastric_perc %>% 
  ggplot(aes(health_status, value)) +
  stat_summary(geom = "bar", fun = mean, aes(fill = health_status), color = "black") +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) +
  geom_jitter(width = 0.2, height = 0) +
  geom_text(data = gast_p, aes(x = 1.5, y = 10, label = paste0("P = ", p))) +
  scale_y_continuous(expand = c(0,0), limits = c(0, NA)) +
  scale_fill_manual(values = c("Gray60", "red3")) +
  facet_wrap(~ cluster, scales = "free") + 
  coord_cartesian(clip = "off") +
  labs(x = "", y = "% of unsorted sample") +
  ggpubr::theme_pubr(legend = "none") +
  theme(aspect.ratio = 3, 
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = rel(1.2)))
dev.off()

## Figure 2E ====================================================

# Iron transport/ B12 genes
Fe_signif <- DEG_unsorted[grep("^TCN1|LCN2|^LTF", DEG_unsorted$gene),] %>% 
  filter(cluster %in% c("Chief", "Foveolar", "Mucus (MUC6+)", "Parietal"))

pdf("plots/Unsorted_Fe_genes_violin.pdf", width = 8, height = 6)
FetchData(ci_no_doublets,  
          vars = c(unique(Fe_signif$gene), "CD45_health_status", "clusters_combined")) %>% 
  filter(clusters_combined %in% c("Chief", "Foveolar", "Mucus (MUC6+)", "Parietal") &
           CD45_health_status %in% c("Unsorted_CG", "Unsorted_Control")) %>% 
  reshape2::melt(id.vars = c("CD45_health_status","clusters_combined"), 
                 variable.name = "gene") %>% 
  mutate(health_status = str_remove(CD45_health_status, "Unsorted_"),
         health_status = factor(health_status, levels = c("Control", "CG")),
         cluster = clusters_combined) %>%
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  #geom_jitter(width = 0.3, size = 0.3) +
  geom_text(data = Fe_signif,
            aes(x = 1.5, y = 1, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene ~ cluster) +
  labs(y = "Normalized Expression", x = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" =  "gray75"))+
  scale_y_continuous(expand = c(0, 0)) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  annotate(geom = "segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.text.x.top = element_text(size = rel(1.2)))
dev.off()

## Figure 2F =============================================

# HLA genes
HLA_signif <- DEG_unsorted[grep("HLA-[ABC]", DEG_unsorted$gene),] %>% 
  filter(cluster %in% c("Chief", "Foveolar", "Mucus (MUC6+)", "Parietal")) %>% 
  filter(p_val_adj <= 0.05)

pdf("plots/Unsorted_HLA_genes_violin.pdf", width = 8, height = 6)
FetchData(combined_integrated,  
          vars = c(unique(HLA_signif$gene), "CD45_health_status", "clusters_combined")) %>% 
  filter(clusters_combined %in% c("Chief", "Foveolar", "Mucus (MUC6+)", "Parietal") &
           CD45_health_status %in% c("Unsorted_CG", "Unsorted_Control")) %>% 
  reshape2::melt(id.vars = c("CD45_health_status","clusters_combined"), 
                 variable.name = "gene") %>% 
  mutate(health_status = str_remove(CD45_health_status, "Unsorted_"),
         health_status = factor(health_status, levels = c("Control", "CG")),
         cluster = clusters_combined) %>%
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  #geom_jitter(width = 0.3, size = 0.3) +
  geom_text(data = HLA_signif,
            aes(x = 1.5, y = 1, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene ~ cluster) +
  labs(y = "Normalized Expression", x = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" =  "gray75"))+
  scale_y_continuous(expand = c(0, 0)) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  annotate(geom = "segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.text.x.top = element_text(size = rel(1.2)))
dev.off()


# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #
# Figure 3 (CD4/CD8 barplot, DEGs from total) ###########################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

## Figure 3K ==================================================
# ratio (cd4 v cd8)
# Pvalue 0.0028
perc_T %>% 
  filter(cluster %in% c("CD8", "CD4") & !is.nan(value)) %>% 
  group_by(sample, health_status) %>% 
  reframe(ratio = value[cluster == "CD4"] / value[cluster == "CD8"]) %>% 
  rstatix::wilcox_test(ratio ~ health_status)

# CD4: CD8 ratio barplot
pdf("plots/total_CD4_CD8ratio_barplot_cd45sort.pdf", height = 3, width = 3)
# Pvalue 0.0028
perc_T %>% 
  filter(cluster %in% c("CD8", "CD4") & !is.nan(value)) %>% 
  group_by(sample, health_status) %>% 
  reframe(ratio = value[cluster == "CD4"] / value[cluster == "CD8"]) %>% 
  mutate(health_status = factor(health_status, levels = c("Control", "CG"))) %>% 
  ggplot(aes(health_status, ratio)) +
  stat_summary(geom = "bar", fun = mean, aes(fill = health_status), color = "black") +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2) +
  geom_jitter(width = 0.2) +
  scale_y_continuous(expand = c(0,0), limits = c(0, 1.5)) +
  scale_fill_manual(values = c("Gray60", "red3")) +
  coord_cartesian(clip = "off") +
  ggpubr::theme_pubr(legend = "none") +
  labs(x = "", y = "CD4 : CD8 ratio") +
  theme(aspect.ratio = 3)
dev.off()

## Figure 3L ========================================================

# T cell heatmaps (not sub-clustering)

exhausted_cyt_genes <- c("CTLA4", "PDCD1", "TIGIT", "HAVCR2", "LAG3",
                         "TNFRSF4","TNFRSF18", "TNFRSF9",  
                         "ENTPD1",  "GZMK", "KLRG1")

signif_cd8 <- CD8_patient_DEG_df %>% 
  filter(gene %in% exhausted_cyt_genes) %>% 
  mutate(p_val_adj = ifelse(p_val_adj > 0.05, NA, p_val_adj),
         p_val_adj = ifelse(p_val_adj == 0, 1e-300, p_val_adj))

# Heatmap CD8
CD8_heatmap <- scHeatmap(seurat_obj = ci_no_doublets, columns = "sample",
                         genes = rev(exhausted_cyt_genes),
                         cells = Cells(ci_no_doublets[,ci_no_doublets$clusters_combined == "CD8" & 
                                                        ci_no_doublets$CD45 != "Unsorted"]))

cairo_pdf("plots/total_CD8_nodoublets_heatmap_cytgenes.pdf", width = 8, height = 4)
CD8_heatmap +
  geom_point(data = subset(signif_cd8, p_val_adj <= 0.05), aes(sample, gene, shape = ""), 
             color = "black", fill = "white") +
  scale_shape_manual(values = 21) +
  scale_x_discrete(labels = str_remove(unique(CD8_heatmap$data$`get(columns)`), "CD45_")) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black")) +
  coord_fixed(ratio = 0.4) +
  guides(fill = guide_colorbar(order = 1), 
         shape = guide_legend(title = "P-adj \u2264 0.05"))
dev.off()

# CD4s
signif_CD4 <- CD4_patient_DEG_df %>% 
  filter(gene %in% exhausted_cyt_genes) %>% 
  mutate(p_val_adj = ifelse(p_val_adj > 0.05, NA, p_val_adj),
         p_val_adj = ifelse(p_val_adj == 0, 1e-300, p_val_adj))

# Heatmap CD4
CD4_heatmap <- scHeatmap(seurat_obj = ci_no_doublets, columns = "sample",
                         genes = rev(exhausted_cyt_genes),
                         cells = Cells(ci_no_doublets[,ci_no_doublets$clusters_combined == "CD4" & 
                                                        ci_no_doublets$CD45 != "Unsorted"]))

cairo_pdf("plots/total_CD4_nodoublets_heatmap_cytgenes.pdf", width = 8, height = 4)
CD4_heatmap +
  geom_point(data = subset(signif_CD4, p_val_adj <= 0.05), aes(sample, gene, shape = ""), 
             color = "black", fill = "white") +
  scale_shape_manual(values = 21) +
  scale_x_discrete(labels = str_remove(unique(CD4_heatmap$data$`get(columns)`), "CD45_")) +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        panel.grid = element_blank(),
        axis.text.y = element_text(color = "black")) +
  coord_fixed(ratio = 0.4) +
  guides(fill = guide_colorbar(order = 1), 
         shape = guide_legend(title = "P-adj \u2264 0.05"))
dev.off()

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# FIGURE 4 T cells #######################################################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

## Figure 4A ==================================================
# UMAP unlabeled
png("plots/Tcell_UMAP_noLabel.png", height = 6, width = 6, res = 500, units = "in")
DimPlot(T_integ_filt, group.by = "T_clusters", cols = Tcolrs) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1, 
        legend.position = "none",
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank()) 
dev.off()

## Figure 4B ================================================
# Dot plot with genes 
t_genes <- c("CD8A", "ITGAE", "CCL5", "CD7", "CD52",
             "IFNG", "TNF",  "CCL4", "NR4A1", "JUN",
             "GZMK", "GZMB",  "GZMA", "GZMH", "NKG7",
             "LTB", "CD40LG", "KLF2", "KLRB1", 
             "CD4", "CTLA4", "TNFRSF18", "FOXP3", 
             "TRDV1", "GNLY", "XCL1", "KLRC2",
             "MKI67", "TUBB", "TOP2A", "HMGB2")

png("plots/Tcell_dotplot.png", height = 3.5, width = 10, res = 500, units = "in")
DotPlot(T_integ_filt, features = t_genes, group.by = "T_clusters") +
  scale_color_gradient2(low = scales::muted("blue"), high = scales::muted("red")) +
  scale_y_discrete(limits = rev) +
  labs(x = "", y = "") +
  guides(color = guide_colorbar(title = "Z-score"),
         size = guide_legend(title = "% Expressed")) +
  theme(axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1, face = "italic"),
        legend.position = "right")
dev.off()

## Figure 4C ============================================
# stacked barplot
cairo_pdf("plots/Tcell_barplot.pdf", height = 5, width = 8)
T_perc_df %>% 
  ggplot(aes(sample, Freq, fill = forcats::fct_rev(cluster))) +
  geom_col(position = "stack", color = "white", linewidth = 0.2) +
  facet_grid(CD45~., scales = "free", space = "free") +
  scale_fill_manual(values = Tcolrs, limits = rev)+
  scale_y_continuous(expand = c(0, 0)) +
  scale_x_discrete(labels = function(x){ifelse(str_detect(x, "^h"), toupper(x), x)}, limits = rev) +
  labs(y = "% of sample", fill = "", x = "")+
  ggpubr::theme_pubr(legend = "right") + 
  guides(fill = guide_legend(ncol = 1)) + 
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5),
        legend.key.size = unit(12, "points"),
        strip.background = element_blank(),
        strip.text.y.right = element_text(angle = 0))+
  coord_flip()
dev.off()

## Figure 4D ================================================
# UMAP SPLIT by disease status (colors by cluster)
png("plots/Tcell_UMAP_health_status_split.png", height = 6, width = 12, res = 500, units = "in")
DimPlot(T_integ_filt, split.by = "health_status", group.by = "T_clusters", pt.size = 0.75) + 
  scale_color_manual(values = Tcolrs)+
  annotate(geom = "segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1, 
        legend.position = "none",
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank(),
        strip.background = element_blank()) 
dev.off()

## Figure 4E ======================================
# barplot with significance
png("plots/Tcell_barplot_signif.png", width = 6, height = 4, units = "in", res = 500)
T_perc_df %>% 
  ggplot(aes(cluster, Freq, fill = health_status)) +
  stat_summary(geom = "bar", fun = mean, position = "dodge",
               color = "black") +
  stat_summary(geom = "errorbar", fun.data = mean_se,position = position_dodge(width = 0.9),
               color = "black", width = 0.3) +
  geom_text(data = Tcell_signif, aes(x = cluster , y = y.position * 0.7 ,
                                     label = ifelse(padj <= 0.1,  signif(padj, 2), ""))) +
  labs(x = "", y = "% of T cells within sample", fill = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, NA)) +
  ggpubr::theme_pubr(legend = c(0.9, 0.8), base_size  = 15) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1)) +
  coord_cartesian(clip = "off")
dev.off()

## Figure 4F ==============================================

png("plots/TCR_expansion_umap_Tcells.png", 6, 6, units = "in", res = 500)
MW_TCR_expansion_UMAP(T_integ_filt)
dev.off()

## Figure 4G =============================================

pdf("plots/TCRs_unique_expanded_Tcells.pdf", width = 8, height = 5)
MW_TCR_unique_bar(T_integ_filt@meta.data) + 
  ggtitle("Unique TCRs") +
  theme(axis.text.x = element_text(color = "black"))
dev.off()



## Figure 4H ===============================================
# expanding total T cell percentage

pdf("plots/TCR_expanding_cells_out_of_total.pdf", 4, 4)
TCRs %>%
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  mutate(expanded = size > 1) %>% 
  group_by(sample, expanded) %>% 
  summarise(cells = sum(size)) %>% 
  group_by(sample) %>% 
  mutate(perc = cells[expanded] / sum(cells) * 100) %>% 
  filter(expanded) %>% 
  mutate(health = ifelse(str_detect(sample, "h\\d$"), "Control", "CG"),
         health = factor(health, c("Control", "CG"))) %>% 
  ggplot(aes(health, perc)) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.1) +
  geom_jitter(width = 0.1, aes(color = health)) +
  labs(x = "", y = "% of Expanding T cells / Total T cells")+
  ggpubr::stat_compare_means(method = "wilcox.test", label.x.npc = "middle",
                             label.y.npc = 0.9, aes(label = after_stat(p.format))) +
  ggpubr::theme_pubr(legend = "none") +
  scale_color_manual(values = c("Control" = "gray75", "CG" = "red3")) +
  scale_y_continuous(limits = c(0, 100), expand = c(0, 0)) +
  theme(plot.margin = margin(1.5, 2.5, 1.5, 2.5, unit = "cm"))
dev.off()

## Figure 4I ===============================================
# Unique expanding clonotypes percentage
pdf("plots/TCR_expanding_clonotypes_out_of_total.pdf", 4, 4)
TCRs %>%
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  mutate(expanded = size > 1) %>% 
  group_by(expanded, sample) %>% 
  summarise(expanded_size = length(unique(Clonotype))) %>% 
  group_by(sample) %>% 
  mutate(perc = expanded_size[expanded] / sum(expanded_size) * 100) %>% 
  filter(expanded) %>% 
  mutate(health = ifelse(str_detect(sample, "h\\d$"), "Control", "CG"),
         health = factor(health, c("Control", "CG"))) %>% 
  ggplot(aes(health, perc)) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.1) +
  geom_jitter(width = 0.1, aes(color = health)) +
  labs(x = "", y = "% of Unique Expanding Clonotypes /\n Total Clonotypes")+
  ggpubr::stat_compare_means(method = "wilcox.test", label.x.npc = "middle",
                             label.y.npc = 0.9, aes(label = after_stat(p.format))) +
  ggpubr::theme_pubr(legend = "none") +
  scale_color_manual(values = c("Control" = "gray75", "CG" = "red3")) +
  scale_y_continuous(limits = c(0, 40), expand = c(0, 0)) +
  theme(plot.margin = margin(1.5, 2.5, 1.5, 2.5, unit = "cm"))
dev.off()

# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# FIGURE 5 CD4 T cells #######################################################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

## Figure 5A ================================================
# UMAP unlabelled
png("plots/CD4_UMAP.png", height = 6, width = 6, res = 500, units = "in")
DimPlot(CD4, group.by = "CD4_clusters", pt.size = 1) + 
  scale_color_manual(values = CD4colrs) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1, 
        legend.position = "none",
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank())
dev.off()


## Figure 5B ================================================

# Cluster defining genes
cd4_genes <- c("KLF2", "ANXA1",  "TCF7", "SELL", "LTB", "CD69", "IL7R",
               "CCL5", "CCL4",
               "CCR6", "TNF", "RORA", "KLRB1", "CD40LG", "IL17A", "IL23R", "RORC",
               "CST7", "GZMM","GZMA", "GZMK", "GZMB",  "NKG7", "EOMES", "IFNG", "TOX",  "PDCD1", "TIGIT",
               
               "IL13", "IL5", "GATA3",
               "FOXP3", "CTLA4", "TNFRSF18", "IKZF2", "IL32",
               "MKI67", "TOP2A","BIRC5" )

# Clustering-defining gene plot
png("plots/CD4_dotplot_tall.png", height = 8, width = 6, res = 500, units = "in")
DotPlot(CD4, features = cd4_genes, group.by = "CD4_clusters") +
  scale_color_gradient2(low = scales::muted("blue"), high = scales::muted("red")) +
  scale_x_discrete(limits = rev) +
  labs(x = "", y = "") +
  guides(color = guide_colorbar(title = "Z-score"),
         size = guide_legend(title = "% Expressed")) +
  theme(axis.text.y = element_text(face = "italic"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        legend.position = "right") + coord_flip()
dev.off()

## Figure 5C ==============================================
pdf("plots/CD4_barplot_tall.pdf", height = 8, width = 8)
MW_stacked_barplot(CD4, "sample", "CD4_clusters", facet = "CD45",
                   colrs = CD4colrs) +
  ggpubr::theme_pubr(base_size = 15, legend = "right") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank())
dev.off()


## Figure 5D ==========================================
# UMAP SPLIT by health status (colored by cluster)
png("plots/CD4_UMAP_health_status_split.png", height = 5, width = 10, res = 500, units = "in")
DimPlot(CD4, split.by = "health_status", pt.size = 1, group.by = "CD4_clusters") + 
  scale_color_manual(values = CD4colrs) +
  annotate(geom = "segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1, 
        legend.position = "none",
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank(),
        strip.background = element_blank()) 
dev.off()

## Figure 5E ==================================================
png("plots/CD4_barplot_signif.png", width = 6, height = 4.3, units = "in", res = 500)
CD4_perc_df %>% 
  ggplot(aes(cluster, Freq, fill = health_status)) +
  stat_summary(geom = "bar", fun = mean, position = "dodge",
               color = "black") +
  stat_summary(geom = "errorbar", fun.data = mean_se,position = position_dodge(width = 0.9),
               color = "black", width = 0.3) +
  geom_text(data = CD4_signif, aes(x = cluster , y = y.position * 0.67 ,
                                   label = ifelse(padj <= 0.1,  signif(padj, 2), ""))) +
  labs(x = "", y = "% of CD4 T cells within sample", fill = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 40)) +
  ggpubr::theme_pubr(legend = c(0.9, 0.8), base_size  = 15) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, vjust = 1))
dev.off()

## Figure 5F =======================================
png("plots/TCR_expansion_umap_CD4.png", 5, 5, units = "in", res = 500)
MW_TCR_expansion_UMAP(CD4, pt.size = 0.7)
dev.off()

## Figure 5G ===========================================

# CD4 samples with greater than 20 cells (CD45_h5 has fewer)
cd4_filt <- names(which(table(CD4$sample) > 20))

pdf("plots/TCRs_unique_expanded_CD4.pdf", width = 8, height = 5)
MW_TCR_unique_bar(CD4@meta.data[CD4$sample %in% cd4_filt,]) +
  ggtitle("Unique TCRs (CD4 subclustering)")+
  theme(axis.text.x = element_text(color = "black"))
dev.off()

## Figure 5H ==============================================
# CD4 total T cell expansion
pdf("plots/TCR_expanding_cells_out_of_total_CD4.pdf", 4, 4)
TCRs %>%
  filter(Cell %in% Cells(CD4)) %>% 
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  mutate(expanded = size > 1) %>% 
  group_by(sample, expanded) %>% 
  summarise(cells = sum(size)) %>% 
  group_by(sample) %>%
  mutate(filt = sum(expanded)) %>% 
  mutate(perc = ifelse(filt != 0, cells[expanded] / sum(cells) * 100, 0)) %>% 
  filter(expanded | filt == 0) %>%
  mutate(health = ifelse(str_detect(sample, "h\\d$"), "Control", "CG"),
         health = factor(health, c("Control", "CG"))) %>% 
  ggplot(aes(health, perc)) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.1) +
  geom_jitter(width = 0.1, aes(color = health), height = 0) +
  labs(x = "", y = "% of Expanding CD4 T cells /\nTotal CD4 T cells")+
  ggpubr::stat_compare_means(method = "wilcox.test", label.x.npc = "middle",
                             label.y.npc = 0.9, aes(label = after_stat(p.format))) +
  ggpubr::theme_pubr(legend = "none") +
  scale_color_manual(values = c("Control" = "gray75", "CG" = "red3")) +
  scale_y_continuous(limits = c(0, 50), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(1.5, 2.5, 1.5, 2.5, unit = "cm"))
dev.off()

pdf("plots/TCR_expanding_clonotypes_out_of_total_CD4.pdf", 4, 4)
TCRs %>%
  filter(Cell %in% Cells(CD4)) %>% 
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  mutate(expanded = size > 1) %>% 
  group_by(expanded, sample) %>% 
  summarise(expanded_size = length(unique(Clonotype))) %>% 
  group_by(sample) %>% 
  mutate(filt = sum(expanded)) %>% 
  mutate(perc = ifelse(filt != 0, expanded_size[expanded] / sum(expanded_size) * 100, 0)) %>% 
  filter(expanded | filt == 0) %>% 
  mutate(health = ifelse(str_detect(sample, "h\\d$"), "Control", "CG"),
         health = factor(health, c("Control", "CG"))) %>% 
  ggplot(aes(health, perc)) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.1) +
  geom_jitter(width = 0.1, aes(color = health), height = 0) +
  labs(x = "", y = "% of Unique Expanding CD4 Clonotypes /\nTotal CD4 Clonotypes")+
  ggpubr::stat_compare_means(method = "wilcox.test", label.x.npc = "middle",
                             label.y.npc = 0.9, aes(label = after_stat(p.format))) +
  ggpubr::theme_pubr(legend = "none") +
  scale_color_manual(values = c("Control" = "gray75", "CG" = "red3")) +
  scale_y_continuous(limits = c(0, NA), expand = c(0, 0)) +
  coord_cartesian(clip = "off") +
  theme(plot.margin = margin(1.5, 2.5, 1.5, 2.5, unit = "cm"))
dev.off()


# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # 
# FIGURE 6 steroids, other treatments #######################################################################
# # # # # # # # # # # # # # # # # # # # # # # # # # # # # # # #

## Figure 6A =================================================
# STEROIDS GSEA

png("plots/patientA_steroids_fgsea.png", width = 5, height = 3, units = "in", res = 500)
all_steroids_gsea %>% 
  mutate(pathway = str_remove(str_replace_all(pathway, "_", " "), "HALLMARK")) %>% 
  filter(padj <= 0.05) %>% 
  MW_fgsea_barplot() +
  theme(aspect.ratio = 2,
        axis.text = element_text(color = "gray20"))
dev.off()


## Figure 6B ==========================================
pdf("plots/patientA_shared_andOR_expanded_TCRs.pdf", 2.5, 5)
shared_expnd_df_A %>% 
  filter(!is.na(A_sharing)) %>% 
  group_by(sample) %>% 
  mutate(labelcol = signif(Tcells_per_clone_sample / sum(Tcells_per_clone_sample), 3) * 100) %>% 
  ggplot(aes(sample, Tcells_per_clone_sample, fill = A_sharing)) +
  geom_col() +
  geom_text(aes(label = paste0(labelcol, "%")), position = position_stack(0.5), 
            color = "white") +
  scale_fill_manual(values = c("Shared & Expanded" = "firebrick",
                               "Shared" = "lightpink",
                               "Expanded" = "steelblue4", 
                               "Not" = "darkseagreen3")) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 500)) +
  labs(x = "", y = "Unique TCR Clonotypes", fill = "", title = "Shared and/or expanded TCR clonotypes") +
  ggpubr::theme_pubr() +
  theme(legend.position = c(0.45, 0.9),
        legend.background  = element_rect(fill = "transparent")) 
dev.off()


## Figure 6C ==============================================================
cairo_pdf("plots/patientA_Alluvial.pdf", width = 4, height = 6)
ggplot(alluvial_df, 
       aes(x = CountTimepoint, stratum = ClusterID, alluvium = alluvia, y = Clones)) +
  geom_flow(aes(fill = PostCluster), width = 1/3) + 
  geom_stratum(aes(fill = ClusterID), width = 1/3, size = 0.3, color = "white") +
  scale_fill_manual(values = Tcolrs, name = "Cluster", na.value = "grey85") +
  scale_x_discrete(expand = c(0.15, 0), labels = c('Pre', 'Post-steroids')) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(y ="Number of Clonotypes", x = "") +
  ggpubr::theme_pubr(legend = "right") +
  theme(aspect.ratio = 2)
dev.off()

## Figure 6D ============================================================
pdf("plots/patientA_topTclones.pdf", 4, 6)
shared_clonotypes %>% 
  filter(ClonotypeA %in% top_clones) %>% 
  mutate(ClonotypeA = factor(ClonotypeA, top_clones)) %>% 
  ggplot(aes(sample, size)) +
  geom_col(position = "stack", aes(fill = T_clusters)) +
  scale_fill_manual(values = Tcolrs, name = "Cluster", na.value = "grey85") +
  facet_grid(~ClonotypeA) +
  scale_x_discrete(expand = c(0.15, 0), labels = c('Pre', 'Post')) +
  scale_y_continuous(expand = c(0, 0)) +
  labs(y = "Number of Cells", x = "") +
  ggpubr::theme_pubr(legend = "right") +
  theme(aspect.ratio = 5, 
        strip.background = element_blank())
dev.off()

## Figure 6E ==============================================================

# T cell activation/exhaustion across clusters
exhausted_cyt_genes2 <- c("CTLA4", "PDCD1", "TIGIT", "HAVCR2", "LAG3",
                          "TNFRSF4","TNFRSF18", "TNFRSF9",  
                          "ENTPD1", "TOX", "GZMK")

T_p <- T_degs_cg_each_cluster %>% 
  filter(gene %in% exhausted_cyt_genes2 &
           p_val_adj <= 0.05) %>% 
  mutate(health_status = "CG", 
         cluster = factor(cluster, levels(T_integ_filt$T_clusters)))

cairo_pdf("plots/Tcell_activation_across_clusters.pdf", 6, 3)
FetchData(T_integ_filt, vars = c("health_status", "T_clusters", exhausted_cyt_genes2)) %>%
  reframe(across(where(is.numeric), scale), health_status, T_clusters) %>%
  group_by(health_status, cluster = T_clusters) %>%
  reframe(across(where(is.numeric), mean)) %>% 
  reshape2::melt(variable.name = "gene") %>% 
  mutate(health_status = factor(health_status, c("Control", "CG")),
         cluster = factor(cluster, levels(T_integ_filt$T_clusters))) %>% 
  ggplot() +
  geom_rect(data = data.frame(cluster = factor(levels(T_integ_filt$T_clusters))),
            aes(ymin = length(exhausted_cyt_genes2) + 0.6, 
                ymax = length(exhausted_cyt_genes2) + 1.1, 
                xmin = 0.5, xmax = 2.5, fill = cluster), show.legend = F) +
  scale_fill_manual(values = Tcolrs) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(health_status, gene, fill = value), color = "gray80") +
  geom_point(data = subset(T_p, p_val_adj <= 0.05), aes(health_status, gene, shape = ""), 
             color = "black", fill = "white") +
  scale_shape_manual(values = 21) +
  scale_fill_gradientn(colors = c("blue3", "white", "red3"),
                       values = scales::rescale(c(-0.5, 0, 2)),
                       limits = c(-0.5, 2),
                       breaks = c(-0.5, 0, 1, 2),
                       oob = scales::squish,
                       name = "Z-score") +
  scale_x_discrete(expand = c(0,0)) +
  scale_y_discrete(expand = c(0,0), limits = rev) +
  facet_grid(~cluster) + 
  coord_cartesian(clip = "off") +
  guides(shape = guide_legend(title = "P-adj \u2264 0.05", order = 2),
         fill = guide_colorbar(order = 1)) +
  labs(x = "", y = "") +
  ggpubr::theme_pubr(legend = "right") + 
  theme(axis.text.y = element_text(face = "italic"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(),
        strip.text = element_text(angle = 0, vjust = 0, hjust = 0.5),
        strip.clip = "off",
        panel.spacing = unit(3, "pt"))
dev.off()

## Figure 6F ==============================================================
CD4_p <- CD4_degs_cg_each_cluster %>% 
  filter(gene %in% exhausted_cyt_genes2 &
           p_val_adj <= 0.05) %>% 
  mutate(health_status = "CG", 
         cluster = factor(cluster, levels(CD4$CD4_clusters)))


cairo_pdf("plots/CD4_activation_across_clusters.pdf", 6, 3)
FetchData(CD4, vars = c("health_status", "CD4_clusters", exhausted_cyt_genes2)) %>%
  reframe(across(where(is.numeric), scale), health_status, CD4_clusters) %>%
  group_by(health_status, cluster = CD4_clusters) %>%
  reframe(across(where(is.numeric), mean)) %>% 
  reshape2::melt(variable.name = "gene") %>% 
  mutate(health_status = factor(health_status, c("Control", "CG")),
         cluster = factor(cluster, levels(CD4$CD4_clusters))) %>% 
  ggplot() +
  geom_rect(data = data.frame(cluster = factor(levels(CD4$CD4_clusters))),
            aes(ymin = length(exhausted_cyt_genes2) + 0.6, 
                ymax = length(exhausted_cyt_genes2) + 1.1, 
                xmin = 0.5, xmax = 2.5, fill = cluster), show.legend = F) +
  scale_fill_manual(values = CD4colrs) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(health_status, gene, fill = value), color = "gray80") +
  geom_point(data = subset(CD4_p, p_val_adj <= 0.05), aes(health_status, gene, shape = ""), 
             color = "black", fill = "white") +
  scale_shape_manual(values = 21) +
  scale_fill_gradientn(colors = c("blue3", "white", "red3"),
                       values = scales::rescale(c(-0.5, 0, 2)),
                       limits = c(-0.5, 2),
                       breaks = c(-0.5, 0, 1, 2),
                       oob = scales::squish,
                       name = "Z-score") +
  scale_x_discrete(expand = c(0,0)) +
  scale_y_discrete(expand = c(0,0), limits = rev) +
  facet_grid(~cluster) + 
  coord_cartesian(clip = "off") +
  guides(shape = guide_legend(title = "P-adj \u2264 0.05", order = 2),
         fill = guide_colorbar(order = 1)) +
  labs(x = "", y = "") +
  ggpubr::theme_pubr(legend = "right") + 
  theme(axis.text.y = element_text(face = "italic"),
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
        strip.background = element_blank(),
        strip.text = element_text(angle = 0, vjust = 0, hjust = 0.5),
        strip.clip = "off",
        panel.spacing = unit(3, "pt"))
dev.off()

## Figure 6G ==============================================================
CD4_degs_cg_each_cluster[CD4_degs_cg_each_cluster$gene %in% c("IL5", "IL13"),]

# Th2 cytokines (IL5, IL13)
cairo_pdf("plots/other_targets_MAIN_IL5.IL13_CD4_v.pdf", width = 3, height = 4)
subset(CD4, CD4_clusters == "Th2") %>% 
  MW_violin_signif(c("IL5", "IL13"),
                   signif_df = CD4_degs_cg_each_cluster,
                   facet.by = "CD4_clusters")
dev.off()

## Figure 6H ==============================================================
j_cl <- T_degs_cg_each_cluster %>%  # clusters with significance
  filter(gene == "JAK3" & p_val_adj <= 0.05) %>% .$cluster

cairo_pdf("plots/other_targets_MAIN_JAK3_T_v.pdf", width = 12, height = 3)
subset(T_integ_filt, T_clusters %in% j_cl) %>% 
  MW_violin_signif("JAK3",
                   signif_df = T_degs_cg_each_cluster,
                   facet.by = "T_clusters")
dev.off()

## Figure 6I ==============================================================
j_cl_4 <- CD4_degs_cg_each_cluster %>% # CD4 clusters with signficance
  filter(gene == "JAK3" & p_val_adj <= 0.05) %>% .$cluster

cairo_pdf("plots/other_targets_MAIN_JAK3_CD4_v.pdf", width = 8, height = 3)
subset(CD4, CD4_clusters %in% j_cl_4) %>% 
  MW_violin_signif("JAK3",
                   signif_df = CD4_degs_cg_each_cluster,
                   facet.by = "CD4_clusters")
dev.off()


## Figure 6J ==============================================================
T_cell_itgs <- T_degs_cg_each_cluster[grep("^ITG", T_degs_cg_each_cluster$gene),] %>% 
  filter(p_val_adj <= 0.05) %>% mutate(cluster = factor(cluster, levels(T_integ_filt$T_clusters)))

A4 <- T_cell_itgs[grep("ITGA4", T_cell_itgs$gene),]

# A4 only across T cell clusters
cairo_pdf("plots/ITG_expression_across_T_clusters.pdf", 12, 3)
FetchData(T_integ_filt,
          vars = c("T_clusters", "health_status", "ITGA4")) %>% 
  filter(T_clusters %in% A4$cluster) %>% 
  reshape2::melt(id.vars = c("health_status", "T_clusters"), variable.name = "gene") %>%
  mutate(health_status = factor(health_status, c("Control", "CG")),
         cluster = factor(T_clusters, levels = levels(T_integ_filt$T_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  geom_text(data = A4,
            aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_wrap(~cluster, nrow = 1) +
  labs(y = expression(paste(italic("ITGA4"), " Expression")), x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = rel(1.2)))
dev.off()

## Figure 6K ==============================================================

# INTEGRIN
A4_CD4 <- CD4_degs_cg_each_cluster[grep("ITGA4", CD4_degs_cg_each_cluster$gene),] %>% 
  filter(p_val_adj <= 0.05) %>% mutate(cluster = factor(cluster, levels(CD4$CD4_clusters)))

# CD4 integrins
cairo_pdf("plots/ITG_expression_across_CD4_clusters.pdf", 8, 3)
FetchData(CD4,
          vars = c("CD4_clusters", "health_status", "ITGA4")) %>% 
  filter(CD4_clusters %in% A4_CD4$cluster) %>% 
  reshape2::melt(id.vars = c("health_status", "CD4_clusters"), variable.name = "gene") %>%
  mutate(health_status = factor(health_status, c("Control", "CG")),
         cluster = factor(CD4_clusters, levels = levels(CD4$CD4_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  geom_text(data = A4_CD4,
            aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_wrap(~cluster, nrow = 1) +
  labs(y = expression(paste(italic("ITGA4"), " Expression")), x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = rel(1.2)))
dev.off()

## Figure 6L ==============================================================
# MADCAM1
MADCAM <- DEG_unsorted[grep("MADCAM", DEG_unsorted$gene),]

pdf("plots/MADCAM_Endothelium.pdf", 3, 3)
FetchData(combined_integrated,  
          vars = c("MADCAM1", "CD45_health_status", "clusters_combined")) %>% 
  filter(clusters_combined == "Endothelium" & 
           CD45_health_status %in% c("Unsorted_CG", "Unsorted_Control")) %>% 
  mutate(health_status = str_remove(CD45_health_status, "Unsorted_"),
         health_status = factor(health_status, levels = c("Control", "CG"))) %>% 
  ggplot(aes(health_status, MADCAM1)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  geom_text(data = MADCAM,
            aes(x = 1.5, y = 1, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  labs(y = expression(paste(italic("MADCAM1"), " Expression")), x = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" =  "gray75"))+
  scale_y_continuous(expand = c(0, 0)) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text = element_text(face = "italic", size = rel(1.2)))
dev.off()

# PROCEED TO NEXT SCRIPT ("CG-11-supp-figures.R") for Supplemental Figure generation
# 
# 
