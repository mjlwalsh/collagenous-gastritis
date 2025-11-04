source("scripts/CG-00-utils.R")

# read files in ########################

## Seurat objects ######################
combined_integrated <- readRDS(file = "rda/new_combined_integrated.rds")
combined_unsort <- readRDS("rda/new_combined_unsorted.rds")
combined_cd45 <- readRDS("rda/new_combined_cd45-sorted.rds")


T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
CD4 <- readRDS("rda/new_CD4_subclustering.rds") 

## Spreadsheets and objects ###############
# (created in "CG-02-cluster-identities.R"):
# Percentages of cells
load("rda/percentages.RData")
# CD45+ DEGs
DEG_cd45 <- read.csv("output excel/CD45sort_DEG_all_clusters.csv")
# CD45neg DEGs
DEG_cd45_neg <- read.csv("output excel/CD45_negative_DEG_all_clusters.csv")

# (created in "CG-03-fresh.v.frozen_correlations.R"):
# Fresh vs. frozen correlation objects
load(file = "rda/fresh.frozen.correlations.RData")

# (created in "CG-06-T-cell_subclustering.R"):
PatientA_Tcell_degs_each_cluster <- read.csv("output excel/Tcell_steroids_across_clusters.csv")

# Created in "CG-07-CD4_subclustering":
# CD4 DEGs
CD4_degs_cg_each_cluster <- read.csv("output excel/CD4_DEGs_eachcluster_ctrl_v_CG.csv")

# (created in "CG-08-TCRseq.R"):
# Down-sampled TCRs
ds_TCRs <- read.csv("output excel/TCRs_clonotypes_combined_DOWNSAMPLED.csv")

# Created in "CG-09-shared-expanded-TCRS.R"
load("rda/TCRs_shared_expanded.RData")

# Remove doublets from combined integrated ##########
ci_no_doublets <- subset(combined_integrated, clusters_combined != "Doublets")
ci_no_doublets$clusters_combined <- droplevels(ci_no_doublets$clusters_combined)
ci_no_doublets$clusters_detailed <- droplevels(ci_no_doublets$clusters_detailed)

# colors  ==========================================================
colors_unsort <- c("CD8" = "#72ADE4", "CD4" = "#557399","gd T" = "#B13F79", 
                   "IgA+ Plasma" = "#8C5C3D", "B" = "#CB8043", "NK"= "#77307A",
                   "Mast" = "#7DE3E5", "Macrophage"= "#AC69EF","Neutrophil" = "#d0acf4",
                   "Cycling" = "#008a08", "Chief" = "#E27CE5", "Foveolar" = "#DDA371",
                   "Mucus (MUC6+)" = "#C253A0", "Tuft" = "#ff4bb2", "Parietal" = "#BCB94E",
                   "P/D1"  = "#7870D4", "ECL" = "#e39308",
                   "Endothelium" = "#a61c48", "Fibroblast" = "#D37B6E", 
                   "Smooth muscle" = "#E146B5", "Mucosal Glia" = "#1c8e5a", 
                   "Schwann" = "#7abcb4", "Doublets" = "gray70") 

colors_cd45 <- c("CD8" = "#72ADE4", "CD4" = "#557399","gd T" = "#B13F79", 
                 "IgA+ Plasma" = "#8C5C3D", "B" = "#CB8043", "NK"= "#77307A",
                 "Mast" = "#7DE3E5", "Macrophage"= "#AC69EF","DC"= "#bb1cf4",
                 "Cycling" = "#008a08", "Chief/Mucus" = "#ff4bb2", 
                 "P/D1"  = "#7870D4", "ECL" = "#e39308",
                 "Endothelium" = "#a61c48", "Fibroblast" = "#D37B6E", 
                 "Cycling fibroblast" = "#7ABCB4") 

col_pats <- c(RColorBrewer::brewer.pal(6, "YlOrRd"), RColorBrewer::brewer.pal(6, "Greys")) %>% 
  setNames(c("A", "D", "D2", "E", "F", "G", paste0("H", 1:6)))

Tcolrs <- c("Trm CD8" = "#3A7ABE", "IFNG+ CD8" =  "#57a9be", "Granzyme+ CTL" =  "#d3beeb", 
            "\u03b3\u03b4" = "#84661d", "LTB+ CD4" = "#F16667", "CTLA4+ CD4" = "#ba0101",
            "Cycling" = "#B2D097")

CD4colrs <- c("Naive CD4" = "#A6CEE3", "CD4 Tem" = "#1F78B4",
              "Th17/Tem" =  "#E6AB02", "Cytotoxic CD4" = "#1B9E77", 
              "Th1" = "#b0155f", "Th2" = "#D000FF", "Treg" = "#F9BCBC",
              "Activated Treg" = "#F54F4F", "Cycling CD4" = "#B2DF8A")


# Figure S1 #####################################################
## S1A ===========================================================================

png("plots/Fresh.v.Frozen/UMAP_unsorted.png", width = 6, height = 6, units = "in",res = 400)
DimPlot(combined_unsort, group.by = "unsort_clusters") +
  scale_color_manual(values = colors_unsort) +
  guides(color = guide_legend(ncol = 1)) +
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank())
dev.off()

## S1B ===========================================================
png("plots/Fresh.v.Frozen/UMAP_cd45_sort.png", width = 6, height = 6, units = "in",res = 400)
DimPlot(combined_cd45, group.by = "cd45_clusters") +
  scale_color_manual(values = colors_cd45) +
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank())
dev.off()

## S1C ==================================================
png("plots/Fresh.v.Frozen/combined_correlation.png", width = 10, height = 10, units = "in", res = 500)
avgs_combined_long %>% 
  select(-name) %>% 
  pivot_wider(names_from = "CD45") %>%
  filter(cluster %in% cd45_pos_cl) %>% 
  mutate(cluster = factor(cluster, levels(combined_integrated$clusters_combined)),
         diff = Fresh - Frozen,
         lab = ifelse(abs(diff) > 40 , gene, NA)) %>%
  ggplot(aes(Fresh, Frozen)) +
  geom_point() +
  geom_abline(slope = 1, lty = 2)+ 
  ggpubr::stat_cor(aes(label = after_stat(r.label))) +
  ggrepel::geom_text_repel(aes(label = lab), max.overlaps = Inf) + 
  xlim(c(0, 400)) + ylim(c(0, 400)) +
  labs(x = "Fresh (Average expression per gene)", 
       y = "Frozen (Average expression per gene)",
       title = "All samples",
       subtitle = "Fresh vs. Frozen") +
  facet_wrap(~cluster) +
  theme_bw(base_size = 15) +
  theme(strip.background = element_blank(),
        plot.title = element_text(hjust = 0.5),
        plot.subtitle = element_text(hjust = 0.5),
        aspect.ratio = 1)
dev.off()

## S1D ==================================================

# colored by sample
png("plots/Fresh.v.Frozen/correlation_coefficients.png", width = 10, height = 5, units = "in", res = 500)
cor_df %>% 
  mutate(sample = str_to_upper(sample),
         cluster = factor(cluster, levels(combined_integrated$clusters_combined))) %>% 
  # filter(sample %in% c("G", "h3")) %>% 
  ggplot(aes(cluster, cor)) +
  geom_col(aes(fill = sample), position = position_dodge(preserve = "single")) +
  scale_fill_manual(values = col_pats) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  labs(x = "", y= "Pearson correlation coefficient (R)", fill = "Sample") + 
  ggpubr::theme_pubr() +
  guides(fill = guide_legend(nrow = 2, byrow = T))
dev.off()

## S1E ==================================================
# PCA plot  CD45negative
p.cd45neg <- plotPCA(vsd_cd45_neg, intgroup = "name", returnData = T) %>% 
  mutate(health = ifelse(str_detect(name, "_h"), "Control", "CG"),
         sorted = ifelse(str_detect(name, "CD45"), "CD45-sort", "Unsorted"),
         same_sample = str_to_title(str_remove(name, "(CD45|total)_"))) %>%
  ggplot(aes(PC1, PC2)) +
  geom_point(aes(shape = sorted, color = health)) +
  ggrepel::geom_text_repel(aes(label = same_sample), size = 5) +
  scale_color_manual(values = c("CG" = "red3", "Control" = "gray70"), name = "Health") +
  scale_shape_manual(values = c("CD45-sort" = 1, "Unsorted" = 19)) +
  labs(shape = "", title = "CD45-negative clusters/samples") +
  ggpubr::theme_pubr(legend = "right", base_size = 15) +
  theme(panel.border = element_rect(color = "black", fill = NA),
        aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_text(hjust = 0.5))

# PCA plot CD45 positive
p.cd45.only <- plotPCA(vsd_cd45.only, intgroup = "name", returnData = T) %>% 
  mutate(health = ifelse(str_detect(name, "_h"), "Control", "CG"),
         sorted = ifelse(str_detect(name, "CD45"), "CD45-sort", "Unsorted"),
         same_sample = str_to_title(str_remove(name, "(CD45|total)_"))) %>%
  ggplot(aes(PC1, PC2)) +
  geom_point(aes(shape = sorted, color = health)) +
  ggrepel::geom_text_repel(aes(label = same_sample), size = 5) +
  scale_color_manual(values = c("CG" = "red3", "Control" = "gray70"), name = "Health") +
  scale_shape_manual(values = c("CD45-sort" = 1, "Unsorted" = 19)) +
  labs(shape = "", title = "CD45-positive clusters (sorted samples)") +
  ggpubr::theme_pubr(legend = "right", base_size = 15) +
  theme(panel.border = element_rect(color = "black", fill = NA),
        aspect.ratio = 1, 
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_text(hjust = 0.5))

# all plots together
png("plots/Fresh.v.Frozen/PCA_plot_cd45_pos_neg_pseudobulk.png", width = 12, height = 10, 
    units = "in", res = 300)
gridExtra::grid.arrange(grobs = list(p.cd45neg, p.cd45.only), nrow = 1)
dev.off()

# Figure S2 #####################################################

## S2A =======================================================
# UMAP including doublets (NO cluster labels)
png("plots/total_UMAP_detailed_w.Doublets_NOlabels.png", height = 6, width = 6, res = 500, units = "in")
DimPlot(combined_integrated, group.by = "clusters_detailed", label = F) +
  scale_color_manual(values = colors_detailed) +
  ggpubr::theme_pubr(base_size = 20, legend = "none") + 
  theme(aspect.ratio = 1,
        axis.ticks = element_blank(),
        axis.text = element_blank(),
        plot.title = element_blank())
dev.off()

## S2B ========================================================
# Violin detailed clusters (including doublets)
png("plots/total_violin_combined_w.Doublets.png", height = 10, width = 12, res = 500, units = "in")
MW_stacked_violin(combined_integrated, c("CD8A", "GZMK",  "TIGIT",
                                         "CD4", "CTLA4", "TRDV1", "MKI67",
                                         "IGHA1", "JUN", "MS4A1", "PRF1", 
                                         "CPA3", "HLA-DRA", "CSF3R",
                                         "PGA5", "MT1G", "MUC5AC", "CA2", "TUBB", "MUC6",
                                         "ATP4B", "GHRL", "CHGA", "POU2F3",
                                         "VWF", "CA4", "SELP",
                                         "COL3A1", "MYL9",
                                         "NFIA", "MPZ"), 
                  ident = "clusters_detailed", 
                  colrs = colors_detailed, 
                  x.label = 1.2,
                  aspect.ratio = 10/12 * 0.05) +
  scale_x_discrete(labels = c("gd T" = "\u03b3\u03b4 T"))+
  theme(axis.text = element_text(color = "black"),
        axis.ticks.x = element_line(color = "black"))
dev.off()


# Figure S3 #####################################################

## S3A ==========================================
# significant changes in percentages 
uns_p <- unsorted_perc %>% 
  group_by(cluster) %>% 
  rstatix::wilcox_test(value ~ health_status) %>% 
  rstatix::add_y_position() %>% 
  mutate(padj = p.adjust(p, method = "BH")) %>% 
  arrange(p)

# cd45 neg clusters
cd45_neg_clusters <- levels(ci_no_doublets$clusters_combined)[11:23]

pdf("plots/unsorted_cd45Neg_barplot.pdf", height = 3, width = 14)
unsorted_perc %>% 
  mutate(cluster = factor(cluster, levels = levels(ci_no_doublets$clusters_combined))) %>% 
  filter(cluster %in% cd45_neg_clusters) %>% 
  ggplot(aes(cluster, value, group = health_status)) +
  stat_summary(geom = "bar", fun = mean, aes(fill = health_status), color = "black", position = position_dodge(width = 0.9), width = 0.75,) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2, position = position_dodge(width = 0.9)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, jitter.height = 0, jitter.width = 0.1), aes(fill = health_status)) +
  geom_text(data = subset(uns_p, p <= 0.05 & cluster %in% cd45_neg_clusters),
            aes(cluster, y.position, label = signif(p, 2)), inherit.aes = F) + 
  scale_y_continuous(expand = c(0,0), limits = c(0, NA)) +
  scale_fill_manual(values = c("Gray60", "red3")) +
  coord_cartesian(clip = "off") +
  ggpubr::theme_pubr(legend = "none") +
  labs(x = "", y = "% of unsorted sample")
dev.off()

## S3B =====================================

cd45_p <- combined_cd45_perc %>% 
  group_by(cluster) %>% 
  rstatix::wilcox_test(perc ~ health_status) %>% 
  rstatix::add_y_position() %>% 
  mutate(padj = p.adjust(p, method = "BH")) %>% 
  arrange(p)

pdf("plots/cd45posCells_combined_barplot.pdf", height = 3, width = 14)
combined_cd45_perc %>% 
  mutate(cluster = factor(cluster, levels = levels(ci_no_doublets$clusters_combined))) %>% 
  filter(!cluster %in% cd45_neg_clusters) %>% 
  ggplot(aes(cluster, perc, group = health_status)) +
  stat_summary(geom = "bar", fun = mean, aes(fill = health_status), color = "black", position = position_dodge(width = 0.9), width = 0.75,) +
  stat_summary(geom = "errorbar", fun.data = mean_se, width = 0.2, position = position_dodge(width = 0.9)) +
  geom_point(position = position_jitterdodge(dodge.width = 0.9, jitter.height = 0, jitter.width = 0.1, seed = 2),
             aes(fill = health_status)) +
  geom_text(data = subset(cd45_p, p <= 0.1),
            aes(cluster, y.position, label = signif(p, 2)), inherit.aes = F) + 
  scale_y_continuous(expand = c(0,0), limits = c(0, NA)) +
  scale_fill_manual(values = c("Gray60", "red3")) +
  coord_cartesian(clip = "off") +
  ggpubr::theme_pubr(legend = "none") +
  labs(x = "", y = "% of sample (CD45 + unsorted)")
dev.off()

# Figure S8 ######################################################

## S8A ===================================================
# Faceted expansion UMAPs
png("plots/TCR_expansion_umap_Tcells_facet.png", 6, 6, units = "in", res = 500)
MW_TCR_expansion_UMAP(T_integ_filt, facet = T)
dev.off()

## S8B ==========================================
pat_levels <- c(paste0("h", 1:6), 
                "A", "Apost", "B", "C", "D", "D2", "E", "F", "G")

# expansion dotplot TCR
pdf("plots/TCR_expansion_dotplot.pdf", width = 8, height = 4.5)
TCRs %>%
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  #filter(size > 1) %>% 
  mutate(sample = str_remove(sample, "CD45_"),
         sample = factor(sample, pat_levels)) %>% 
  ggplot(aes(sample, size)) +
  geom_count(data = ~subset(., size >1), aes(color = size)) +
  scale_color_gradient(low = "lightsteelblue2", high = "steelblue4", name = "Clonotype\nSize (Cells)",
                       na.value = "black", oob = scales::squish, limits = c(2, 433)) +
  scale_y_continuous(trans = "log2", breaks = c(2, 8, 64, 512)) +
  guides(color = guide_colorbar(ticks.colour = "black", frame.colour = "black", order = 0)) +
  labs(size = "# Unique\nclonotypes", x = "", y = "# Cells / Clonotype") +
  theme_bw(base_size = 15, base_line_size = 0.4) +
  theme(axis.text = element_text(color = "black"))
dev.off()

## S8C ==========================================
pdf("plots/TCR_expanding_cells_out_of_total_downsampled.pdf", 4, 4)
ds_TCRs %>%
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

pdf("plots/TCR_expanding_clonotypes_out_of_total_downsampled.pdf", 4, 4)
ds_TCRs %>%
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

## S8D ==========================================

# which clusters are are expanding
cairo_pdf("plots/TCR_expanded_clusters.pdf", 5, 6)
MW_stacked_barplot(subset(T_integ_filt, CloneFrequency > 1),
                   "sample", "T_clusters", facet = "CD45",
                   colrs = Tcolrs) 
dev.off()

## S8E =================================================
limit_color <- max(c(share_mat_cg, share_mat_control))

cairo_pdf("plots/TCRs_shared_expanded_CG.pdf", 8, 8)
share_mat_cg %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize)), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  ggtitle("CG T") +
  # annotate(geom = "polygon", x = c(-Inf, Inf, -Inf), y = c(-Inf, Inf, Inf), fill = "white")+ # optional triangle
  annotate(geom = "text", x = 0.5:(nrow(share_mat_cg) - 0.5), y = 1:ncol(share_mat_cg), label = rownames(share_mat_cg),
           hjust = 0.5, size = 4) +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()

cairo_pdf("plots/TCRs_shared_expanded_Control.pdf", 8, 8)
share_mat_control %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize),
                color = ifelse(clonesize %in% c(36, 505), "white", "black")), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color)) +
  #values = scales::rescale(c(0, 50, 100, 150, 180, 250, 300, 500))
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  ggtitle("Control T") +
  ggpubr::theme_pubr(legend = "right") +
  annotate(geom = "text", x = 0.5:(nrow(share_mat_cg) - 0.5), y = 1:ncol(share_mat_cg), label = rownames(share_mat_cg),
           hjust = 0.5, size = 4) +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()

## S8F =================================================
limit_color_ds <- max(c(share_mat_cg_DS, share_mat_control_DS))

cairo_pdf("plots/TCRs_shared_expanded_CG_DOWNSAMPLE.pdf", 8, 8)
share_mat_cg_DS %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize)), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color_ds)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  ggtitle("CG T") +
  # annotate(geom = "polygon", x = c(-Inf, Inf, -Inf), y = c(-Inf, Inf, Inf), fill = "white")+ # optional triangle
  annotate(geom = "text", x = 0.5:(nrow(share_mat_cg) - 0.5), y = 1:ncol(share_mat_cg), label = rownames(share_mat_cg),
           hjust = 0.5, size = 4) +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()

cairo_pdf("plots/TCRs_shared_expanded_Control_DOWNSAMPLE.pdf", 8, 8)
share_mat_control_DS %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize),
                color = ifelse(clonesize %in% c(36, 505), "white", "black")), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color_ds)) +
  #values = scales::rescale(c(0, 50, 100, 150, 180, 250, 300, 500))
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  ggtitle("Control T") +
  ggpubr::theme_pubr(legend = "right") +
  annotate(geom = "text", x = 0.5:(nrow(share_mat_cg) - 0.5), y = 1:ncol(share_mat_cg), label = rownames(share_mat_cg),
           hjust = 0.5, size = 4) +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()

# Figure S9 #####################################################

## S9A =============================================
# Faceted expansion UMAP
png("plots/TCR_expansion_umap_CD4_facet.png", 6, 6, units = "in", res = 500)
MW_TCR_expansion_UMAP(CD4, facet = T)
dev.off()

## S9B =============================================

pdf("plots/TCR_expansion_dotplot_CD4.pdf", width = 7, height = 4.5)
TCRs %>%
  filter(Cell %in% Cells(CD4)) %>% 
  group_by(sample, Clonotype) %>% 
  summarise(size = n()) %>%
  mutate(sample = str_remove(sample, "CD45_"),
         sample = factor(sample, pat_levels)) %>% 
  ggplot(aes(sample, size)) +
  geom_count(data = ~subset(., size >1), aes(color = size)) +
  scale_color_gradient(low = "lightsteelblue2", high = "steelblue4", name = "Clonotype\nSize (Cells)",
                       na.value = "black", oob = scales::squish, limits = c(2, 32)) +
  scale_y_continuous(trans = "log2", breaks = c(2, 8, 32)) +
  guides(color = guide_colorbar(ticks.colour = "black", frame.colour = "black", order = 0)) +
  labs(size = "# Unique\nclonotypes", x = "", y = "# Cells / Clonotype") +
  theme_bw(base_size = 15, base_line_size = 0.4) +
  theme(axis.text = element_text(color = "black"))
dev.off()

## S9C =============================================
# which CD4 clusters are expanding
# filter out cells with fewer than 10 cells per sample
cd4_filt_exp <- names(which(table(subset(CD4, CloneFrequency > 1)$sample) > 10))

cairo_pdf("plots/TCR_expanded_CD4_clusters.pdf", 4, 5)
MW_stacked_barplot(subset(CD4, CloneFrequency > 1 & sample %in% cd4_filt_exp),
                   "sample", "CD4_clusters", facet = "CD45",
                   colrs = CD4colrs) 
dev.off()

## S9D ==============================================

limit_color_cd4 <- max(c(cd4_share_mat_cg, cd4_share_mat_control))

cairo_pdf("plots/TCRs_shared_expanded_CG_CD4.pdf", 8, 8)
cd4_share_mat_cg %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize)), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color_cd4)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  annotate(geom = "text", x = 0.5:(nrow(cd4_share_mat_cg) - 0.5), y = 1:ncol(cd4_share_mat_cg), label = rownames(cd4_share_mat_cg),
           hjust = 0.5, size = 4) +
  ggtitle("CG CD4") +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()

cairo_pdf("plots/TCRs_shared_expanded_Control_CD4.pdf", 8, 8)
cd4_share_mat_control %>% 
  reshape2::melt(value.name = "clonesize") %>%
  rowwise() %>%
  mutate(var3 = paste0(sort(c(Var1, Var2)), collapse = "|")) %>%
  distinct(var3, .keep_all = T) %>% 
  ggplot(aes(x = Var1 , y = Var2, fill = clonesize)) +
  geom_tile(color = "gray70", size = 0.75) +
  geom_text(aes(label = ifelse(clonesize == 0, "", clonesize),
                color = ifelse(clonesize == 20, "white", "black")), size = 7) +
  geom_abline(slope = 1, lty = 2, color = "gray60", linewidth = 0.5) +
  labs(x = "", y = "", fill = "# of expanded\nclonotypes\nshared with\nanother cluster") +
  scale_color_identity() +
  scale_fill_gradientn(colors = c("white", "#89B7E3", "#1973CB", "#7D856A", "#D2931B",
                                  "#DC6E00", "#CC3700"), limits = c(0, limit_color_cd4)) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  annotate(geom = "text", x = 0.5:(nrow(cd4_share_mat_cg) - 0.5), y = 1:ncol(cd4_share_mat_cg), label = rownames(cd4_share_mat_cg),
           hjust = 0.5, size = 4) +
  ggtitle("Control CD4") +
  ggpubr::theme_pubr(legend = "right") +
  coord_cartesian(clip = "off") +
  theme(aspect.ratio = 1,
        axis.line = element_blank(),
        axis.text.x = element_text(angle = 45, vjust = 1, hjust = 1),
        plot.title = element_text(hjust = 0.5),
        axis.ticks = element_blank())
dev.off()


# Figure S10 #####################################################
# T cell activation/exhaustion across clusters
exhausted_cyt_genes2 <- c("CTLA4", "PDCD1", "TIGIT", "HAVCR2", "LAG3",
                          "TNFRSF4","TNFRSF18", "TNFRSF9",  
                          "ENTPD1", "TOX", "GZMK")

T_p_steroids <- PatientA_Tcell_degs_each_cluster %>% # see above for this gene list
  filter(gene %in% exhausted_cyt_genes2 &
           p_val_adj <= 0.05) %>% 
  mutate(sample = "Post",
         cluster = factor(cluster, levels(T_integ_filt$T_clusters)))

cairo_pdf("plots/steroids_Tcell_activation_across_clusters.pdf", 6, 2.7)
FetchData(T_integ_filt, vars = c("sample", "T_clusters", exhausted_cyt_genes2)) %>%
  filter(sample %in% c("CD45_A", "CD45_Apost")) %>% 
  reframe(across(where(is.numeric), scale), sample, T_clusters) %>%
  group_by(sample, cluster = T_clusters) %>%
  reframe(across(where(is.numeric), mean)) %>% 
  reshape2::melt(variable.name = "gene") %>% 
  mutate(sample = str_remove(sample, "CD45_"),
         sample = ifelse(sample == "A", "Pre", "Post"),
         sample = factor(sample, c("Pre", "Post")),
         cluster = factor(cluster, levels(T_integ_filt$T_clusters))) %>% 
  ggplot() +
  geom_rect(data = data.frame(cluster = factor(levels(T_integ_filt$T_clusters))),
            aes(ymin = length(exhausted_cyt_genes2) + 0.6, 
                ymax = length(exhausted_cyt_genes2) + 1.1, 
                xmin = 0.5, xmax = 2.5, fill = cluster), show.legend = F) +
  scale_fill_manual(values = Tcolrs) +
  ggnewscale::new_scale_fill() +
  geom_tile(aes(sample, gene, fill = value), color = "gray80") +
  geom_point(data = subset(T_p_steroids, p_val_adj <= 0.05), aes(sample, gene, shape = ""), 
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


# Figure S11 #####################################################

# genes
jak_stat <- c("TYK2", "JAK1", "JAK2", "JAK3", 
              "STAT1", "STAT2", "STAT3", "STAT4", "STAT5A", "STAT5B", "STAT6")

cytos <- c("IL4", "IL5", "IL13", "IL17A", "IL23A","IFNG", "TNF")

## S11A ======================================================
# cytokines T cells
cairo_pdf("plots/other_targets_cytokines_Tcells.pdf",width = 10, height = 10)
MW_bar_signif(T_integ_filt, cytos,
              signif_df = T_degs_cg_each_cluster,
              facet.by = "T_clusters",
              gene.levels = cytos) + coord_fixed(ratio = 1)
dev.off()


## S11B ======================================================

# cytokines CD4
cairo_pdf("plots/other_targets_cytokines_CD4.pdf", width = 10, height = 10)
MW_bar_signif(CD4, cytos,
                    signif_df = CD4_degs_cg_each_cluster,
                    facet.by = "CD4_clusters",
                    gene.levels = cytos) + coord_fixed(ratio = 1)
dev.off()

## S11C ======================================================
# Macrophage, neutrophil IL1B, IL6
cairo_pdf("plots/other_targets_IL1,IL6_mac_neutr.pdf", height = 3, width = 4)
MW_violin_signif(subset(combined_integrated, 
                        clusters_combined %in% c("Macrophage", "Neutrophil")),
                 c("IL1B", "IL6"), 
                 signif_df = DEG_cd45, 
                 facet.by = "clusters_combined")
dev.off()

## S11D ====================================================
DEG_combined <- rbind(DEG_cd45, DEG_cd45_neg)

# JAK/STAT all cells
cairo_pdf("plots/other_targets_jak.stat_ALL.pdf", width = 20, height = 10)
MW_bar_signif(ci_no_doublets, jak_stat,
              signif_df = DEG_combined,
              facet.by = "clusters_combined",
              gene.levels = jak_stat)
dev.off()

## S11E ============================================================
# JAK/STAT T cells
cairo_pdf("plots/other_targets_jak.stat_Tcells.pdf", width = 10, height = 10)
MW_bar_signif(T_integ_filt, jak_stat,
                    signif_df = T_degs_cg_each_cluster,
                    facet.by = "T_clusters",
                    gene.levels = jak_stat) + coord_fixed(ratio = 1)
dev.off()

## S11F =========================================================
# JAK/STAT CD4
cairo_pdf("plots/other_targets_jak.stat_CD4.pdf", width = 10, height = 10)
MW_bar_signif(CD4, jak_stat,
                   signif_df = CD4_degs_cg_each_cluster,
                   facet.by = "CD4_clusters",
                   gene.levels = jak_stat) + coord_fixed(ratio = 1)
dev.off()

# Figure S12 #####################################################

## S12A ========================================================
T_cell_itgs <- T_degs_cg_each_cluster[grep("^ITG", T_degs_cg_each_cluster$gene),] %>% 
  filter(p_val_adj <= 0.05) %>% mutate(cluster = factor(cluster, levels(T_integ_filt$T_clusters)))

# ITBG1 expression across all clusters
B1 <- T_cell_itgs[grep("ITGB1$", T_cell_itgs$gene),] %>%
  mutate(cluster = factor(cluster, levels(T_integ_filt$T_clusters)))

cairo_pdf("plots/ITGB1_expression_across_T_clusters.pdf", 8, 2)
FetchData(T_integ_filt,
          vars = c("T_clusters", "health_status", "ITGB1")) %>% 
  #filter(T_clusters %in% A4$cluster) %>% 
  reshape2::melt(id.vars = c("health_status", "T_clusters"), variable.name = "gene") %>%
  mutate(health_status = ifelse(health_status == "Control", "H", as.character(health_status)),
         health_status = factor(health_status, c("H", "CG")),
         cluster = factor(T_clusters, levels = levels(T_integ_filt$T_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2, linewidth = 0.4) +
  geom_violin(scale = "width", fill = "transparent", linewidth = 0.4) +
  # geom_text(data = B1,
  #           aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
  #                                              signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene~cluster, scales = "free_y") +
  labs(y = "Normalized Expression", x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.clip = "off")
dev.off()

## S12B ============================================================
# ITGB1
B1_CD4 <- CD4_degs_cg_each_cluster[grep("ITGB1", CD4_degs_cg_each_cluster$gene),] %>% 
  filter(p_val_adj <= 0.05) %>% mutate(cluster = factor(cluster, levels(CD4$CD4_clusters)))

cairo_pdf("plots/ITGB1_expression_across_CD4_clusters.pdf", 8, 2)
FetchData(CD4,
          vars = c("CD4_clusters", "health_status", "ITGB1")) %>% 
  reshape2::melt(id.vars = c("health_status", "CD4_clusters"), variable.name = "gene") %>%
  mutate(health_status = ifelse(health_status == "Control", "H", as.character(health_status)),
         health_status = factor(health_status, c("H", "CG")),
         cluster = factor(CD4_clusters, levels = levels(CD4$CD4_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2, linewidth = 0.4) +
  geom_violin(scale = "width", fill = "transparent", linewidth = 0.4) +
  # geom_text(data = B1_CD4,
  #           aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
  #                                              signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene~cluster, scales = "free_y") +
  labs(y = "Normalized Expression", x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.clip = "off")
dev.off()

## S12C ============================================================
# VCAM1
VCAM <- DEG_unsorted[grep("VCAM", DEG_unsorted$gene),]

pdf("plots/VCAM1_Fibroblasts_endothelium.pdf", 6, 3)
FetchData(combined_integrated,  
          vars = c("VCAM1", "CD45_health_status", "clusters_combined")) %>% 
  filter(clusters_combined %in%  c("Fibroblast", "Endothelium") & 
           CD45_health_status %in% c("Unsorted_CG", "Unsorted_Control")) %>% 
  mutate(health_status = str_remove(CD45_health_status, "Unsorted_"),
         health_status = factor(health_status, levels = c("Control", "CG")),
         cluster = clusters_combined) %>% 
  ggplot(aes(health_status, VCAM1)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2) +
  geom_violin(scale = "width", fill = "transparent") +
  geom_text(data = subset(VCAM, cluster == "Fibroblast"),
            aes(x = 1.5, y = 1, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  labs(y = expression(paste(italic("VCAM1"), " Expression")), x = "") +
  scale_fill_manual(values = c("CG" = "red3", "Control" =  "gray75"))+
  scale_y_continuous(expand = c(0, 0)) +
  annotate(geom = "segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  ggpubr::theme_pubr(legend = "none") + 
  facet_wrap(~cluster, nrow = 1) +
  theme(strip.background = element_blank())
dev.off()


# Figure S13 #####################################################

## S13A =======================================================

# A4 and B7 across all clusters
A4B7 <- T_cell_itgs[grep("ITG(A4|B7)", T_cell_itgs$gene),] %>%
  mutate(cluster = factor(cluster, levels(T_integ_filt$T_clusters)))
cairo_pdf("plots/ITGA4B7_expression_across_T_clusters.pdf", 8, 3)
FetchData(T_integ_filt,
          vars = c("T_clusters", "health_status", "ITGA4", "ITGB7")) %>% 
  #filter(T_clusters %in% A4$cluster) %>% 
  reshape2::melt(id.vars = c("health_status", "T_clusters"), variable.name = "gene") %>%
  mutate(health_status = ifelse(health_status == "Control", "H", as.character(health_status)),
         health_status = factor(health_status, c("H", "CG")),
         cluster = factor(T_clusters, levels = levels(T_integ_filt$T_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2, linewidth = 0.4) +
  geom_violin(scale = "width", fill = "transparent", linewidth = 0.4) +
  geom_text(data = A4B7,
            aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene~cluster, scales = "free_y") +
  labs(y = "Normalized Expression", x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.clip = "off")
dev.off()

## S13B ==========================================================
# A4 and B7 across all clusters
A4B7_4 <- CD4_degs_cg_each_cluster[grep("ITG(A4|B7)", CD4_degs_cg_each_cluster$gene),] %>%
  filter(p_val_adj <= 0.05) %>% 
  mutate(cluster = factor(cluster, levels(CD4$CD4_clusters)))

cairo_pdf("plots/ITGA4B7_expression_across_CD4_clusters.pdf", 8, 3)
FetchData(CD4,
          vars = c("CD4_clusters", "health_status", "ITGA4", "ITGB7")) %>% 
  reshape2::melt(id.vars = c("health_status", "CD4_clusters"), variable.name = "gene") %>%
  mutate(health_status = ifelse(health_status == "Control", "H", as.character(health_status)),
         health_status = factor(health_status, c("H", "CG")),
         cluster = factor(CD4_clusters, levels = levels(CD4$CD4_clusters))) %>% 
  ggplot(aes(health_status, value)) +
  geom_violin(scale = "width", aes(fill = health_status), draw_quantiles = 0.5, lty = 2, linewidth = 0.4) +
  geom_violin(scale = "width", fill = "transparent", linewidth = 0.4) +
  geom_text(data = A4B7_4,
            aes(x = 1.5, y = 3, label = paste0("P: ", signif(p_val_adj, 3), "\nLFC: ",
                                               signif(avg_log2FC, 2))), size = 3) +
  facet_grid(gene~cluster, scales = "free_y") +
  labs(y = "Normalized Expression", x = "") +
  annotate("segment", x = -Inf, xend = -Inf, y = -Inf, yend = Inf) +
  annotate("segment", x = -Inf, xend = Inf, y = -Inf, yend = -Inf) +
  scale_fill_manual(values = c("CG" = "red3", "Control" = "gray75"))+
  scale_y_continuous(expand = c(0, 0 )) +
  ggpubr::theme_pubr(legend = "none") + 
  theme(strip.background = element_blank(),
        strip.text.y.right = element_text(face = "italic", size = rel(1.2), angle = 0),
        strip.clip = "off")
dev.off()