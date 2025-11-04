source("scripts/CG-00-utils.R")
library(DESeq2)

combined_integrated <- readRDS(file = "rda/new_combined_integrated.rds")

avgs <- AverageExpression(combined_integrated,
                          assays = "RNA",
                  group.by = c("sample", "clusters_combined"),
                  ident = "clusters_combined")

avgs <- avgs$RNA

cd45_pos_cl <- c("CD8", "CD4", "gd T", "T (Cycling)", "IgA+ Plasma", "B",
                 "NK", "Mast", "Macrophage")

avgs_long <- avgs %>% 
  as.data.frame() %>%
  rownames_to_column(var = "gene") %>% 
  pivot_longer(!gene) %>% 
  mutate(sample = str_extract(name, "(CD45|total)_[^_]*"),
         cluster = str_extract(name, "[^_]*$"))

# correlation coefficient calcuation ===================
avg_df_cordf <- avgs_long %>% 
  filter(cluster %in% cd45_pos_cl) %>% 
  mutate(same_sample = str_remove_all(sample, 'CD45_|total_')) %>% 
  select(-name)

samples <- setdiff(unique(avg_df_cordf$same_sample), c("Apost", "B", "C"))

cor_df <- data.frame()

for(s in samples){
  
  df <- avg_df_cordf %>% 
    filter(same_sample == s)
  
  # remove any cluster with zero cells from one (or multiple) samples
  tab <- table(df$sample, df$cluster)
  filt_cl <- as.data.frame(tab) %>% 
    filter(Freq == 0) %>% 
    .$Var2
 
  df <- df %>% 
    filter(!cluster %in% filt_cl) %>% 
    pivot_wider(names_from = "sample")
  
  c_df <- df %>% 
    group_by(cluster) %>% 
    rstatix::cor_test(paste0("CD45_", s), paste0("total_", s), 
                      use = "pairwise.complete.obs")
  
  c_df$sample <- s
  
  cor_df <- rbind(cor_df, c_df)
  print(paste0("Done with ", s))
}

# all samples combined ============================

avgs_combined <- AverageExpression(combined_integrated,
                                   assays = "RNA",
                                   group.by = c("CD45", "clusters_combined"),
                                   ident = "clusters_combined")

avgs_combined <- avgs_combined$RNA

avgs_combined_long <- avgs_combined %>% 
  as.data.frame() %>%
  rownames_to_column(var = "gene") %>% 
  pivot_longer(!gene)

avgs_combined_long <- avgs_combined_long %>% 
  mutate(cluster = str_extract(name, "[^_]*$"),
         CD45 = ifelse(str_detect(name, "CD45"), "Frozen", "Fresh"))



# PCA plots ================

### CD45- cells ===========================================
cd45_neg <- combined_integrated[,!combined_integrated$clusters_combined %in% cd45_pos_cl &
                                  combined_integrated$CD45 == "Unsorted"]
# CD45- samples/clusters only
pseudo_comb_cd45neg <- AggregateExpression(cd45_neg,
                                        assays = "RNA", 
                                        group.by = c("sample"),
                                        slot = "counts")

pseudo_comb_cd45neg <- pseudo_comb_cd45neg$RNA

coldata_comb_cd45_neg <- data.frame(name = colnames(pseudo_comb_cd45neg),
                                row.names = colnames(pseudo_comb_cd45neg))

dds_cd45_neg <- DESeqDataSetFromMatrix(countData = pseudo_comb_cd45neg,
                                   colData = coldata_comb_cd45_neg,
                                   design = ~1)

dds_cd45_neg <- DESeq(dds_cd45_neg)

vsd_cd45_neg <- vst(dds_cd45_neg)


### CD45+ cells (and only cd45+ samples) ====================
cd45_pos <- combined_integrated[,combined_integrated$clusters_combined %in% cd45_pos_cl &
                                  combined_integrated$CD45 == "CD45 sort"]

pseudo_comb_cd45.only <- AggregateExpression(cd45_pos,
                                        assays = "RNA", 
                                        group.by = c("sample"),
                                        slot = "counts")

pseudo_comb_cd45.only <- pseudo_comb_cd45.only$RNA

coldata_comb_cd45.only <- data.frame(name = colnames(pseudo_comb_cd45.only),
                                row.names = colnames(pseudo_comb_cd45.only))

dds_cd45.only <- DESeqDataSetFromMatrix(countData = pseudo_comb_cd45.only,
                                   colData = coldata_comb_cd45.only,
                                   design = ~1)

dds_cd45.only <- DESeq(dds_cd45.only)

vsd_cd45.only <- vst(dds_cd45.only)

# SAVE objects for later plotting ######
save(cor_df, avgs_combined_long,
     vsd_cd45_neg, vsd_cd45.only,
     cd45_pos_cl, file = "rda/fresh.frozen.correlations.RData")



# PROCEED TO NEXT SCRIPT ("CG-04-CD45_samples_integration_clustering.R") 
# for CD45-sorted integration and clustering
# 
# 
