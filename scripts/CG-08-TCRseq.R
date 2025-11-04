source("scripts/CG-00-utils.R")

# read files in ########################

T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
CD4 <- readRDS("rda/new_CD4_subclustering.rds")

valid_barcodes <- Cells(T_integ_filt)

# file setup for reading in data
files <- c(paste0("CG", c(1:8, 11, 12)), paste0("CG-", c("CS-CD45", "DS-CD45", "DS-fresh")),
           paste0(c("D2", "E", "F", "G"), "-total"),
           paste0(c("D2", "E", "F", "G"), "-CD45"),
           paste0("Ctrl", 4:6), 
           paste0("Ctrl", 4:6, "-CD45"))


names <- c("total_A", "CD45_A", "total_h1", "CD45_h1", "total_h2", "CD45_h2",
           "total_h3", 
           paste0("CD45_", c("h3", "Apost", "B", "C", "D")), "total_D",
           paste0("total_", c("D2", "E", "F", "G")),
           paste0("CD45_", c("D2", "E", "F", "G")),
           paste0("total_h", 4:6),
           paste0("CD45_h", 4:6))


files_names <- data.frame(files, names)

files_names <- files_names %>% 
  filter(str_detect(files_names$names, "CD45"))

# Read in T cell info for all samples with TCR libraries #####################################
for(i in 1:nrow(files_names)){
  x <- read_tcrs(files_names$files[i], prefix = files_names$names[i],
                 valid_barcodes, filter = T)
  assign(paste0("Tcr_", files_names$names[i]), x)
  print(paste("Created TCR", files_names$names[i], i, "/", nrow(files_names)))
}

# Summarise and combine into a dataframe
TCRs <- data.frame()
for(item in ls(pattern = "Tcr_")) {
  TCRs <- rbind(TCRs, summarize_tcr_by_cell(get(item)))
}

TCRs$sample <- str_extract(gsub("-", "_", TCRs$Cell) , "[^_]*_[^_]{1,}")
table(TCRs$sample) #check naming worked

write.csv(TCRs, file = "output excel/TCRs_clonotypes_combined.csv", row.names = F)

dfTCR <- left_join(rownames_to_column(T_integ_filt@meta.data, var = "Cell"),
                   TCRs[,c("Cell", "Clonotype")], by = "Cell")

#Adding in number of clones
dfTCR <- dfTCR %>% 
  group_by(Clonotype) %>% 
  mutate(CloneFrequency = length(Clonotype),
         CloneFrequency = ifelse(is.na(Clonotype), NA, CloneFrequency))

#Adding TCR data to Seurat object(s) ####################################
if(all(dfTCR$Cell == colnames(T_integ_filt))){ # make sure cells match){ 
  T_integ_filt$Clonotype <- dfTCR$Clonotype
  T_integ_filt$CloneFrequency <- dfTCR$CloneFrequency
}

# add TCR data to CD4 objects
CD4$Clonotype <- dfTCR$Clonotype[match(colnames(CD4), dfTCR$Cell)]
CD4$CloneFrequency <- CD4@meta.data %>% 
  group_by(Clonotype) %>% 
  mutate(CloneFrequency = ifelse(is.na(Clonotype), NA, length(Clonotype))) %>% 
  .$CloneFrequency

saveRDS(T_integ_filt, "rda/new_T_subclustered.rds")
saveRDS(CD4, "rda/new_CD4_subclustering.rds")

## random downsampling (supplement) ==================================================
samplesize <- TCRs %>%
  group_by(sample) %>%
  summarise(size = n()) %>%
  mutate(health_status = ifelse(str_detect(sample, "h"), "Control", "CG")) %>% 
  filter(health_status == "CG") %>%
  arrange(size) %>% .$size %>% .[2] # second lowest sample

set.seed(424880) # consistent sampling
ds_TCRs <- TCRs %>%
  group_by(sample) %>%
  slice_sample(n = samplesize)

write.csv(ds_TCRs, file = "output excel/TCRs_clonotypes_combined_DOWNSAMPLED.csv", row.names = F)


# A vs Apost Shared TCRs #############################################################################

# # # #
pat_A_TCRs <- rbind(Tcr_CD45_A, Tcr_CD45_Apost)
dfTCR_a <- summarize_tcr_by_cell(pat_A_TCRs)
dfTCR_a$Clonotype <- str_remove(dfTCR_a$Clonotype, "CD45_A_")

T_integ_filt$ClonotypeA <- dfTCR_a$Clonotype[match(colnames(T_integ_filt), dfTCR_a$Cell)]
T_integ_filt$CloneFrequencyA <- T_integ_filt@meta.data %>% 
  group_by(ClonotypeA) %>% 
  mutate(CloneFrequencyA = ifelse(is.na(ClonotypeA), 
                                  NA, length(ClonotypeA))) %>% .$CloneFrequencyA

# shared clones
shared_clones <- T_integ_filt@meta.data %>% 
  filter(CloneFrequencyA > 1) %>% 
  group_by(ClonotypeA) %>% 
  summarise(size = length(unique(sample))) %>% 
  filter(size > 1) %>% .$ClonotypeA

# Clones shared in each sample:
per_sample_shared_clones_df <- T_integ_filt@meta.data %>% 
  filter(sample %in% c("CD45_A", "CD45_Apost") & ClonotypeA %in% shared_clones) %>% 
  group_by(sample, ClonotypeA) %>% 
  summarise(size = n())

T_integ_filt$ClonotypeA_perSample <- left_join(T_integ_filt@meta.data[,c("sample", "ClonotypeA")],
                                               per_sample_shared_clones_df, by = c("sample", "ClonotypeA")) %>%
  .$size

shared_expnd_df_A <- T_integ_filt@meta.data %>% 
  filter(sample %in% c("CD45_A", "CD45_Apost")) %>% 
  mutate(A_sharing = case_when(ClonotypeA %in% shared_clones & ClonotypeA_perSample > 1 ~ "Shared & Expanded",
                               ClonotypeA %in% shared_clones & ClonotypeA_perSample == 1 ~ "Shared",
                               !ClonotypeA %in% shared_clones & CloneFrequencyA > 1 ~ "Expanded",
                               CloneFrequencyA == 1 ~ "Not"),
         A_sharing = factor(A_sharing, 
                            levels = c("Shared & Expanded", "Expanded", "Shared", "Not"))) %>%
  group_by(sample, A_sharing) %>% 
  summarise(Tcells_per_clone_sample = length(unique(ClonotypeA)))





## Alluvial (figure 6) -------------------------------------------------------------

t_cluster_ids <- levels(T_integ_filt$T_clusters)
alluvial_df <- expand.grid(t_cluster_ids, t_cluster_ids, c("Pre", "Post"))
colnames(alluvial_df) <- c("PreCluster", "PostCluster", "CountTimepoint")
alluvial_df$Clones <- NA

shared_clonotypes <- T_integ_filt@meta.data %>% 
  filter(ClonotypeA %in% shared_clones) %>% 
  group_by(sample, T_clusters, ClonotypeA) %>% 
  summarise(size = n()) %>% arrange(ClonotypeA)

for (i in 1:nrow(alluvial_df)) {
  precluster <- alluvial_df$PreCluster[i]
  postcluster <- alluvial_df$PostCluster[i]
  
  pre <- subset(shared_clonotypes, sample == "CD45_A" & T_clusters == precluster)
  post <- subset(shared_clonotypes, sample == "CD45_Apost" & T_clusters == postcluster)
  
  clones <- intersect(pre$ClonotypeA, post$ClonotypeA)
  alluvial_df$Clones[i] <- length(clones)
}

alluvial_df$alluvia <- paste0("C_", alluvial_df$PreCluster, "_", alluvial_df$PostCluster)
alluvial_df$CountTimepoint <- factor(alluvial_df$CountTimepoint, 
                                     levels = c("Pre", "Post"))
alluvial_df <- alluvial_df %>% 
  mutate(ClusterID = ifelse(CountTimepoint == "Pre", as.character(PreCluster),
                            as.character(PostCluster)),
         ClusterID = factor(ClusterID, levels(alluvial_df$PreCluster)))

top_clones <- shared_clonotypes %>% 
  group_by(ClonotypeA) %>% 
  summarise(total = sum(size)) %>% 
  filter(total >= 10) %>% arrange(desc(total)) %>% .$ClonotypeA


# SAVE ##############


save(shared_expnd_df_A, alluvial_df, 
     shared_clonotypes, top_clones, top_clone_chains,
     file = "rda/TCR_patient_A.RData")


# chains of top clones: ======================
df_top_clones <- dfTCR_a %>% 
  filter(Clonotype %in% top_clones)

top_clone_chains <- data.frame(Clonotype = 1:nrow(df_top_clones))
for(i in 1:nrow(df_top_clones)){
  top_clone_chains$Clonotype[i] <- df_top_clones$Clonotype[i]
  Chain1 <- df_top_clones$Chain1[i]
  Chain2 <- df_top_clones$Chain2[i]
  
  if(startsWith(Chain1, "TRA")){
    AChains <- unlist(str_split(Chain1, "_"))
    Va <- str_remove(AChains[1], "TRA:")
    VaJa <- paste(Va, AChains[2])
    top_clone_chains$TRA_chain[i] <- VaJa
    
    if(is.na(nchar(Chain2))){
      top_clone_chains$TRB_chain[i] <- NA
    } else if(startsWith(Chain2, "TRB")){
      BChains <- unlist(str_split(Chain2, "_"))
      Vb <- str_remove(BChains[1], "TRB:")
      VbJb <- paste(Vb, BChains[2])
      top_clone_chains$TRB_chain[i] <- VbJb
    }
    
  } else if(startsWith(Chain1, "TRB")){
    BChains <- unlist(str_split(Chain1, "_"))
    Vb <- str_remove(BChains[1], "TRB:")
    VbJb <- paste(Vb, BChains[2])
    top_clone_chains$TRB_chain[i] <- VbJb
    
    if(is.na(nchar(Chain2))){
      top_clone_chains$TRA_chain[i] <- NA
    } else if(startsWith(Chain2, "TRA")){
      AChains <- unlist(str_split(Chain2, "_"))
      Va <- str_remove(AChains[1], "TRA:")
      VaJa <- paste(Va, AChains[2])
      top_clone_chains$TRA_chain[i] <- VaJa
    }
  }
  
}
top_clone_chains$AB <- paste(top_clone_chains$TRA_chain, top_clone_chains$TRB_chain)

table(top_clone_chains$AB, top_clone_chains$Clonotype)

top_clone_chains %>% 
  group_by(Clonotype, AB) %>% 
  summarise(chain_size = n()) %>% 
  group_by(Clonotype) %>% 
  summarise(chains = AB[which.max(chain_size)]) %>% 
  mutate(Clonotype = factor(Clonotype, levels = top_clones)) %>% 
  arrange(Clonotype)

# Clonotype chains                       
# 1 clone3    TRAV17 TRAJ45 TRBV30 TRBJ2-1 
# 2 clone133  TRAV1-2 TRAJ30 TRBV9 TRBJ2-5 
# 3 clone413  TRAV8-3 TRAJ13 TRBV19 TRBJ1-3
# 4 clone281  TRAV19 TRAJ35 TRBV9 TRBJ2-3  


# PROCEED TO NEXT SCRIPT ("CG-09-shared-expanded-TCRS.R") for SHARED T cell Clonotype analysis
# 
# 
