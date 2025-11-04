source("scripts/CG-00-utils.R")

# read files in ########################

T_integ_filt <- readRDS("rda/new_T_subclustered.rds")
CD4 <- readRDS("rda/new_CD4_subclustering.rds")

TCRs <- read.csv(file = "output excel/TCRs_clonotypes_combined.csv")
ds_TCRs <- read.csv(file = "output excel/TCRs_clonotypes_combined_DOWNSAMPLED.csv")

# optional downsampling ===================================
# optional downsampling 

for(downsample in c("n", "y")){
  
  if(downsample == "y"){
    TCR_df <- ds_TCRs
  } else{
    TCR_df <- TCRs
  }
  
  TCR_ann <- left_join(TCR_df, 
                       rownames_to_column(T_integ_filt@meta.data, var = "Cell")[,c("Cell", "health_status", "T_clusters")], 
                       by ="Cell")
  
  clonotypesizesCD8 <- TCR_ann %>% 
    group_by(Clonotype ) %>% 
    summarise(CD8size = n())
  
  TCR_ann <- left_join(TCR_ann, clonotypesizesCD8, by = "Clonotype")
  
  sharedclonotypesCD8 <- TCR_ann %>% 
    group_by(Clonotype) %>% 
    summarise(sharedCD8 = length(unique(T_clusters)))
  
  TCR_ann <- left_join(TCR_ann, sharedclonotypesCD8, by = "Clonotype") 
  
  shared_expandedCD8 <- TCR_ann %>% 
    filter(CD8size > 1) %>% 
    filter(sharedCD8 > 1)
  
  # CG
  cg_mat <- Shared_expanded_TCRs(shared_expandedCD8, health = "CG", 
                                       annotation = T_integ_filt@meta.data,
                                       cell_type_col = "T_clusters",
                                       clonotype_col = "Clonotype",
                                       number_mat = T) 
  
  assign(paste0('share_mat_cg', ifelse(downsample == "y", "_DS", "")),
         cg_mat, )
    
  # Controls
  ctrl_mat <- Shared_expanded_TCRs(shared_expandedCD8, health = "Control", T_integ_filt@meta.data,
                                            cell_type_col = "T_clusters",
                                            clonotype_col = "Clonotype",
                                            number_mat = T) 
  assign(paste0('share_mat_control', ifelse(downsample == "y", "_DS", "")),
         ctrl_mat, )  
  
}

# Repeat for CD4s ===========================================
CD4_TCR_ann <- TCRs %>% 
  filter(Cell %in% Cells(CD4)) %>% 
  left_join(rownames_to_column(CD4@meta.data, var = "Cell")[,c("Cell", "health_status", "CD4_clusters")])

clonotypesizesCD4 <- CD4_TCR_ann %>% 
  group_by(Clonotype ) %>% 
  summarise(CD4size = n())

CD4_TCR_ann <- left_join(CD4_TCR_ann, clonotypesizesCD4, by = "Clonotype")

sharedclonotypesCD4 <- CD4_TCR_ann %>% 
  group_by(Clonotype) %>% 
  summarise(sharedCD4 = length(unique(CD4_clusters)))

CD4_TCR_ann <- left_join(CD4_TCR_ann, sharedclonotypesCD4, by = "Clonotype") 

shared_expandedCD4 <- CD4_TCR_ann %>% 
  filter(CD4size > 1) %>% 
  filter(sharedCD4 > 1)

# CG
cd4_share_mat_cg <- Shared_expanded_TCRs(shared_expandedCD4, health = "CG", CD4@meta.data,
                                         cell_type_col = "CD4_clusters",
                                         clonotype_col = "Clonotype",
                                         number_mat = T) 

cd4_share_mat_control <- Shared_expanded_TCRs(shared_expandedCD4, health = "Control", CD4@meta.data,
                                              cell_type_col = "CD4_clusters",
                                              clonotype_col = "Clonotype",
                                              number_mat = T) 

# SAVE #######
save(share_mat_cg, share_mat_cg_DS,
     share_mat_control, share_mat_control_DS,
     cd4_share_mat_cg, cd4_share_mat_control,
     file = "rda/TCRs_shared_expanded.RData")

# PROCEED TO NEXT SCRIPT ("CG-10-figures.R") for Figure generation
# 
# 