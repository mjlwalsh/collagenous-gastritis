source("scripts/CG-00-utils.R")

load("rda/unfiltered_seurat_objects.RData")

# CD45-sorted integration ===============================
# create a list of the CD45 objects
seurat_list_cd45 <- mget(ls(pattern = "CD45_"))

## deal with samples that have few cells ###########################################
# 2 samples have low cells 
sapply(seurat_list_cd45, dim)[2,][sapply(seurat_list_cd45, dim)[2,] < 200] 
# CD45_D2 CD45_h5 
#   98      96 

# we will merge these samples with the closest sample:
# CD45_D2 merged with CD45_D, and CD45_h5 merged with CD45_h4 (both Male controls)

CD45_D_merge <- merge(CD45_D, CD45_D2)
CD45_h4h5 <- merge(CD45_h4, CD45_h5)

# let's remake the seurat_list, which will automatically add the merged ones 
seurat_list_cd45 <- mget(ls(pattern = "CD45_"))
names(seurat_list_cd45)

#we will remove the four individual objects from the seurat list
seurat_list_cd45[["CD45_D"]] <- NULL
seurat_list_cd45[["CD45_D2"]] <- NULL
seurat_list_cd45[["CD45_h4"]] <- NULL
seurat_list_cd45[["CD45_h5"]] <- NULL

# clear up memory by removing objects we don't need
remove(list = ls(pattern = "CD45_"))
## filter ###########################################
# #filter based on mitochondrial cutoff (did some gene filtering from droplet_to_seurat fn)
mito_cutoff <- sapply(seurat_list_cd45, function(x){
  mt_cutoff <- median(x$perc_mito) + 2 * mad(x$perc_mito)})
median(mito_cutoff[-which(names(mito_cutoff) == "CD45_Apost")])
names(mito_cutoff[mito_cutoff > 20]) # samples with perc_mito greater than 20%
# "CD45_Apost" "total_D2"   "total_F"   
mito_cutoff[mito_cutoff > 20] <- 10 #changing mito cutoff of these samples because it is very high
mito_cutoff
# CD45_A   CD45_Apost       CD45_B       CD45_C CD45_D_merge 
# 9.815463    10.000000    13.650645     6.545563     9.045168 
# CD45_E       CD45_F       CD45_G      CD45_h1      CD45_h2 
# 6.422130    10.025186     6.009812     6.939725     8.865355 
# CD45_h3    CD45_h4h5      CD45_h6 
# 10.059077     4.217858     4.817980 

sapply(seurat_list_cd45, dim) # starting dimensions
# CD45_A CD45_Apost CD45_B CD45_C CD45_D_merge CD45_E CD45_F CD45_G
# [1,]  16817      24684  19007  16594        15647  13377  12790  16683
# [2,]   1081      14830   1445    817          738    287    299   1067
# CD45_h1 CD45_h2 CD45_h3 CD45_h4h5 CD45_h6
# [1,]   19859   21608   22091     16144   15499
# [2,]    3154    6639   10211      2444    1600

# filtering mitochondrial reads (and make cell names unique) and nFeature_RNA
for(i in seq_along(seurat_list_cd45)){
  new_names <- paste0(seurat_list_cd45[[i]]$orig.ident, "_", Cells(seurat_list_cd45[[i]])) # vector of new names
  
  seurat_list_cd45[[i]] <- RenameCells(seurat_list_cd45[[i]], # RENAME cells
                                  new.names =  new_names)
  
  seurat_list_cd45[[i]] <- subset(seurat_list_cd45[[i]],
                             perc_mito <= mito_cutoff[i] &
                               nFeature_RNA >= 500)
  
  print(i)
}
sapply(seurat_list_cd45, dim)
# CD45_A CD45_Apost CD45_B CD45_C CD45_D_merge CD45_E CD45_F CD45_G
# [1,]  16817      24684  19007  16594        15647  13377  12790  16683
# [2,]    843       2394   1162    682          587    222    246    925
# CD45_h1 CD45_h2 CD45_h3 CD45_h4h5 CD45_h6
# [1,]   19859   21608   22091     16144   15499
# [2,]    2549    5194    7751      2175    1393

sapply(seurat_list_cd45, dim)[2,] %>% sum() # 26123 cells

## CD45 Integration (reference-based reciprocal PCA) ----------------------------
# lowest number of cells for integration
k <- sapply(seurat_list_cd45, dim)[2,] %>% min() # 222

seurat_list_cd45 <- pbapply::pblapply(seurat_list_cd45, FUN = function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
})

features_cd45 <- SelectIntegrationFeatures(object.list = seurat_list_cd45)
seurat_list_cd45 <- pbapply::pblapply(seurat_list_cd45, FUN = function(x) {
  x <- ScaleData(x, features = features_cd45, verbose = FALSE)
  x <- RunPCA(x, features = features_cd45, verbose = FALSE)
})

# pick references
ref <- which(names(seurat_list_cd45) %in% 
               c("CD45_G", "CD45_D_merge", "CD45_h4h5", "CD45_h3"))
# samples chosen for higher count

anchors <- FindIntegrationAnchors(object.list = seurat_list_cd45,
                                  k.filter = ifelse(k < 200, k, 200),
                                  reference = ref, #using both control and CG CD45 as references
                                  reduction = "rpca", dims = 1:50) 

combined_cd45 <- IntegrateData(anchorset = anchors, dims = 1:50)

#Rescale and run PCA, UMAP for new integrated object
combined_cd45 <- ScaleData(combined_cd45, verbose = FALSE)
combined_cd45 <- RunPCA(combined_cd45, verbose = FALSE)
ElbowPlot(combined_cd45, ndims = 50)
combined_cd45 <- RunUMAP(combined_cd45, dims = 1:30)
combined_cd45 <- FindNeighbors(combined_cd45, dims = 1:30)
combined_cd45 <- FindClusters(combined_cd45, resolution = 0.5)

DimPlot(combined_cd45, label = T, group.by = "seurat_clusters")
saveRDS(combined_cd45, "rda/new_combined_cd45-sorted.rds")

## CD45 add  metadata ================================
# turn orig.ident into a factor, called "sample"
combined_cd45$sample <- factor(combined_cd45$orig.ident, 
                                     levels = c(paste0("CD45_h", 1:6),
                                                paste0("CD45_", c("A", "Apost", "B", "C", 
                                                                  "D", "D2", "E", "F", "G"))))

# patients
combined_cd45$patient <- str_remove_all(combined_cd45$orig.ident, "CD45_|post")
combined_cd45$patient <- ifelse(combined_cd45$patient == "D2", "D", combined_cd45$patient) # "D2" is patient "D"
combined_cd45$patient <- toupper(combined_cd45$patient) # capitalize control patients "h" -> "H"
combined_cd45$patient <- factor(combined_cd45$patient,
                                      levels = c(paste0("H", 1:6),
                                                 LETTERS[1:7])) # make factor

# disease status
combined_cd45$health_status <- ifelse(combined_cd45$patient %in% LETTERS[1:7], "CG", "Control")
combined_cd45$health_status <- factor(combined_cd45$health_status, c("Control", "CG")) # make a factor

saveRDS(combined_cd45, "rda/new_combined_cd45-sorted.rds")

## CD45 FIND markers ######################################################
DefaultAssay(combined_cd45) <- "RNA"
clusters_df.cd45 <- FindAllMarkers(combined_cd45, only.pos = TRUE)
write.csv(clusters_df.cd45, file = "output excel/combined_cd45-All_clusters_defining_genes.csv", row.names = F)


# cluster calls ============================

cl_cd45 <- data.frame(seurat_clusters = 0:22,
                      cd45_clusters = c("CD8", "CD4", "CD8", "gd T", "CD8", "IgA+ Plasma",
                                        "CD8", "Fibroblast", "Cycling",
                                        "CD8", "B", "Chief/Mucus", "Macrophage",
                                        "Endothelium", "NK", "P/D1", "IgA+ Plasma",
                                        "ECL", "Mast", "Mast", "DC", "Cycling fibroblast", 
                                        "Cycling"))
lvls_cd45 <- c("CD8",  "CD4", "gd T",
               "IgA+ Plasma", "B", "NK",
               "Mast", "Macrophage",  "DC",
               "Cycling",
               "Chief/Mucus",
               "P/D1", "ECL",
               "Endothelium","Fibroblast", "Cycling fibroblast")
cl_cd45$cd45_clusters <- factor(cl_cd45$cd45_clusters, lvls_cd45)

# assign to seurat object
combined_cd45$cd45_clusters <- cl_cd45$cd45_clusters[combined_cd45$seurat_clusters]

saveRDS(combined_cd45, "rda/new_combined_cd45-sorted.rds")

# PROCEED TO NEXT SCRIPT ("CG-05-unsorted_samples_integration_clustering.R") 
# for Unsorted integration and clustering
# 
# 


