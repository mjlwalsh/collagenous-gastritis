source("scripts/CG-00-utils.R")

load("rda/unfiltered_seurat_objects.RData")

# Unsorted integration ===============================
# create a list of the unsorted objects
seurat_list_unsort <- mget(ls(pattern = "total_"))

## filter ###########################################
# #filter based on mitochondrial cutoff (did some gene filtering from droplet_to_seurat fn)
mito_cutoff <- sapply(seurat_list_unsort, function(x){
  mt_cutoff <- median(x$perc_mito) + 2 * mad(x$perc_mito)})
median(mito_cutoff)
names(mito_cutoff[mito_cutoff > 20]) # samples with perc_mito greater than 20%
# "total_D2"   "total_F"   
mito_cutoff[mito_cutoff > 20] <- 10 #changing mito cutoff of these samples because it is very high
mito_cutoff
# total_A   total_D  total_D2   total_E   total_F   total_G  total_h1 
# 18.961074 14.272620 10.000000 15.151810 10.000000  8.459901 17.504936 
# total_h2  total_h3  total_h4  total_h5  total_h6 
# 13.794449 13.970043 14.822186 15.816284 13.128785 

sapply(seurat_list_unsort, dim) # starting dimensions
# total_A total_D total_D2 total_E total_F total_G total_h1 total_h2
# [1,]   13868   24944    26354   26913   24674   25905    22309    19755
# [2,]     578    4088    12040    6995    3588   11002    11511     5667
# total_h3 total_h4 total_h5 total_h6
# [1,]    21206    24848    25627    21841
# [2,]    11026     5534     8491     1369

# filtering mitochondrial reads (and make cell names unique) and nFeature_RNA
for(i in seq_along(seurat_list_unsort)){
  new_names <- paste0(seurat_list_unsort[[i]]$orig.ident, "_", Cells(seurat_list_unsort[[i]])) # vector of new names
  
  seurat_list_unsort[[i]] <- RenameCells(seurat_list_unsort[[i]], # RENAME cells
                                       new.names =  new_names)
  
  seurat_list_unsort[[i]] <- subset(seurat_list_unsort[[i]],
                                  perc_mito <= mito_cutoff[i] &
                                    nFeature_RNA >= 500)
  
  print(i)
}
sapply(seurat_list_unsort, dim)
#         total_A total_D total_D2 total_E total_F total_G total_h1 total_h2
# [1,]   13868   24944    26354   26913   24674   25905    22309    19755
# [2,]     181    2639     5147    4951    1680    7093     7787     3626
# total_h3 total_h4 total_h5 total_h6
# [1,]    21206    24848    25627    21841
# [2,]     7572     4086     6332     1022

sapply(seurat_list_unsort, dim)[2,] %>% sum() # 52116 cells

## Unsorted Integration (reference-based reciprocal PCA) ----------------------------
# lowest number of cells for integration
k <- sapply(seurat_list_unsort, dim)[2,] %>% min() # 181

seurat_list_unsort <- pbapply::pblapply(seurat_list_unsort, FUN = function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
})

features_unsort <- SelectIntegrationFeatures(object.list = seurat_list_unsort)
seurat_list_unsort <- pbapply::pblapply(seurat_list_unsort, FUN = function(x) {
  x <- ScaleData(x, features = features_unsort, verbose = FALSE)
  x <- RunPCA(x, features = features_unsort, verbose = FALSE)
})

# pick references
ref <- which(names(seurat_list_unsort) %in% 
               c("total_D", "total_G", "total_h1", "total_h5"))
# samples chosen for higher count

anchors <- FindIntegrationAnchors(object.list = seurat_list_unsort,
                                  k.filter = ifelse(k < 200, k, 200),
                                  reference = ref, #using both control and CG as references
                                  reduction = "rpca", dims = 1:50) 

combined_unsort <- IntegrateData(anchorset = anchors, dims = 1:50)

#Rescale and run PCA, UMAP for new integrated object
combined_unsort <- ScaleData(combined_unsort, verbose = FALSE)
combined_unsort <- RunPCA(combined_unsort, verbose = FALSE)
ElbowPlot(combined_unsort, ndims = 50)
combined_unsort <- RunUMAP(combined_unsort, dims = 1:30)
combined_unsort <- FindNeighbors(combined_unsort, dims = 1:30)
combined_unsort <- FindClusters(combined_unsort, resolution = 0.5)

DimPlot(combined_unsort, label = T, group.by = "seurat_clusters")
saveRDS(combined_unsort, "rda/new_combined_unsorted.rds")

## Unsorted add  metadata ================================
# turn orig.ident into a factor, called "sample"
combined_unsort$sample <- factor(combined_unsort$orig.ident, 
                                     levels = c(paste0("total_h", 1:6),
                                                paste0("total_", c("A", "D", "D2", "E", "F", "G"))))

# patients
combined_unsort$patient <- str_remove_all(combined_unsort$orig.ident, "total_")
combined_unsort$patient <- ifelse(combined_unsort$patient == "D2", "D", combined_unsort$patient) # "D2" is patient "D"
combined_unsort$patient <- toupper(combined_unsort$patient) # capitalize control patients "h" -> "H"
combined_unsort$patient <- factor(combined_unsort$patient,
                                      levels = c(paste0("H", 1:6),
                                                 LETTERS[1:7])) # make factor

# health status
combined_unsort$health_status <- ifelse(combined_unsort$patient %in% LETTERS[1:7], "CG", "Control")
combined_unsort$health_status <- factor(combined_unsort$health_status, c("Control", "CG")) # make a factor


# save 
saveRDS(combined_unsort, "rda/new_combined_unsorted.rds")

## Unsorted FIND markers ######################################################
DefaultAssay(combined_unsort) <- "RNA"
clusters_df.unsorted <- FindAllMarkers(combined_unsort, only.pos = TRUE)
write.csv(clusters_df.unsorted, file = "output excel/combined_unsorted-All_clusters_defining_genes.csv", row.names = F)


# cluster calls ============================

cl_unsort <- data.frame(seurat_clusters = 0:31,
                      unsort_clusters = c("CD8", "CD4", "Endothelium", "Mucus (MUC6+)",
                                          "Foveolar", "gd T", "IgA+ Plasma", 
                                          "Mast", "Chief", "Fibroblast", "Fibroblast",
                                          "Parietal", "Chief", "Doublets", "ECL",
                                          "Mucosal Glia", "Cycling", "P/D1",
                                          "NK", "Macrophage", "B", "Foveolar",
                                          "Smooth muscle", "Endothelium", "Neutrophil",
                                          "Endothelium", "Doublets", "Tuft",
                                          "Smooth muscle", "Schwann",
                                          "Doublets", "Doublets"))
                      
                      
lvls_unsort <- c("CD8",  "CD4", "gd T", 
               "IgA+ Plasma", "B", "NK",
               "Mast", "Macrophage",  "Neutrophil",
               "Cycling",
               "Chief", "Foveolar", "Mucus (MUC6+)",  "Parietal",
               "P/D1", "ECL", "Tuft",
               "Endothelium", "Fibroblast", "Smooth muscle",
               "Mucosal Glia", "Schwann",
               "Doublets")
cl_unsort$unsort_clusters <- factor(cl_unsort$unsort_clusters, lvls_unsort)

# assign to seurat object
combined_unsort$unsort_clusters <- cl_unsort$unsort_clusters[combined_unsort$seurat_clusters]

saveRDS(combined_unsort, "rda/new_combined_unsorted.rds")

# PROCEED TO NEXT SCRIPT ("CG-06-T-cell_subclustering.R") 
# for T cell subclustering
# 
# 


