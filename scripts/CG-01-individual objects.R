source("scripts/CG-00-utils.R")


# Sample descriptions ############################################################
# CG1: unsorted gastric biopsy, Patient A with CG
# CG2: CD45+ sorted , Patient A (frozen)
# CG3: unsorted control 1
# CG4: CD45+ sorted control 1 (frozen)
# CG5: unsorted control 2
# CG6: CD45+ sorted control 2 (frozen)
# CG7: unsorted control 3
# CG8: CD45+ sorted control 3 (frozen)
# CG11: CD45+ sorted post-steroids Patient A (frozen)
# CG12: CD45+ sorted Patient B with CG (frozen)
# CS-CD45: Patient C stomach biopsy. Frozen, CD45 live sorted
# DS-CD45: Patient D stomach biopspy. Frozen, CD45 live sorted
# DS-fresh: Patient D stomach biospy. Fresh, unsorted
# D2-total: Patient D stomach biopsy #2. Fresh, unsorted
# D2-CD45: Patient D stomach biopsy #2 . Frozen, CD45 live sorted
# E-CD45: Patient E stomach biopsy. Frozen, CD45 live sorted
# E-total: Patient E stomach biospy. Fresh, unsorted
# F-CD45: Patient F stomach biopsy. Frozen, CD45 live sorted
# F-total: Patient F stomach biospy. Fresh, unsorted
# Ctrl4: unsorted control 4 
# Ctrl4-CD45: CD45+ sorted control 4
# Ctrl5: unsorted control 5 
# Ctrl5-CD45: CD45+ sorted control 5 
# Ctrl6: unsorted control 6
# Ctrl6-CD45: CD45+ sorted control 6 
# G-CD45: Patient G stomach biopsy. Frozen, CD45 live sorted
# G-total: Patient G stomach biopsy. Fresh, unsorted.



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

#Read in files, droplet Utils Fn, assign to Seurat object, and filter genes only (not mitochondrial yet)
for(i in 1:nrow(files_names)){
  x <- droplet_to_seurat(data.dir = paste0("CG_10x/", files_names$files[i], "/raw_feature_bc_matrix/"),
                         project = files_names$names[i], min.cells = 3, min.features = 0, FDR = 0.01)
  assign(files_names$names[i], x)
  print(paste("Created", files_names$names[i], i, "/", nrow(files_names)))
}
# save all (mostly) unfiltered Seurat objects
save(list = ls(pattern = "CD45_|total_"),
     file = "rda/unfiltered_seurat_objects.RData")
# load("rda/unfiltered_seurat_objects.RData")

# create a list of these objects
seurat_list <- mget(ls(pattern = "CD45_|total_"))

# deal with samples that have few cells ###########################################
# 2 samples have low cells 
sapply(seurat_list, dim)[2,][sapply(seurat_list, dim)[2,] < 200] 
# CD45_D2 CD45_h5 
#   98      96 

# we will merge these samples with the closest sample:
# CD45_D2 merged with CD45_D, and CD45_h5 merged with CD45_h4 (both Male controls)

CD45_D_merge <- merge(CD45_D, CD45_D2)
CD45_h4h5 <- merge(CD45_h4, CD45_h5)

# let's remake the seurat_list, which will automatically add the merged ones 
seurat_list <- mget(ls(pattern = "CD45_|total_"))
names(seurat_list)

#we will remove the four individual objects from the seurat list
seurat_list[["CD45_D"]] <- NULL
seurat_list[["CD45_D2"]] <- NULL
seurat_list[["CD45_h4"]] <- NULL
seurat_list[["CD45_h5"]] <- NULL

remove(list = ls(pattern = "CD45_|total_"))
# filter ###########################################
# #filter based on mitochondrial cutoff (did some gene filtering from droplet_to_seurat fn)
mito_cutoff <- sapply(seurat_list, function(x){
  mt_cutoff <- median(x$perc_mito) + 2 * mad(x$perc_mito)})
median(mito_cutoff[-which(names(mito_cutoff) == "CD45_Apost")])
names(mito_cutoff[mito_cutoff > 20]) # samples with perc_mito greater than 20%
# "CD45_Apost" "total_D2"   "total_F"   
mito_cutoff[mito_cutoff > 20] <- 10 #changing mito cutoff of these samples because it is very high
mito_cutoff
# CD45_A   CD45_Apost       CD45_B       CD45_C CD45_D_merge       CD45_E       CD45_F       
# 9.815463    10.000000    13.650645     6.545563     9.045168     6.422130    10.025186     
# CD45_G      CD45_h1      CD45_h2      CD45_h3    CD45_h4h5 
# 6.009812     6.939725     8.865355    10.059077     4.217858 
# CD45_h6      total_A      total_D     total_D2      total_E      total_F      total_G     
# 4.817980    18.961074    14.272620    10.000000    15.151810    10.000000     8.459901    
# total_h1     total_h2     total_h3     total_h4     total_h5  total_h6 
# 17.504936    13.794449    13.970043    14.822186    15.816284  13.128785 


sapply(seurat_list, dim) # starting dimensions
# CD45_A CD45_Apost CD45_B CD45_C CD45_D_merge CD45_E CD45_F CD45_G CD45_h1 CD45_h2
# [1,]  16817      24684  19007  16594        15647  13377  12790  16683   19859   21608
# [2,]   1081      14830   1445    817          738    287    299   1067    3154    6639
# CD45_h3 CD45_h4h5 CD45_h6 total_A total_D total_D2 total_E total_F total_G total_h1
# [1,]   22091     16144   15499   13868   24944    26354   26913   24674   25905    22309
# [2,]   10211      2444    1600     578    4088    12040    6995    3588   11002    11511
# total_h2 total_h3 total_h4 total_h5 total_h6
# [1,]    19755    21206    24848    25627    21841
# [2,]     5667    11026     5534     8491     1369

# filtering mitochondrial reads (and make cell names unique) and nFeature_RNA
for(i in seq_along(seurat_list)){
  new_names <- paste0(seurat_list[[i]]$orig.ident, "_", Cells(seurat_list[[i]])) # vector of new names
  
  seurat_list[[i]] <- RenameCells(seurat_list[[i]], # RENAME cells
                                  new.names =  new_names)
  
  seurat_list[[i]] <- subset(seurat_list[[i]],
                                       perc_mito <= mito_cutoff[i] &
                               nFeature_RNA >= 500)
  
  print(i)
}
sapply(seurat_list, dim)
#      CD45_A CD45_Apost CD45_B CD45_C CD45_D_merge CD45_E CD45_F CD45_G CD45_h1 CD45_h2
# [1,]  16817      24684  19007  16594        15647  13377  12790  16683   19859   21608
# [2,]    843       2394   1162    682          587    222    246    925    2549    5194
#       CD45_h3 CD45_h4h5 CD45_h6 total_A total_D total_D2 total_E total_F total_G total_h1
# [1,]   22091     16144   15499   13868   24944    26354   26913   24674   25905    22309
# [2,]    7751      2175    1393     181    2639     5147    4951    1680    7093     7787
#      total_h2 total_h3 total_h4 total_h5 total_h6
# [1,]    19755    21206    24848    25627    21841
# [2,]     3626     7572     4086     6332     1022



sapply(seurat_list, dim)[2,] %>% sum() # 78239 cells

# Integration (reference-based reciprocal PCA) ----------------------------
# lowest number of cells for integration
k <- sapply(seurat_list, dim)[2,] %>% min() # 181

seurat_list <- pbapply::pblapply(seurat_list, FUN = function(x) {
  x <- NormalizeData(x, verbose = FALSE)
  x <- FindVariableFeatures(x, verbose = FALSE)
})

features <- SelectIntegrationFeatures(object.list = seurat_list)
seurat_list <- pbapply::pblapply(seurat_list, FUN = function(x) {
  x <- ScaleData(x, features = features, verbose = FALSE)
  x <- RunPCA(x, features = features, verbose = FALSE)
})

# pick references
ref <- which(names(seurat_list) %in% 
               c("CD45_D_merge", "total_D", "CD45_h1", "total_h1"))
# using D samples because there are a decent number of cells


anchors <- FindIntegrationAnchors(object.list = seurat_list,
                                  k.filter = k,
                                  reference = ref, #using both control and CG total/CD45 as references
                                  reduction = "rpca", dims = 1:50) 

combined_integrated <- IntegrateData(anchorset = anchors, dims = 1:50)

#Rescale and run PCA, UMAP for new integrated object
combined_integrated <- ScaleData(combined_integrated, verbose = FALSE)
combined_integrated <- RunPCA(combined_integrated, verbose = FALSE)
combined_integrated <- RunUMAP(combined_integrated, dims = 1:30)
combined_integrated <- FindNeighbors(combined_integrated, dims = 1:30)
combined_integrated <- FindClusters(combined_integrated, resolution = 0.8)

DimPlot(combined_integrated, label = T, group.by = "seurat_clusters")

saveRDS(combined_integrated, file = "rda/new_combined_integrated.rds")


# FIND markers ######################################################
DefaultAssay(combined_integrated) <- "RNA"
clusters_df <- FindAllMarkers(combined_integrated, only.pos = TRUE)
write.csv(clusters_df, file = "output excel/All_clusters_defining_genes.csv", row.names = F)

# add some metadata ================================
# turn orig.ident into a factor, called "sample"
combined_integrated$sample <- factor(combined_integrated$orig.ident, 
                                     levels = c(paste0("CD45_h", 1:6),
                                                paste0("CD45_", c("A", "Apost", "B", "C", 
                                                                  "D", "D2", "E", "F", "G")),
                                                paste0("total_h", 1:6),
                                                paste0("total_", c("A", "D", "D2", "E", "F", "G"))))

# patients
combined_integrated$patient <- str_remove_all(combined_integrated$orig.ident, "CD45_|total_|post")
combined_integrated$patient <- ifelse(combined_integrated$patient == "D2", "D", combined_integrated$patient) # "D2" is patient "D"
combined_integrated$patient <- toupper(combined_integrated$patient) # capitalize control patients "h" -> "H"
combined_integrated$patient <- factor(combined_integrated$patient,
                                      levels = c(paste0("H", 1:6),
                                                 LETTERS[1:7])) # make factor


# health status
combined_integrated$health_status <- ifelse(combined_integrated$patient %in% LETTERS[1:7], "CG", "Control")
combined_integrated$health_status <- factor(combined_integrated$health_status, c("Control", "CG")) # make a factor

# CD45 sort status
combined_integrated$CD45 <- ifelse(str_detect(combined_integrated$sample, "CD45"),
                                   "CD45 sort", "Unsorted")

# CD45 status + health_status
combined_integrated$CD45_health_status <- paste0(combined_integrated$CD45, "_",
                                                 combined_integrated$health_status)


# save again
saveRDS(combined_integrated, file = "rda/new_combined_integrated.rds")


# PROCEED TO NEXT SCRIPT ("CG-02-cluster-identities.r") FOR CLUSTER ASSIGNMENT  
# 
#         
