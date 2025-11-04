# Collagenous gastritis<br>Single-cell RNA-sequencing code repository

<hr>


### Scripts
Scripts for analysis and figure generation can be found in this GitHub repository. Descriptions for the scripts:

-   CG-00-utils.R : Necessary functions for plotting and analysis 

-   CG-01-individual objects.R : Filtering and creation of individual Seurat objects for each sample. Creation of full combined/integrated object

-   CG-02-cluster-identities.R : Cluster assignment, differentially expressed genes, and percentages of combined clusters

-   CG-03-fresh.v.frozen_correlations.R: Fresh vs. frozen sample correlations

-   CG-04-CD45_samples_integration_clustering.R : Integration of CD45+ samples for comparison purposes

-   CG-05-unsorted_samples_integration_clustering.R : Integration of Unsorted samples for comparison purposes

-   CG-06-T-cell_subclustering.R : T cell subclustering and differentially expressed genes

-   CG-07-CD4_subclustering.R : CD4 T cell subclustering and differentially expressed genes

-   CG-08-TCRseq.R : T cell receptor clonotype analysis

-   CG-09-shared-expanded-TCRS.R : T cell receptor clonotype analysis (shared / expanded clones)

-   CG-10-figures.R : Main figure generation

-   CG-11-supp-figures.R : Supplemental figure generation


### Raw data

Download the raw scRNA-seq data from NCBI GEO <a href = "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE254513" target="_blank">GSE254513</a>
