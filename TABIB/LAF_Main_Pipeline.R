#Lafyatis 200UMI processed
library(devtools)
# remotes::install_github("satijalab/seurat-data", "seurat5", quiet = TRUE)
# remotes::install_github("satijalab/seurat", "seurat5", quiet = TRUE)
# remotes::install_github("satijalab/azimuth", "seurat5", quiet = TRUE)
# remotes::install_github("mojaveazure/seurat-disk")
# devtools::install_github('satijalab/seurat-data')
# devtools::install_github("sfirke/janitor", force = TRUE)

#Load in libraries
library(Seurat)
#library(SeuratData)
#library(SeuratDisk)
#library(Azimuth)
library(Polychrome)
library(patchwork)
library(dplyr)
library(tidyr)
library(tidyverse)
library(ggplot2)
#library(glmGamPoi)
library(BiocManager)
#library(data.table)
#library(svglite)
#library(ggrepel)
#library(scCustomize)
library(viridis)
library(tibble)
library(janitor)
library(stringr)


#load in RDS
df <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/lafSeurat.processed.200UMIfilter.Rds")
df

View(df@meta.data)
table(df$Condition)
#2,273 cells for (Control - GSM4115868) ##23/07/2024 -- no idea why i singled this person out

#Check to see if MT genes present under this name format
View(as.data.frame(df@assays$RNA@data[grep("^MT-", rownames(df@assays$RNA@data)),]))

#Store mt % in metadata and check it
df <- PercentageFeatureSet(df, pattern = "^MT-", col.name = "percent.mt")
View(df@meta.data)

laf_metadata <- read.csv(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/lafyatis_skin_metadata.csv", header = FALSE) %>% 
  t() %>%
  janitor::row_to_names(row_number = 1) %>%
  janitor::clean_names() %>%
  data.frame() %>%
  rownames_to_column() %>%
  dplyr::select("GEO" = sample_geo_accession, sample_title, "Sample_Source" = sample_source_name_ch1, 
         "Tissue" = sample_characteristics_ch1, "Disease_Status" = sample_characteristics_ch1_4) %>%
  mutate(Disease_Status = stringr::str_replace(Disease_Status, "condition: CONTROL", "Control"),
         Disease_Status = stringr::str_replace(Disease_Status, "condition: SSC", "SSc"),
         Tissue = str_replace(Tissue, "tissue: skin", "Skin")) %>%
  mutate()
laf_metadata

View(laf_metadata)

#add metadata to Seurat object
test <- df@meta.data %>%
  rownames_to_column() %>%
  inner_join(laf_metadata, by = "GEO") %>%
  column_to_rownames()

df <- AddMetaData(df, test)
View(df@meta.data)


################################ QC PLOTS #########################################
VlnPlot(df, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)

#VlnPlot grouped by Disease Condition -- 10% mt threshold
VlnPlot(df, features = c("percent.mt"), group.by = "Disease_Status", pt.size = 0) + 
  NoLegend() +
  geom_hline(yintercept = 10, linetype = "dotted", size = 1, col = "black") +
  theme(axis.text.x = element_text(angle = 0, hjust = 0.5)) +
  annotate(geom="text", label="10%", x=0.5, y=10, vjust=-0.5)

##Other plots
FeatureScatter(df, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  geom_hline(yintercept = 10, linetype = "dotted") +
  scale_x_log10()

FeatureScatter(df, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

VlnPlot(df, features = c("nFeature_RNA", "nCount_RNA"))
VlnPlot(df, group.by = "Disease_Status", features = c("nFeature_RNA", "nCount_RNA"))

###################################################################################


########### Add SimpleNaming convention ###############
# Extract metadata from the Seurat object
metadata <- df@meta.data

# Step 1: Create a distinct list of unique subjects with a simplified label
subject_labels <- df@meta.data %>%
  distinct(GEO, Disease_Status) %>%                        # Get unique combinations of GEO and Disease_Status
  arrange(Disease_Status, GEO) %>%                         # Arrange by Disease_Status and GEO for consistency
  group_by(Disease_Status) %>%                             # Group by Disease_Status (Ctrl and SSc)
  mutate(SimpName = paste0(ifelse(Disease_Status == "Control", "Ctrl_", "SSc_"), row_number())) %>%  # Create unique labels
  ungroup()

View(subject_labels)

# Step 2: Join these labels back to the original metadata by GEO
metadata <- metadata %>%
  left_join(subject_labels, by = c("GEO", "Disease_Status"))                      # Drop the temporary 'Prefix' column

View(metadata)

# Step 3: Add the updated metadata back to the Seurat object
df <- AddMetaData(df, metadata)

View(df@meta.data)

################################################
setwd("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024")

df #33538 features across 99234 samples

#Subset data based on QC metrics
df <- subset(df, subset = nFeature_RNA > 200 & nFeature_RNA < 3000 & percent.mt < 10) #nFeature_RNA 2500 is default but i say 3000
df #33538 features across 47427 samples

#Normalize
df <- NormalizeData(df, normalization.method = "LogNormalize", scale.factor = 10000)

#FindVariableFeatures
df <- FindVariableFeatures(df, selection.method = "vst", nfeatures = 2000)

top10VF <- head(VariableFeatures(df), 10)
top10VF

#Plot Variable Features
plot1 <- VariableFeaturePlot(df)
plot2 <- LabelPoints(plot = plot1, points = top10VF)
plot1 + plot2

df <- ScaleData(df) #only scale data on the 2000 previously-identified variable features

#perform dim red by PCA and UMAP and TSNE embedding
df <- RunPCA(df, verbose = FALSE, features = VariableFeatures(object = df))

VizDimLoadings(df, dims = 1:5, reduction = "pca");

DimHeatmap(df, dims = 1:5, cells = 500, balanced = TRUE)  # Adjust 'cells' to sample a manageable number of cells


#Choose which dims to use
set.seed(42)
df <- JackStraw(df, num.replicate = 100)
df <- ScoreJackStraw(df, dims = 1:20)
JackStrawPlot(df, dims = 1:20)

ElbowPlot(df, ndims = 50)

#system.time(mega <- RunUMAP(mega, dims = 1:30, verbose = FALSE))
df <- RunUMAP(df, dims = 1:16, min.dist = 0.2, spread = 0.7, verbose = FALSE, seed.use = 42) #choose 16 dims, was 30 before

sampleplot <- DimPlot(df, label = FALSE, raster = FALSE)
conditionplot <- DimPlot(df, group.by = "Disease_Status", label = TRUE, raster = FALSE)
chemistryplot <- DimPlot(df, group.by = "Chemistry", label = TRUE, raster = FALSE)
tissueplot <- DimPlot(df, group.by = "Tissue", label = TRUE, raster = FALSE)

sampleplot
conditionplot
chemistryplot
tissueplot

ggplot2::ggsave(filename = "Sample_ID Laf DF.png",
       plot = sampleplot, 
       device = "png", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/LAFdataset", 
       width = 1920, #1000
       height = 1080, #700
       dpi = 150, #150
       units = "px")


#Find Neighbors and Clusters
seed.use = 42
df <- FindNeighbors(df, dims = 1:16, verbose = FALSE) #was dims = 1:30install
df <- FindClusters(df, verbose = FALSE, resolution = c(0.4, 0.6, 0.8, 1), random.seed = 42)

##################################Plot UMAP
Idents(df) <- "RNA_snn_res.0.6"
DimPlot(df, label = TRUE, raster = FALSE)
#"RNA_snn_res.0.2" #13 clusters
#"RNA_snn_res.0.4" #19 clusters
#res.0.6 = #24 clusters ---------------> I choose this one now
#res.0.8 #27 clusters

Idents(df) <- "RNA_snn_res.0.6"
length(unique(Idents(df)))


#Create colors
set.seed(42) # for reproducibility
ColLaf <- createPalette(24, c("#010101"),M = 1000)
swatch(ColLaf)
names(ColLaf) <- unique(df$RNA_snn_res.0.6)

tempcol1 <- ColLaf[3]
ColLaf[3] <- ColLaf[16]
ColLaf[16] <- tempcol1

tempcol2 <- ColLaf[14]
ColLaf[14] <- ColLaf[4]
ColLaf[4] <- tempcol2

tempcol3 <- ColLaf[23]
ColLaf[23] <- ColLaf[11]
ColLaf[11] <- tempcol3

#saveRDS(ColLaf, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/ColLaf.rds")
ColLaf <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/ColLaf.rds")

#Plot
clust <- DimPlot(df, cols = ColLaf, label = TRUE, raster = FALSE)
clust

#Save plot
ggplot2::ggsave(filename = "FINAL Clustering Laf DF (RES-0.6).png",
                plot = clust, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Plots", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")


######################################################################
##### DEG Markers
df.markers <- FindAllMarkers(df, 
                            only.pos = TRUE, 
                            min.pct = 0.25, 
                            logfc.threshold = 0.25,
                            slot = "data")

top10df <- df.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top20df <- df.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
write.csv(top10df, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/top10df.markers_res0.6.csv')
write.csv(top20df, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/top20df.markers_res0.6.csv')
write.csv(df.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/df.markers_res0.6.csv')


## 1 vs 4 -- krt?
test1.4markers <- FindMarkers(df, 
                          ident.1 = "1",
                          ident.2 = "4",
                          only.pos = TRUE, 
                          min.pct = 0.25, 
                          logfc.threshold = 0.25,
                          slot = "data")
head(test1.4markers)
test1.4markers %>% arrange(desc(avg_log2FC)) %>% top_n(20,wt = avg_log2FC)
head(test1.4markers)

#######################################################################

############################ SAVE RDS ###########################################
#saveRDS(df, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds") -- saved on 01/11/2024
#df <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds")

fp <- FeaturePlot(df, features = c("S100A1", "LGR5"))
dis <- DimPlot(df, group.by = "Disease_Status")
(clust + dis) / fp


setwd("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024")
#save(df, file = "df.Robj")
#load("df.Robj")
#save(df.markers, file = "df.markers.res.0.4.Robj")
#load("df.markers.res.0.4.Robj")






################################ FEATURE PLOTS ###############################
#Cluster A1
FeaturePlot(df, features = c("IGFBP6", "PI16", "SLPI", "WISP2"))
#Cluster A2
FeaturePlot(df, features = c("APCDD1", "COL18A1", "COMP", "NKD2"))
#Cluster A3
FeaturePlot(df, features = c("ELN", "RGCC", "SGCA", "WIF1"))
#Cluster A4
FeaturePlot(df, features = c("FBN1", "PCOLCE2", "PRG4", "SFRP4"))

FeaturePlot(df, features = c("ACTA2", "SFRP2", "PRSS23", "THBS1", "DPP4", "SFRP4", "FNDC1"))

FeaturePlot(df, features = c("LGR5", "EGFR", "ACTA2"))

percent <- Percent_Expressing(seurat_object = df, features = c("LGR5", "ACTA2"), entire_object = TRUE)
percent

###########################################################################











#############################################################
#############################################################
###################### Cell Annotation ###################### 
#############################################################
#############################################################






######################SingleR annotations#######################

##################run HPCA main labs on df
#load in reference 
library(celldex)
library(scRNAseq)
library(SingleCellExperiment)
hpca.ref <- celldex::HumanPrimaryCellAtlasData()
hpca.ref
unique(hpca.ref$label.main)

#downsample because object too huge and will take too long
df
#run automated annotations using broad labels
library(SingleR)
pred.df <- SingleR(test = as.SingleCellExperiment(df), ref = hpca.ref, assay.type.test=1,
                             labels = hpca.ref$label.main)

df
length(unique(pred.df$labels)) #34 labels
df$singlr_hpca_main_labels <- pred.df$labels
length(unique(df$singlr_hpca_main_labels)) #34 labels

#create color palette for dimplot
set.seed(42)
P34 = createPalette(34,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P34)
names(P34) <- levels(as.factor(df@meta.data$singlr_hpca_main_labels))

options(ggrepel.max.overlaps = Inf)
plot <- DimPlot(df, cols = P34, group.by = "singlr_hpca_main_labels", label=FALSE, raster = FALSE, repel = TRUE)
plot
#transfer ident information to LabelClusters(don't have to do this anymore, as long as I group.by above)
plot$data$singlr_hpca_main_labels <- df@meta.data$singlr_hpca_main_labels
all(rownames(plot$data) == rownames(df@meta.data))

#fancy plot
options(ggrepel.max.overlaps = Inf)
plot <- LabelClusters(plot = plot, id = "singlr_hpca_main_labels", color = unique(ggplot_build(plot)$data[[1]]$colour), 
                      repel = TRUE, force = 25, force_pull = 0.5, bg.color = "black", bg.r = 0.05)
plot

#save fancy plot
options(ggrepel.max.overlaps = Inf)
ggsave(filename = "df.SinglR.hpca.mainlabs.pdf",
       plot = plot,
       device = "pdf", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Plots", 
       width = 1920, 
       height = 1080,
       dpi = 150,
       units = "px")



###################### HPCA fine labels
#run automated annotations using broad labels
library(SingleR)
pred.df.fine <- SingleR(test = as.SingleCellExperiment(df), ref = hpca.ref, assay.type.test=1,
                             labels = hpca.ref$label.fine)

df$singlr_hpca_fine_labels <- pred.df.fine$labels
length(unique(pred.df.fine$labels)) #138 labels
length(unique(df$singlr_hpca_fine_labels)) #138 labels

#create color palette for dimplot
set.seed(42)
P138 = createPalette(138,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P138)
names(P138) <- levels(as.factor(df@meta.data$singlr_hpca_fine_labels))

View(df@meta.data)

options(ggrepel.max.overlaps = Inf)
plot <- DimPlot(df, cols = P138, group.by = "singlr_hpca_fine_labels", label=FALSE, raster = FALSE, repel = TRUE) + NoLegend()

#fancy plot
options(ggrepel.max.overlaps = Inf)
plot <- LabelClusters(plot = plot, id = "singlr_hpca_fine_labels", color = unique(ggplot_build(plot)$data[[1]]$colour), 
                      repel = TRUE, force = 25, force_pull = 0.5, bg.color = "black", bg.r = 0.05,
                      size = 2.5)

#save fancy plot
options(ggrepel.max.overlaps = Inf)
ggsave(filename = "df.SinglR.hpca.FINElabs.pdf",
       plot = plot,
       device = "pdf", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Plots", 
       width = 1920, 
       height = 1080,
       dpi = 150,
       units = "px")
View(df@meta.data)
###############################################################
#saveRDS(df, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds") #-- saved on 02/11/2024
df <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds")


####################### run SingleR custom ref file on tcell : BACH dataset t cells

#load in Bacher T cell data (activated + stimulated T cells (CD154+ and CD69+))
library(scRNAseq)
library(ExperimentHub)
eh <- ExperimentHub()
query(eh, BacherTCellData())

#assign bacherTcelldata to an object
bach <- BacherTCellData()
bach #104,417 cells

#lognormalize counts (first, install package scuttle)
library(scuttle)

bach <- logNormCounts(bach)
names(colData(bach))

#convert tcell to SingleCellExperiment
df.tcell <- as.SingleCellExperiment(df)

#run cell labeling
pred.tcellbach <- SingleR(test = df.tcell, ref = bach, assay.type.test=1,
                          labels = bach$new_cluster_names)

#append bach labels to tcell object metadata
tcell$singlr_bach_labels <- pred.tcellbach$labels
View(tcell@meta.data)
###########################



#########################  Final Annots
library(tidyverse)
Laf_Clustlabs <- read_csv(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/LAF_Clustlabs.csv") %>% 
  mutate(Cluster = factor(Cluster, levels = unique(.$Cluster)))

View(Laf_Clustlabs)

#Add clustlabs to nlmega metadata
dfclustlabs <- data.frame(Cluster = df$RNA_snn_res.0.6) %>%
  rownames_to_column(var = "Cells") %>%
  inner_join(Laf_Clustlabs, by = "Cluster") %>%
  column_to_rownames(var = "Cells") %>%
  select(Clustlabs)

dfclustlabs

df <- AddMetaData(object = df, metadata = dfclustlabs, col.name = "Clustlabs")
View(df@meta.data)

#saveRDS(df, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds") #-- saved on 04/11/2024
#df <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds")
View(df@meta.data)


#Now plot with clustlabs
ColLaf <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/ColLaf.rds")
ColLafClustlabs <- ColLaf %>% stack() %>% rename("Cluster" = "ind") %>% select(c("Cluster", "values")) %>% tibble() %>% left_join(Laf_Clustlabs) %>% 
  select(c("Clustlabs", "values")) %>% deframe()

ColLafClustlabs
#saveRDS(ColLafClustlabs, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/ColLafClustlabs.rds")



#Plot
clust <- DimPlot(df, cols = ColLafClustlabs, group.by = "Clustlabs", label = FALSE, raster = FALSE, repel = TRUE)
clust

plot1 <- LabelClusters(plot = clust, id = "Clustlabs", color = unique(ggplot_build(clust)$data[[1]]$colour), 
                       repel = TRUE, force = 80, force_pull = 0.5, bg.color = "black", bg.r = 0.05, #force 25
                       size = 4.5) +
  ggtitle("Global Clustering Lafyatis") 
  
plot1

#Save plot
ggplot2::ggsave(filename = "FINAL_Clustlabs_Clustering LAF (RES-0.6).png",
                plot = plot1, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Plots", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")


################################ Myeloid cell subset ###############################
#load in files
#df <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/df.rds")
#myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/myeloidcell.rds")

#subset Myeloid cell Compartment
Idents(df) <- "Clustlabs"

myeloidcell <- subset(df, idents = c("Mf", "DC"))

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
myeloidcell <- FindVariableFeatures(myeloidcell, selection.method = "vst", nfeatures = 2000)

top10VFmyeloidcell <- head(VariableFeatures(myeloidcell), 10)
top10VFmyeloidcell

myeloidcell <- ScaleData(myeloidcell) #only scale data on the 2000 previously-identified variablefeatures

myeloidcell <- RunPCA(myeloidcell, verbose = FALSE, features = VariableFeatures(object = myeloidcell))
ElbowPlot(myeloidcell, ndims = 50) #I choose 16 dims

myeloidcell <- RunUMAP(myeloidcell, dims = 1:16, min.dist = 0.01, spread = 2, verbose = FALSE, seed.use = 42) #I choose 16

#Visualize plot
DimPlot(myeloidcell, raster = F, label = T)

#Find neighbors and clusters
seed.use = 42
myeloidcell <- FindNeighbors(myeloidcell, dims = 1:16, verbose = FALSE)
myeloidcell <- FindClusters(myeloidcell, verbose = FALSE, resolution = c(0.1, 0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2), random.seed = 42)

DimPlot(myeloidcell, group.by = "RNA_snn_res.0.1")  #5 clusters
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.2", label = TRUE) # I choose this one with 8 clusters
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.3", label = TRUE) # 9 clusters
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.4")
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.6")
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.7")
DimPlot(myeloidcell, group.by = "RNA_snn_res.0.8")
DimPlot(myeloidcell, group.by = "RNA_snn_res.1.0")
DimPlot(myeloidcell, group.by = "RNA_snn_res.1.2")

DimPlot(myeloidcell, group.by = "Disease_Status", raster = FALSE, label = TRUE)

#Choose clustering resolution and Plot
Idents(myeloidcell) <- "RNA_snn_res.0.2"

##### DEG Markers
myeloidcell.markers <- FindAllMarkers(myeloidcell, 
                             only.pos = TRUE, 
                             min.pct = 0.25, 
                             logfc.threshold = 0.25,
                             slot = "data")

top10myeloidcell <- myeloidcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top20myeloidcell <- myeloidcell.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
View(top20myeloidcell)
write.csv(top10myeloidcell, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/top10myeloidcell.markers_res0.2.csv')
write.csv(top20myeloidcell, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/top20myeloidcell.markers_res0.2.csv')
write.csv(myeloidcell.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/myeloidcell.markers_res0.2.csv')

myeloidcell.markers.LAF <- read.csv('/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/myeloidcell.markers_res0.2.csv')

#Save files
#saveRDS(myeloidcell, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/myeloidcell.rds") #-- saved on 09/11/2024
#myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/myeloidcell.rds")


#check cell types
FeaturePlot(myeloidcell, features = c("CD14", "CCR2", "SELL", "S100A8", # Classical Mo
                                      "FCGR3B", "FCGR3A", "CX3CR1", "ITGAL")) # Non-classical Mo
FeaturePlot(myeloidcell, features = c("CD14", "CD163", "CD68")) # Macrophages
FeaturePlot(myeloidcell, features = c("CD1C", #cDC2
                                      "CLEC9A", "XCR1", "BATF3",# cDC1
                                      "CD207", "EPCAM", "KRT5", "KRT14", "IL15", "IL34")) #langherans


#Figure out difference between clusters 1 and 0
test1.2markers <- FindMarkers(myeloidcell, 
                              only.pos = FALSE,
                              ident.1 = "1",
                              ident.2 = "2",
                              min.pct = 0.15, 
                              logfc.threshold = 0.25,
                              slot = "data")
test1.2markers$ratio <- test1.2markers$pct.1/test1.2markers$pct.2
test1.2markers
View(test1.2markers)

tibble(myeloidcell@meta.data) %>% select(Clustlabs, RNA_snn_res.0.2, singlr_hpca_main_labels, singlr_hpca_fine_labels) %>% View()


#Load in new cell labels
LAF_myeloidlabs <- read.csv(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newname_LAF_myeloidcell_labels_res.0.2.csv",sep = ";") %>% 
  mutate(Cluster = factor(Cluster, levels = unique(.$Cluster))) %>%
  distinct(Cluster, .keep_all = TRUE) %>%
  mutate(Myeloidcell_labs = factor(Myeloidcell_labs, levels = unique(.$Myeloidcell_labs)))

View(LAF_myeloidlabs)

Idents(myeloidcell) <- "RNA_snn_res.0.2"
Idents(myeloidcell) #good we are on RNA_snn_res.0.2 cuz 9 clusters total

#Add clustlabs to myeloidcellsubcluster metadata
LAF_myeloidcell_labels <- data.frame(Cluster = myeloidcell$RNA_snn_res.0.2) %>%
  rownames_to_column(var = "Cells") %>%
  inner_join(LAF_myeloidlabs, by = "Cluster") %>%
  column_to_rownames(var = "Cells") %>%
  select(Myeloidcell_labs)

View(LAF_myeloidcell_labels)

myeloidcell <- AddMetaData(object = myeloidcell, metadata = LAF_myeloidcell_labels$Myeloidcell_labs, col.name = "Myeloidcell_labs") #Add Myeloidcell_labs

Idents(myeloidcell) <- "Myeloidcell_labs" #good we are on RNA_snn_res.0.2
DimPlot(myeloidcell, label = TRUE)

DiseaseCols <- c("Control" = "#30E3DF", "SSc" = "#F94A29")

#Plot
clust1 <- DimPlot(myeloidcell, group.by = "Myeloidcell_labs", label = FALSE, raster = FALSE, repel = TRUE)
clust1

plot2 <- LabelClusters(plot = clust1, id = "Myeloidcell_labs", color = unique(ggplot_build(clust1)$data[[1]]$colour), 
                       repel = TRUE, force = 80, force_pull = 0.5, bg.color = "black", bg.r = 0.05, #force 25
                       size = 4.5) +
  ggtitle("Myeloid Subclustering Lafyatis") 

plot2


#Save plot
ggplot2::ggsave(filename = "Final_Myeloid_Subclustering_LAF_RES_0.2.png",
                plot = plot2, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")

clustdis <- DimPlot(myeloidcell, group.by = "Disease_Status", cols = DiseaseCols, label = FALSE, raster = FALSE, repel = FALSE)
clustdis
plotdis <- LabelClusters(plot = clustdis, id = "Disease_Status", color = unique(ggplot_build(clustdis)$data[[1]]$colour), 
                       repel = TRUE, force = 5, force_pull = 0.5, bg.color = "black", bg.r = 0.05, #force 25
                       size = 4.5) +
  ggtitle("Myeloid Subclustering Lafyatis") 
plotdis

#Save plot
ggplot2::ggsave(filename = "Disease_Status_Myeloid_Subclustering_LAF_RES_0.2.png",
                plot = plotdis, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")





#vIOLIN plots
VlnPlot(myeloidcell, features = c("HLA-DRB5", "IFI27", "IFI6", "ISG15", "IFI44L", "IFITM3"), cols = DiseaseCols, group.by = "Disease_Status")
VlnPlot(myeloidcell, features = c("ISG20"), cols = DiseaseCols, group.by = "Disease_Status")
VlnPlot(myeloidcell, features = c("HLA-DRB5"), cols = DiseaseCols, group.by = "Disease_Status")


# Assuming `myeloidcell` is a Seurat object, extract the data for plotting:
features <- c("HLA-DRB5", "IFI27", "IFI6", "ISG15", "IFI44L", "IFITM3")
data <- FetchData(myeloidcell, vars = c(features, "Disease_Status"))

# Transform the data to long format for ggplot2
data_long <- data %>%
  pivot_longer(cols = all_of(features), names_to = "Feature", values_to = "Expression")

# Plot using ggplot2
featplot<- ggplot(data_long, aes(x = Disease_Status, y = Expression, fill = Disease_Status)) +
  geom_violin(trim = TRUE, scale = "width", alpha = 0.7) + # Violin plot
  geom_jitter(aes(color = Disease_Status), size = 0.7, width = 0.2, alpha = 0.6) + # Overlay points
  facet_wrap(~ Feature, scales = "free_y") + # One subplot per feature
  scale_fill_manual(values = DiseaseCols) +  # Custom colors for violins
  scale_color_manual(values = DiseaseCols) + # Custom colors for points
  theme_minimal() +
  labs(x = "Disease Status", y = "Expression", title = "Feature Expression by Disease Status Lafyatis") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(hjust = 0.5,size = 20))

featplot

#Save plot
ggplot2::ggsave(filename = "Disease_Status_Myeloid_Feature_Expression_LAF.png",
                plot = featplot, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")

#################### SAVE RDS ####################
#saveRDS(myeloidcell, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/LAF_myeloidcell.rds") #-- saved on 08/11/2024
#saveRDS(myeloidcell, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds") #-- saved on 04/04/2025

myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds")



# ==> continue on to LAF_submyeloidDEGS.R

FeaturePlot(myeloidcell, features = c("IFI27", "FCGR3A", "FCN1"))





clust1 <- DimPlot(myeloidcell, group.by = "RNA_snn_res.0.2", label = TRUE, raster = FALSE, repel = TRUE)
clust1

s






cells <- WhichCells(myeloidcell, expression = FOLR2 > 1 & IFI27 > 1, slot = "data")
FeaturePlot(object = myeloidcell,
            features = c("FOLR2", "IFI27"),
            reduction = "umap", pt.size = 0.8, blend = TRUE, blend.threshold = 1, order = T, cells = cells)



fp <- FeaturePlot(myeloidcell, features = c("RNASE1", "SELENOP", "C1QA", "FOLR2", "MS4A4A", "SLC40A1",
                                             "IFI27", "IFI6", "IFITM3",
                                             "CD14", "CD209", "CD68", "CD163"))
fp

ggplot2::ggsave(filename = "FP_Myeloid_Feature_Expression_LAF.png",
                plot = fp, 
                device = "png", 
                path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs", 
                width = 1920, #1000
                height = 1080, #700
                dpi = 150, #150
                units = "px")









top20myeloidcell <- myeloidcell.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)

top20myeloidcell <- read.csv('/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/top20myeloidcell.markers_res0.2.csv')
#(myeloidcell.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/Tables/myeloidcell.markers_res0.2.csv')
top20myeloidcell












































############################# Run Myeloid Degs ####################################






#create identical object for testzonesubtypefinal
Idents(df) <- "Clustlabs"
testzonesubtypefinal <- subset(df, idents = c("Mf", "DC"))
unique(testzonesubtypefinal$Clustlabs)
testzonesubtypefinal$Clustlabs <- fct_drop(testzonesubtypefinal$Clustlabs)
unique(testzonesubtypefinal$Clustlabs)

testzonesubtypefinal <- ScaleData(testzonesubtypefinal, features = rownames(testzonesubtypefinal))






#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#




#±#±#±#±#±#±#±#±#±#±#± DC #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Clustlabs"
unique(testzonesubtypefinal$Clustlabs)

#Subset testzonesubtypefinal to just DC
tzsubfinDC <- subset(testzonesubtypefinal, idents = "DC")
table(tzsubfinDC$Clustlabs)

#Set idents
Idents(tzsubfinDC) <- tzsubfinDC$Disease_Status

#DE Testing
tzsubfinDC_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfinDC,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = TRUE,
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfinDC_DE_SSc_vs_Ctrl$ratio <- tzsubfinDC_DE_SSc_vs_Ctrl$pct.1/tzsubfinDC_DE_SSc_vs_Ctrl$pct.2

tzsubfinDC_DE_SSc_vs_Ctrl <- tzsubfinDC_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "DC") %>%
  arrange(desc(avg_log2FC))

tzsubfinDC_DE_SSc_vs_Ctrl <- subset(tzsubfinDC_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfinDC_DE_SSc_vs_Ctrl)


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#






#±#±#±#±#±#±#±#±#±#±#± Mf #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Clustlabs"
unique(testzonesubtypefinal$Clustlabs)

#Subset testzonesubtypefinal to just Mf
tzsubfinMf <- subset(testzonesubtypefinal, idents = "Mf")
table(tzsubfinMf$Clustlabs)

#Set idents
Idents(tzsubfinMf) <- tzsubfinMf$Disease_Status

#DE Testing
tzsubfinMf_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfinMf,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = TRUE,
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfinMf_DE_SSc_vs_Ctrl$ratio <- tzsubfinMf_DE_SSc_vs_Ctrl$pct.1/tzsubfinMf_DE_SSc_vs_Ctrl$pct.2

tzsubfinMf_DE_SSc_vs_Ctrl <- tzsubfinMf_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "Mf") %>%
  arrange(desc(avg_log2FC))

tzsubfinMf_DE_SSc_vs_Ctrl <- subset(tzsubfinMf_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(tzsubfinMf_DE_SSc_vs_Ctrl)



#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#



#----------------------------Combine all dataframes into one df------------------------#
tzsubfinMMDegs <- tzsubfinDC_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfinMf_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames()
head(tzsubfinMMDegs)
dim(tzsubfinMMDegs)
View(tzsubfinMMDegs)

#saveRDS(tzsubfinMMDegs, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/tzsubfinMMDegs.rds")







length(tzsubfinMMDegs$gene) #1019 DEGs total
length(grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",tzsubfinMMDegs$gene)) #107 DEGs

#clean it
tzsubfinMMDegsfilt1 <- tzsubfinMMDegs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",tzsubfinMMDegs$gene),] %>%
  filter(p_val_adj < 0.05) %>%
  filter(avg_log2FC > 0.5) %>%
  group_by(CellType) %>%
  top_n(20, avg_log2FC) %>%
  ungroup()

length(tzsubfinMMDegs$gene) #unfiltered length = 1019 DEGs
length(tzsubfinMMDegsfilt1$gene) #filtered length = 40 DEGs
View(tzsubfinMMDegsfilt1)
dim(tzsubfinMMDegsfilt1)
tzsubfinMMDegsfilt1

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#Volcano Plot = one sided
MMDEGsVolPlot <- tzsubfinDC_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfinMf_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames()

MMDEGsVolPlot <- MMDEGsVolPlot[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",MMDEGsVolPlot$gene),]

library(EnhancedVolcano)

png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/Ctrl_vs_SSc_MM_DEG_VolPlot.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

EnhancedVolcano(MMDEGsVolPlot, x = "avg_log2FC", y = "p_val_adj", lab = MMDEGsVolPlot$gene,
                FCcutoff = 0.5, pCutoff = 0.05,
                title = "Volcano Plot of SSc-upregulated DEGs", subtitle = NULL, 
                drawConnectors = TRUE) +
  theme(
    plot.margin = margin(t = 0.25, r = 1, b = 0.25, l = 0.25, unit = "cm") # Adjust margins as needed
  )

dev.off()



#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# START BUILDING HEATMAP #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 
#install respective packages and load libraries
require("ComplexHeatmap")
require("circlize")

#Load in color palettes:
z_score_MMDEG <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
z_score_cols <- colorRamp2(c(-2, 0, 2, 4), viridis(20)[c(1,3,5,20)]) #17

GSEAzscore <- colorRamp2(c(-4, -2, 0, 2, 4), viridis(20)[c(1, 3, 5, 15, 20)])
pozscore <- colorRamp2(c(-4, -2, 0, 2, 4), viridis(5)[c(1, 2, 3, 4, 5)])
ColMMDEGs_subtype_fin <- c("DC" = "#EBE681","Mf" = "#0DC8CE")

unique(testzonesubtypefinal$Clustlabs)

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
tzsubfin_MMmarkp <- tzsubfinMMDegsfilt1 %>% 
  distinct(gene, .keep_all = TRUE) #%>%
#filter(!(gene %in% c("MIR3687-2", "SERPINH1", "VCAN", "S100A8", "S100A9", "NBPF14", "IL1R2", "SIGLEC1",
#                    "RNF141", "BAG3", "LILRA1", "NPHS1", "STXBP5", "RANP1", "SNORD68", "PABPC1")))

#tzsubfin_MMmarkp$gene

View(tzsubfin_MMmarkp)
dim(tzsubfinMMDegsfilt1)
dim(tzsubfin_MMmarkp)

# Create matrix for ComplexHeatMap input
tzsubfin_MMmat <- testzonesubtypefinal@assays$RNA@scale.data[tzsubfin_MMmarkp$gene,] #subset scale.data on sig monomacro SSC_vs_Control DEGS
View(testzonesubtypefinal@meta.data)
# Create a data frame with the metadata for each sample
tzsubfin_metadataDE_mm = data.frame('Disease_Status' = factor(testzonesubtypefinal$Disease_Status, levels = c("Control", "SSc")),
                                    'Tissue' = testzonesubtypefinal$Tissue,
                                    'Patient_ID' = testzonesubtypefinal$SimpName,
                                    row.names = colnames(tzsubfin_MMmat)) 

#Order the column annotations based per cluster then per disease status
########## col_order <- order(metadata$Clusters, metadata$Disease_Status, metadata$Disease_Subtype)
#tzsubfin_col_orderDE_mm <- with(tzsubfin_metadataDE_mm, order(Clusters, fct_rev(Disease_Subtype), Disease_Activity))


# Set up the row and column annotations
tzsubfin_ha_col_mm = HeatmapAnnotation(df = tzsubfin_metadataDE_mm, which = "column", 
                                       col = list(Disease_Status = c("Control" = "#30E3DF", "SSc" = "#F94A29"),
                                                  Tissue = c("Skin" = "#FFDBAC")),
                                       annotation_label = c(Disease_Status = "Disease Status",
                                                            Tissue = "Tissue",
                                                            Patient_ID = "Patient ID"),
                                       annotation_name_gp = gpar(fontface="bold"),
                                       show_legend = FALSE)

testHA_top = HeatmapAnnotation(empty = anno_empty(border = FALSE, height = unit(5, "mm")),
                               show_legend = FALSE)


#rownames(tzsubfin_MMmat)
#gts_tzsubfin_MMDEGs <- rownames(tzsubfin_MMmat)[c(1:3, 5, 7, 9, 10, 11, 12, 15, 17, 18, 19, 20, 21, 22, 26, 27, 29, 30, 31, 34, 
#                                                  35, 39, 40, 43)]

#tzsubfin_haright <- rowAnnotation(foo = anno_mark(at = which(rownames(tzsubfin_MMmat) %in% gts_tzsubfin_MMDEGs),
#                                                 labels = rownames(tzsubfin_MMmat)[rownames(tzsubfin_MMmat)%in%gts_tzsubfin_MMDEGs],
#                                                 labels_gp = gpar(fontsize=7),
#                                                 extend = unit(0, "mm"),
#                                                 link_width = unit(5, "mm"),
#                                                 link_gp = gpar(lineheight = 0.01)))
View(tzsubfin_MMmat)
split_col_heatmm <- data.frame(Clusters = testzonesubtypefinal$Clustlabs, Subtype = factor(testzonesubtypefinal$Disease_Status, levels = c("Control", "SSc")))
dim(tzsubfinMMDegsfilt1)
dim(tzsubfin_MMmat)
#Make heatmap
tzsubfin_heatmm <- ComplexHeatmap::Heatmap(tzsubfin_MMmat, 
                                           col = z_score_MMDEG,
                                           cluster_rows = TRUE,
                                           cluster_row_slices = FALSE,
                                           row_order = rownames(tzsubfin_MMmat),
                                           row_split = tzsubfin_MMmarkp$CellType,
                                           row_gap = unit(c(2), "mm"),
                                           #column_order = rownames(tzsubfin_metadataDE_mm[tzsubfin_col_orderDE_mm,]), #extract cellnames ordered by annotation ordering
                                           column_split = split_col_heatmm, #data.frame(tzsubfin_metadataDE_mm$Clusters, tzsubfin_metadataDE_mm$Disease_Subtype),
                                           cluster_columns = FALSE,
                                           cluster_column_slices = FALSE,
                                           top_annotation = tzsubfin_ha_col_mm,
                                           column_labels = colnames(tzsubfin_MMmat),
                                           column_title_gp = gpar(fontsize = 0),
                                           column_gap = unit(c(1, 4, 1), "mm"),
                                           show_column_dend = TRUE,
                                           show_column_names = FALSE,
                                           show_row_names = TRUE,
                                           show_heatmap_legend = FALSE,
                                           #right_annotation = tzsubfin_haright,
                                           row_names_gp = gpar(fontsize = 8),
                                           use_raster = FALSE)

#Create Legends
tzsubfin_mmlgd1 = Legend(col_fun = z_score_MMDEG, 
                         title = "Z-Score")

# tzsubfin_mmlgd3 = Legend(labels = levels(split_col_heatmm$Clusters), 
#                      legend_gp = gpar(fill = ColMMDEGs_subtype_fin), title = "Clusters")

tzsubfin_mmlgd4 = Legend(labels = c("Control", "SSc"), 
                         legend_gp = gpar(fill = c("#30E3DF", "#F94A29")), 
                         title = "Disease Status")

tzsubfin_mmlgd6 = Legend(labels = c("Skin"), 
                         legend_gp = gpar(fill = c("#FFDBAC")), 
                         title = "Tissue")


#pack legends
tzsubfin_mm_pd = packLegend(tzsubfin_mmlgd1, tzsubfin_mmlgd4, tzsubfin_mmlgd6, column_gap = unit(5, "mm"))

#concatenate heatmap with topannotation
ht_list <- testHA_top %v% tzsubfin_heatmm


require(GetoptLong)  # for the function qq()
group_block_anno = function(group, empty_anno, gp = gpar(), 
                            label = NULL, label_gp = gpar()) {
  
  seekViewport(qq("annotation_@{empty_anno}_@{min(group)}"))
  loc1 = deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
  seekViewport(qq("annotation_@{empty_anno}_@{max(group)}"))
  loc2 = deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))
  
  seekViewport("global")
  grid.rect(loc1$x, loc1$y, width = loc2$x - loc1$x, height = loc2$y - loc1$y, 
            just = c("left", "bottom"), gp = gp)
  if(!is.null(label)) {
    grid.text(label, x = (loc1$x + loc2$x)*0.5, y = (loc1$y + loc2$y)*0.5, gp = label_gp)
  }
}

#Draw Heatmap with Legends
png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/Ctrl_vs_SSc_HEATMAP.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

draw(ht_list,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = tzsubfin_mm_pd, 
     heatmap_legend_side = "right",
     column_title ="Myeloid DEGs Controls vs SSc", 
     column_title_gp = gpar(fontsize = 20))

group_block_anno(1:2, "empty", gp = gpar(fill = "#EBE681"), label = "Dendritic cell")
group_block_anno(3:4, "empty", gp = gpar(fill = "#0DC8CE"), label = "Macrophage")


dev.off()






######## DEG MARKERS 8th March 2026 --> verify M2-mf cluster markers for staining antibody selection
##### DEG Markers
myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds")

Idents(myeloidcell) #good so we're on the Myeloidcell_labs ident
newname_myeloidcell.markers <- FindAllMarkers(myeloidcell, 
                                              only.pos = TRUE, 
                                              min.pct = 0.25, 
                                              logfc.threshold = 0.25,
                                              slot = "data")
newname_myeloidcell.markers$ratio <- newname_myeloidcell.markers$pct.1/newname_myeloidcell.markers$pct.2

#View(newname_myeloidcell.markers)

M2Mf_top10clustermarkers <- newname_myeloidcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "M2_Mf")
M2Mf_top20clustermarkers <- newname_myeloidcell.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "M2_Mf")
M2Mf_clustermarkers <- newname_myeloidcell.markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "M2_Mf")

#test the cluster markers
View(M2Mf_top10clustermarkers)
View(M2Mf_top20clustermarkers)
View(M2Mf_clustermarkers)

#save them
#write.csv(M2Mf_top10clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/M2Mf_top10clustermarkers_res0.2.csv')
#write.csv(M2Mf_top20clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/M2Mf_top20clustermarkers_res0.2.csv')
#write.csv(M2Mf_clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/M2Mf_clustermarkers_res0.2.csv')


FeaturePlot(myeloidcell, features = c("MSR1", "MRC1", "CD209", # literature M2 markers
                                      "LGMN", "CD163", "FOLR2", "LILRB5", "IFI27", "IFITM3", "CD86", "CD68", "SPP1")) # Non-classical Mo




unique(myeloidcell$Myeloidcell_labs)
Idents(myeloidcell) <- "Myeloidcell_labs"
M2_Mf <- subset(myeloidcell, idents = c("M2_Mf")) #subset Mf cell
# Subset to SSc cells only — adjust the column name and label to match yours
#M2_Mf <- subset(M2_Mf, subset = Disease_Status == "SSc")

# Sanity check
table(M2_Mf$Disease_Status)

#1.- Spearman correlation --> find correlated marker genes to IFI27
expr_matrix <- GetAssayData(M2_Mf, slot = "data")
ifi27_expr <- as.numeric(expr_matrix["IFI27", ])

correlations <- apply(expr_matrix, 1, function(gene_expr) {
  cor(ifi27_expr, as.numeric(gene_expr), method = "spearman")
})

cor_df <- data.frame(
  gene = names(correlations),
  spearman_rho = correlations
) |> arrange(desc(spearman_rho)) |> filter(gene != "IFI27")

# Visualization: bar plot of top 30 correlated genes
cor_df |> head(30) |>
  ggplot(aes(x = reorder(gene, spearman_rho), y = spearman_rho)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(title = "Genes most correlated with IFI27 (Spearman)",
       x = NULL, y = "Spearman ρ") +
  theme_classic()





expr_matrix <- GetAssayData(M2_Mf, slot = "data")  # log-normalized

ifi27_expr <- expr_matrix["IFI27", ]

correlations <- apply(expr_matrix, 1, function(gene_expr) {
  cor(ifi27_expr, gene_expr, method = "spearman")
})

sort(correlations, decreasing = TRUE) |> head(50)






#2. IFI27-high vs IFI27-low DEG within the cluster
ifi27_counts <- as.numeric(GetAssayData(M2_Mf, slot = "data")["IFI27", ])
M2_Mf$IFI27_group <- ifelse(ifi27_counts > 0, "IFI27_pos", "IFI27_neg")

# Step 2: run FindMarkers
Idents(M2_Mf) <- "IFI27_group"
ifi27_markers <- FindMarkers(
  M2_Mf,
  ident.1 = "IFI27_pos",
  ident.2 = "IFI27_neg",
  min.pct = 0.1,
  logfc.threshold = 0.25
)
ifi27_markers$gene <- rownames(ifi27_markers)

# Visualization: volcano plot
ifi27_markers |>
  mutate(
    significant = p_val_adj < 0.05 & abs(avg_log2FC) > 0.5,
    label = ifelse(significant & avg_log2FC > 0.5, gene, NA)
  ) |>
  ggplot(aes(x = avg_log2FC, y = -log10(p_val_adj), 
             color = significant, label = label)) +
  geom_point(alpha = 0.6) +
  ggrepel::geom_text_repel(size = 3, max.overlaps = 20) +
  scale_color_manual(values = c("grey70", "firebrick")) +
  geom_vline(xintercept = c(-0.5, 0.5), linetype = "dashed") +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  labs(title = "IFI27-positive vs IFI27-negative cells (within M2_Mf)",
       x = "avg log2FC", y = "-log10(adj p-value)") +
  theme_classic() +
  theme(legend.position = "none")





###########3. Module score
# Step 1: add ISG module score
isg_genes <- list(c("IFITM1",
                    "OAS2",
                    "IFI27",
                    "IFI6",
                    "IFI44L",
                    "ISG15",
                    "STAT1",
                    "LY6E",
                    "SAMD9L",
                    "EPSTI1",
                    "IFI27L2",
                    "IFITM3",
                    "MX1",
                    "TAPBP",
                    "IFIT3",
                    "UBE2L6",
                    "IFIT2",
                    "APOBEC3A",
                    "OAS3",
                    "NMI",
                    "IFITM2",
                    "MX2",
                    "TAP1",
                    "IRF1",
                    "SOCS3",
                    "SAMHD1",
                    "IFI16",
                    "ISG20"
))

# Keep only genes actually present in the object
isg_genes[[1]] <- isg_genes[[1]][isg_genes[[1]] %in% rownames(M2_Mf)]

M2_Mf <- AddModuleScore(M2_Mf,
                        features = isg_genes,
                        name = "ISG_score"
)
# Note: Seurat appends "1" → stored as M2_Mf$ISG_score1

# Visualization option A: UMAP colored by ISG score
FeaturePlot(M2_Mf, features = "ISG_score1", 
            cols = c("lightgrey", "firebrick")) +
  labs(title = "ISG module score on M2_Mf cells")

# Visualization option B: correlate ISG score with all genes
isg_score <- M2_Mf$ISG_score1
expr_matrix <- GetAssayData(M2_Mf, slot = "data")

isg_cor <- apply(expr_matrix, 1, function(g) {
  cor(isg_score, as.numeric(g), method = "spearman")
})

isg_cor_df <- data.frame(
  gene = names(isg_cor),
  rho = isg_cor
) |> arrange(desc(rho)) |>
  filter(!gene %in% isg_genes[[1]])  # remove the ISGs themselves

# Bar plot of top 30 M2 genes correlated with ISG score
isg_cor_df |> head(30) |>
  ggplot(aes(x = reorder(gene, rho), y = rho)) +
  geom_col(fill = "darkorange") +
  coord_flip() +
  labs(title = "M2 genes most correlated with ISG module score",
       x = NULL, y = "Spearman ρ") +
  theme_classic()




####4.% Double-Positive Cells = good method
# Define your candidate M2 markers to test
head(M2Mf_clustermarkers)
candidate_markers <- unique(M2Mf_clustermarkers$gene) %>% head(60)

expr <- GetAssayData(M2_Mf, slot = "data")
ifi27_pos <- as.numeric(expr["IFI27", ]) > 0

results <- lapply(candidate_markers, function(gene) {
  if (!gene %in% rownames(expr)) return(NULL)
  gene_pos <- as.numeric(expr[gene, ]) > 0
  data.frame(
    gene            = gene,
    pct_IFI27pos_also_genepos = sum(ifi27_pos & gene_pos) / sum(ifi27_pos),
    pct_genepos_also_IFI27pos = sum(ifi27_pos & gene_pos) / sum(gene_pos),
    n_double_pos    = sum(ifi27_pos & gene_pos),
    n_IFI27_pos     = sum(ifi27_pos)
  )
}) |> bind_rows() |> arrange(desc(pct_genepos_also_IFI27pos))

print(results)

# Visualization: dot plot of co-expression rates
results |>
  tidyr::pivot_longer(cols = c(pct_IFI27pos_also_genepos, 
                               pct_genepos_also_IFI27pos),
                      names_to = "metric", values_to = "pct") |>
  ggplot(aes(x = reorder(gene, pct), y = pct, fill = metric)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("steelblue", "firebrick"),
                    labels = c("% of IFI27+ cells also expressing gene",
                               "% of gene+ cells also expressing IFI27")) +
  labs(title = "Co-expression rates: IFI27 vs M2 candidate markers",
       x = NULL, y = "% cells", fill = NULL) +
  theme_classic() +
  theme(legend.position = "bottom")

ggsave("LAFYATIS_M2MF_CoExpression.png",width = 14,      # wider for the x-axis labels
       height = 20,     # much taller to space out the y-axis genes
       dpi = 300,
       units = "in",
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024")










###########################################################################################


unique(myeloidcell$Myeloidcell_labs)
Idents(myeloidcell) <- "Myeloidcell_labs"
M2_Mf <- subset(myeloidcell, idents = c("M2_Mf")) #subset Mf cell


# Get the log-normalized expression matrix for your M2_Mf object
expr <- GetAssayData(M2_Mf, slot = "data")  # log-normalized counts

candidates <- c("CD68", "MS4A4A", "IFI27", "LGMN", 
                "RNASE1", "C1QA", "CD163", "MRC1", 
                "FOLR2", "SELENOP", "DAB2", "F13A1")

# Filter to candidates present in the object
candidates <- candidates[candidates %in% rownames(expr)]

# Compute mean expression per gene, split by condition
library(dplyr)

meta <- M2_Mf@meta.data
results <- lapply(candidates, function(gene) {
  gene_expr <- as.numeric(expr[gene, ])
  df <- data.frame(
    expression = gene_expr,
    condition  = meta$Disease_Status  # adjust to your column name
  )
  df %>%
    group_by(condition) %>%
    summarise(
      mean_expr     = round(mean(expression), 3),
      median_expr   = round(median(expression), 3),
      pct_expressed = round(mean(expression > 0), 3)
    ) %>%
    mutate(gene = gene)
}) %>% bind_rows()

print(results)
write.csv(results, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/M2_Mf_mean_expression_by_condition.csv", row.names = FALSE)


# visualize

library(ggplot2)

results %>%
  ggplot(aes(x = reorder(gene, mean_expr), y = mean_expr, fill = condition)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Control" = "steelblue", "SSc" = "firebrick")) +
  labs(title = "LAFYATIS - Candidate Marker Mean-normalized expression in M2_Mf cluster",
       x = NULL, y = "Mean log-normalized expression",
       fill = "Condition") +
  theme_classic()

ggsave("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/M2_Mf_mean_expression_barplot.pdf", width = 10, height = 6, dpi = 300)
