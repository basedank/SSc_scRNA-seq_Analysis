#03-12-2023 McCleary Seurat Obj on Megadf-DN

#Today I'm trying to run the Seurat Pipeline (only to load in the object) on the 
#megadf of AmitLab dataset that I created in the file titled 
#"03-08-2023-Concatenate Megadb-DN.R"

#In lines 33-98 I append dataset metadata to the Seurat object metadata in order 
#to be able to subset downstream analyses by these data


#03-12-2023: I finished appending dataset metadata to Seurat object metadata -->
#fixed metadata "lSSc vs LSSC" and "skin" vs "Skin" data breakups

#03-15-2023: EDIT—fixing the mt gene % disappearing
#Solution chosen: fread-in the megadf & set rownames to col1 (containing feature names),
#then delete that old col1 (lines 29-33). From here, proceed normally through the
#Seurat pipeline

#03-23-2023: I forgot to subset the dataset by QC metrics before running rest of pipeline
#so I am doing that now: mega <- subset(mega, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 30)

######################################################################################
library(Seurat)
library(SeuratData)
library(SeuratDisk)
library(Polychrome)
library(patchwork)
library(dplyr)
library(ggplot2)
library(glmGamPoi)
library(BiocManager)
library(data.table)
library(svglite)
library(ggrepel)
library(scCustomize)
library(tidyverse)

#########################Read in RDS

#mega <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/mega_SPA.rds")
nlmega <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/nlmega.rds")
#nlmega.small <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/nlmega.small(SinglR).rds")
stromal <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/stromal.rds")
tcell <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcell.rds")
#pred.tcellbach <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/pred.tcell.bach.rds")
monomacro <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/monomacro.rds")
bcell <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/bcell.rds")
PBMC <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/PBMC.rds")
tc <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/tc.RDS")
Colnlmega

NewColnlmega <- stack(Colnlmega) %>%
  mutate(New = c("#fff875", #0 = 1 #fff875
                 "#ffbfde", #1
                 "#feff9d", #2
                 "#fe86c2", #3 = 4 #fe86c2
                 "#7A93FD", #4
                 "#ebbb95", #5
                 "#ffb6a5", #6 = 3 #ffb6a5
                 "#cffe9a", #7
                 "#fea4f2", #8 = 5 #fea4f2
                 "#feca81", #9 = 2 #feca81
                 "#eddbfe", #10 = 7 #eddbfe
                 "#a3bbfe", #11 = 8 #a3bbfe
                 "#C1EBDD", #12
                 "#b7ecbe", #13
                 "#eb9595", #14
                 "#9dcdfe", #15 = 9 #9dcdfe
                 "#92eaff", #16 = 10 #92eaff
                 "#e0b6ed", #17
                 "#d9a6fe", #18 = 6 #d9a6fe
                 "#F85F66", #19
                 "#b6c5ec", #20
                 "#77475A", #21
                 "#89fefe", #22 = 12 #89fefe
                 "#CBC3FF", #23
                 "#00e0d4", #24 = 11 #00e0d4
                 "#90fe9a", #25 = 13 #90fe9a
                 "#FF0DE0", #26
                 "#60F5C5" #27 = 14 #cffe9a
                 )) %>%
  select(ind, New) %>%
  tibble() %>%
  mutate(ind = as.character(ind)) %>%
  deframe()

NewColnlmega
#saveRDS(NewColnlmega, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/NewColnlmega.rds")

V2NewColnlmega <- stack(Colnlmega) %>%
  mutate(New = c("#971e05", #0 = 1 #fff875
                 "#Daa6bf", #1
                 "#Ffe163", #2
                 "#d5a646", #3 = 4 #fe86c2
                 "#7A93FD", #4
                 "#Cba17f", #5
                 "#e06337", #6 = 3 #ffb6a5
                 "#Bb680c", #7
                 "#3c7942", #8 = 5 #3c7942 #2a572e
                 "#e2b7b3", #9 = 2 #feca81
                 "#Baa9c9", #10 = 7 #eddbfe
                 "#5ea6a2", #11 = 8 #a3bbfe
                 "#73d4b3", #12
                 "#53c95e", #13
                 "#d15d57", #14
                 "#3dbbc7", #15 = 9 #9dcdfe
                 "#25469C", #16 = 10  #259c90
                 "#3d94c7", #17
                 "#6ca163", #18 = 6 #d9a6fe
                 "#Dc0a0a", #19
                 "#3dc7b1", #20
                 "#77475A", #21
                 "#E65dcc", #22 = 12 #89fefe
                 "#323333", #23
                 "#Ac7bd6", #24 = 11 #00e0d4
                 "#ffbfde", #25 = 13 #90fe9a
                 "#Bb0ca5", #26
                 "#F85F66" #27 = 14 #cffe9a
  )) %>%
  select(ind, New) %>%
  tibble() %>%
  mutate(ind = as.character(ind)) %>%
  deframe()

V2NewColnlmega
#saveRDS(V2NewColnlmega, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/V2NewColnlmega.rds")


#lookup table
lookupNLMEG <- c("0" = "Naive T", 
                 "1" = "Fibro_PTGDS", 
                 "2" = "Fibro_LGR5",
                 "3" = "NK/gdT",
                 "4" = "Pericyte", 
                 "5" = "Fibro_POSTN", 
                 "6" = "sT_eff", 
                 "7" = "Endo",
                 "8" = "DC",
                 "9" = "Mf",
                 "10" = "CD14+ Mo", #make sure this is right
                 "11" = "B",
                 "12" = "Krt",
                 "13" = "Fibro_COMP/SFRP2/PTGDS",
                 "14" = "Fibro_EGR1/EFEMP1",
                 "15" = "CD16+ Mo", #make sure this is right
                 "16" = "T", 
                 "17" = "Fibro_COCH",
                 "18" = "Mast", 
                 "19" = "SMC",
                 "20" = "Fibro_SFRP1",
                 "21" = "Mlncyte",
                 "22" = "IFN-I T",
                 "23" = "Cycling Cells",
                 "24" = "Plasma",
                 "25" = "pDC",
                 "26" = "EndoT",
                 "27" = "S100B+/CD8+ T") %>% data.frame() %>% rownames_to_column(var = "old")

#Add clustlabs to nlmega metadata
nlmegclustlabs <- data.frame(old = nlmega$RNA_snn_res.0.8) %>%
  rownames_to_column(var = "Cells") %>%
  inner_join(lookupNLMEG, by = "old") %>%
  column_to_rownames(var = "Cells") %>%
  dplyr::rename("Clustlabs" = ".") %>%
  select(Clustlabs)
head(nlmegclustlabs)

nlmega <- AddMetaData(nlmega, nlmegclustlabs, col.name = "Clustlabs") #Append my Cluster Annots to nlmega metadata
names(nlmega@meta.data)
unique(nlmega@meta.data)[,45]
unique(nlmega$Clustlabs)


#Add multiplex information (ampbatch + well ID) to nlmega metadata
hash <- rownames(nlmega@meta.data)
library(qdap)
ampbatch <- genXtract(hash, "_", "_")
well <- gsub("^.*\\_", "", hash)
ampbatchdf <- ampbatch %>% as_tibble %>% t() %>% as_tibble %>% dplyr::rename(AmpBatch = V1) %>% 
  mutate(rn = hash, Well = well) %>% column_to_rownames("rn")
View(ampbatchdf)
#add the metadata
nlmega <- AddMetaData(nlmega, ampbatchdf, col.name = "AmpBatch") #Append my Cluster Annots to nlmega metadata
nlmega <- AddMetaData(nlmega, ampbatchdf, col.name = "Well") #Append my Cluster Annots to nlmega metadata
#rearrange metadata
nlmega@meta.data <- nlmega@meta.data %>% relocate(46, .after = 1) %>% relocate(47, .after = 2)
View(nlmega@meta.data)

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#


Colnlmega <- readRDS(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/P28nolung.rds")
ColStrom <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Stromal_Comp/P21stromres1.rds")
ColTcell <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/ColTcell.rds")
ColBcell <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/ColBcell.rds")
Colmonomacro <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/Colmonomacro.rds")
Colnewbcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/Colnewbcell.rds")

#P16 <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/P16stromalcols.rds")
#P29 <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/SPA/P29global.rds")

sum(is.na(nlmegs$Disease_Status))
Idents(nlmega) <- "RNA_snn_res.0.8"
nlmegs <- subset(nlmega, idents = c("Control", "SSC"))

nlmegs$Disease_Status[grep("SSC", nlmegs$Disease_Status)] <- "SSc" #grammar
nlmegs$Disease_Subtype[grep("DSSC", nlmegs$Disease_Subtype)] <- "dcSSc" #grammar
nlmegs$Disease_Subtype[grep("LSSC", nlmegs$Disease_Subtype)] <- "lcSSc" #grammar



###################### COLOR PALETTES ########################
P16 = createPalette(16,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P16)
names(P16) <- levels(stromal@meta.data$RNA_snn_res.0.6)
saveRDS(P16, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/P16stromalcols.rds")

Colnewbcell <- createPalette(6,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(Colnewbcell)
names(Colnewbcell) <- levels(newbcell@meta.data$RNA_snn_res.0.3)
saveRDS(Colnewbcell, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/Colnewbcell.rds")

ColmmMyAnnot <- createPalette(8,  c("#ff6961", "#ffb480", "#f8f38d", "#42d6a4", "#08cad1", "#59adf6", "#9d94ff", "#c780e8"))
swatch(ColmmMyAnnot)
names(ColmmMyAnnot) <- levels(mmMyAnnot$RNA_snn_res.0.2)
saveRDS(ColmmMyAnnot, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ColmmMyAnnot.rds")

colamit <- createPalette(53,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(colamit)
names(colamit) <- unique(nlmega$AmitAnnot)

DimPlot(nlmega, cols = colamit, group.by = "AmitAnnot", label = TRUE, raster = FALSE)
##################################################################

#Load in the dataset
mega.counts <- fread("/vast/palmer/scratch/hinchcliff/dan46/megadf.csv", header = TRUE, sep = ",")

#convert data.table to data.frame with features/genes as the rownames ==> input for CreateSeuratObj()
mega.counts <- data.frame(mega.counts[,-1], row.names=mega.counts$'_rn')

#Initialize Seurat object with raw, non-normalized data
mega <- CreateSeuratObject(counts = mega.counts, project = "global", min.cells = 3, min.features = 200)

#check the MT counts in the Seurat object
t <- data.frame(mega@assays$RNA@data)
View(t[grep("^MT-", rownames(t)),])

#Store mt % in metadata and check it
mega <- PercentageFeatureSet(mega, pattern = "^MT-", col.name = "percent.mt")
View(mega@meta.data)

########################Run standard pre-processing pipeline##########################
VlnPlot(mega, features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), ncol = 3, pt.size = 0)

#VlnPlot grouped by patient ID 
VlnPlot(mega, features = c("percent.mt"), group.by = "Patient_ID", pt.size = 0) + 
  NoLegend() +
  geom_hline(yintercept = 30, linetype = "dotted", size = 1, col = "black") +
  theme(axis.text.x=element_blank()) +
  annotate(geom="text", label="30%", x=5, y=30, vjust=-0.5)

##Other plots
FeatureScatter(mega, feature1 = "nCount_RNA", feature2 = "percent.mt") +
  geom_hline(yintercept = 30, linetype = "dotted") +
  scale_x_log10()

FeatureScatter(mega, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")

#Subset data based on QC metrics
mega <- subset(mega, subset = nFeature_RNA > 200 & nFeature_RNA < 2500 & percent.mt < 30)

#Normalize
mega <- NormalizeData(mega, normalization.method = "LogNormalize", scale.factor = 10000)

#FindVariableFeatures
mega <- FindVariableFeatures(mega, selection.method = "vst", nfeatures = 2000)
top10VF <- head(VariableFeatures(mega), 10)
top10VF

#Plot Variable Features
plot1 <- VariableFeaturePlot(mega)
plot2 <- LabelPoints(plot = plot1, points = top10VF)
plot1 + plot2

mega <- ScaleData(mega) #only scale data on the 2000 previously-identified variablefeatures

#mega[['QC']] <- ifelse(mega@meta.data$percent.mt > 30,'High_MT','') #define high mt for later filtering

#VlnPlot(subset(mega, subset = QC == ''), features = c("percent.mt"), group.by = "Patient_ID", pt.size = 0) + 
  #NoLegend() +
  #geom_hline(yintercept = 30, linetype = "dotted", size = 1, col = "black") +
  #theme(axis.text.x=element_blank()) +
  #annotate(geom="text", label="30%", x=5, y=30, vjust=-0.5)

#Run SCTransform()
#system.time(mega <- SCTransform(mega, vars.to.regress = "percent.mt", verbose = TRUE))
#################################################################################


################ Append dataset metadata to Seurat object ##################
md <- read.table(file = "/vast/palmer/scratch/hinchcliff/dan46/idotAmitSkin_sampleMetadata.txt")
#Fix LSSc vs LSSC
md$Group <- gsub("LSSc", "LSSC", md$Group)
#Fix skin vs Skin
md$TISSUE <- gsub("skin", "Skin", md$TISSUE)

#=================================================================#
#Origin.idents are supposed to represent the GSE... file# but got messed up, so
#I had to add them back into the metadata (replaced "global" = project name in
#mega@meta.data$orig.ident with the GSE... #s)
iddf <- sub('\\_.*', '', rownames(mega@meta.data))
mega@meta.data$orig.ident <- iddf

iddf <- as.data.frame(iddf)
names(iddf)[1] <- "Sample_Name"

#=================================================================#

#create lookup table based on Sample_ID's from Seurat object (mega) metadata
new <- iddf
new[,2] <- lapply(iddf, function(x) md$Patient_ID[match(x, md$Sample.Name)]) #CTRL or PT id
new[,3] <- lapply(iddf, function(x) md$Disease[match(x, md$Sample.Name)]) #Disease status: CTRL/SSc
new[,4] <- lapply(iddf, function(x) md$Group[match(x, md$Sample.Name)]) #Disease subtype: CTRL, dSSc or lSSc
new[,5] <- lapply(iddf, function(x) md$TISSUE[match(x, md$Sample.Name)]) #Disease CTRL/SSc
new[,6] <- lapply(iddf, function(x) md$selection_marker[match(x, md$Sample.Name)]) #Flow sorting markers
new[,7] <- lapply(iddf, function(x) md$source_name[match(x, md$Sample.Name)]) #Sample source on body
new[,8] <- lapply(iddf, function(x) md$Gender[match(x, md$Sample.Name)]) #Gender
new[,9] <- lapply(iddf, function(x) md$Age[match(x, md$Sample.Name)]) #Age
new[,10] <- lapply(iddf, function(x) md$Duration[match(x, md$Sample.Name)]) #Disease Duration
new[,11] <- lapply(iddf, function(x) md$Autoantibody_Cat[match(x, md$Sample.Name)]) #Auto Ab
new[,12] <- lapply(iddf, function(x) md$Skin_Score[match(x, md$Sample.Name)]) #Skin score
new[,13] <- lapply(iddf, function(x) md$DU[match(x, md$Sample.Name)]) #DU
new[,14] <- lapply(iddf, function(x) md$DU_Severity[match(x, md$Sample.Name)]) #DU Severity
new[,15] <- lapply(iddf, function(x) md$GI[match(x, md$Sample.Name)]) #GI Score
new[,16] <- lapply(iddf, function(x) md$GI_Severity[match(x, md$Sample.Name)]) #GI Severity
new[,17] <- lapply(iddf, function(x) md$ILD[match(x, md$Sample.Name)]) #ILD
new[,18] <- lapply(iddf, function(x) md$ILD_Severity[match(x, md$Sample.Name)]) #ILD_Severity
new[,19] <- lapply(iddf, function(x) md$FVC[match(x, md$Sample.Name)]) #FVC
new[,20] <- lapply(iddf, function(x) md$DLCO[match(x, md$Sample.Name)]) #DLCO
new[,21] <- lapply(iddf, function(x) md$PHT[match(x, md$Sample.Name)]) #PHT
new[,22] <- lapply(iddf, function(x) md$PAP_mmHG[match(x, md$Sample.Name)]) #PAP
new[,23] <- lapply(iddf, function(x) md$PAP_Severity[match(x, md$Sample.Name)]) #PAP_Severity
new[,24] <- lapply(iddf, function(x) md$Heart[match(x, md$Sample.Name)]) #Heart
new[,25] <- lapply(iddf, function(x) md$EJF[match(x, md$Sample.Name)]) #EJF
new[,26] <- lapply(iddf, function(x) md$Heart_Severity[match(x, md$Sample.Name)]) #Heart_Severity
new[,27] <- lapply(iddf, function(x) md$Myopathy[match(x, md$Sample.Name)]) #Myopathy
new[,28] <- lapply(iddf, function(x) md$Myopathy_Severity[match(x, md$Sample.Name)]) #Myopathy_severity
new[,29] <- lapply(iddf, function(x) md$Renal_SRC[match(x, md$Sample.Name)]) #Renal_SRC
new[,30] <- lapply(iddf, function(x) md$Renal_SRC_Severity[match(x, md$Sample.Name)]) #Renal_SRC_Severity
new[,31] <- lapply(iddf, function(x) md$Joint_Contracture_Synovitis[match(x, md$Sample.Name)]) #Joint Contracture Synovitis
new[,32] <- lapply(iddf, function(x) md$Therapy_DMARDs[match(x, md$Sample.Name)]) #Therapy DMARDS

test <- colnames(md[,c(-1, -2, -3, -5, -9, -8, -4)])

#set colnames that I rearranged
colnames(new) <- c("Sample_ID", "Patient_ID", "Disease_Status", "Disease_Subtype", "Tissue", test)

rownames(new) <- rownames(mega@meta.data) #set rownames to equal Seurat obj meta.data rownames to get rid of NA's upon appendage

#append dataset metadata columns to Seurat object metadata
mega <- AddMetaData(mega, new)
View(mega@meta.data)

####################################################################################

##Continue Seurat pipeline
#perform dim red by PCA and UMAP and TSNE embedding
mega <- RunPCA(mega, verbose = FALSE, features = VariableFeatures(object = mega))
#print(mega[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(mega, dims = 1:2, reduction = "pca")
#DimPlot(mega, reduction = "pca")

?DimHeatmap
UpdateSeuratObject(nlmega)
Version(nlmega)
View(nlmega)
print(nlmega[["pca"]], dims = 1:5, nfeatures = 5)
View(pbmc_small)

DimHeatmap(nlmega, dims = 1:5)
nlmega@reductions$pca@cell.embeddings
ggsave(file = "pcadimheatmap.pdf", 
       plot = DimHeatmap(mega, dims = 1:100, cells = 500, balanced = TRUE),
       device = "pdf",
       width = 8.5,
       height = 11,
       units = "in",
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/")

#Choose which dims to use
mega <- JackStraw(mega, num.replicate = 100)
mega <- ScoreJackStraw(mega, dims = 1:20)
JackStrawPlot(mega, dims = 1:20)

ElbowPlot(mega, ndims = 50)

#system.time(mega <- RunUMAP(mega, dims = 1:30, verbose = FALSE))
mega <- RunUMAP(mega, dims = 1:30, min.dist = 0.2, spread = 0.7, verbose = FALSE)
?RunUMAP
#min.dist = 0.1, spread = 0.7
#mega <- RunTSNE(mega, dims = 1:30)

#Find Neighbors
mega <- FindNeighbors(mega, dims = 1:30, verbose = FALSE)
mega <- FindClusters(mega, verbose = FALSE, resolution = c(0.4, 0.6, 0.8, 1.0))

#c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2))

table(mega@meta.data$seurat_clusters)
View(mega@meta.data)
Idents(mega) <- 'RNA_snn_res.0.8'
levels(Idents(mega))
#==============================PLOTS=================================#
###########################Regular plots############################
p_global <- DimPlot(mega, cols = P29, label = TRUE, label.size = 4, raster = FALSE)

p_group <- DimPlot(mega, label = TRUE, group.by = "Disease_Status", raster = FALSE)

p_subtype <- DimPlot(mega, label = TRUE, group.by = "Disease_Subtype", raster = FALSE)

p_tissue <- DimPlot(mega, label = TRUE, group.by = "Tissue", raster = FALSE)


#ptisrast <- DimPlot(mega, label = TRUE, group.by = "Tissue", raster = TRUE)
#ggsave(filename = "ptisrast.pdf", plot = ptisrast, device = "pdf", path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/Diff_Res/", width = 11, height = 8.5, units = "in")

###############Finally, plot the UMAPS of different Clustering resolutions#############


#print top 5 pcas
print(mega[["pca"]], dims = 1:5, nfeatures = 5)

#PCA dimension heatmap
pcadim <- DimHeatmap(mega, dims = 1:2)
pcadim

ggsave(filename = "pcadim.pdf", plot = pcadim, device = "pdf",
       path = "/vast/palmer/scratch/hinchcliff/dan46/MTfix_Global_Analysis_Plots",
       width = 11,
       height = 8.5,
       units = "in")

####################################################################################


################################FINDING MARKER GENES################################

#set idents to correct res before findallmarkers
Idents(mega) <- 'RNA_snn_res.0.8'

# find markers for every cluster compared to all remaining cells, report only the positive ones
mega.markers <- FindAllMarkers(mega, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25,
                               slot = "data")

#show top2 & top10 genes per cluster
top2 <- mega.markers %>% group_by(cluster) %>% top_n(n = 2, wt = avg_log2fc)
write.csv(top2, '/vast/palmer/scratch/hinchcliff/dan46/test1.res04.top2mega.markers.csv')

top10 <- mega.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10, '/vast/palmer/scratch/hinchcliff/dan46/SPA/Cell_Markers/top10mega.markers_res0.8.csv')

#Visualize top2 & top10 markers
DoHeatmap(subset(mega, downsample = 1000), features = top2$gene) + NoLegend()
DoHeatmap(subset(mega, downsample = 100), features = top10$gene) + NoLegend()

#save markers in csv for external analysis
write.csv(mega.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/Cell_Markers/mega.markers_res0.8.csv')

#################################################################################










#############################Creating clustering subsets#########################
#healthy subset
healthy <- subset(nlmega, subset = Disease_Status == "Control")

#diseased subset
SSc <- subset(nlmega, subset = Disease_Status == "SSC")
SScStrom <- subset(stromal, subset = Disease_Status == "SSC")
SScTcell <- subset(tcell, subset = Disease_Status == "SSC")
SScMM <- subset(monomacro, subset = Disease_Status == "SSC")
SScBcell <- subset(bcell, subset = Disease_Status == "SSC")


########################################################subset nolung#############

#umap_lung = mega@reductions$umap@cell.embeddings %>% 
  #as.data.frame() %>% cbind(tx = mega@meta.data$Tissue)

#ggplot(umap_lung, aes(x=UMAP_1, y=UMAP_2, color=tx)) + geom_point() + 
  #scale_color_manual(values=c("Lung" = "darkblue", 
                             #"Skin" = "grey"))

nlmega <- subset(mega, subset = Tissue != "Lung")


nlmega <- FindVariableFeatures(nlmega, selection.method = "vst", nfeatures = 2000)

top10VFnlmega <- head(VariableFeatures(nlmega), 10)
plot3 <- VariableFeaturePlot(nlmega)
plot4 <- LabelPoints(plot = plot3, points = top10VFnlmega)
plot3 + plot4

nlmega <- ScaleData(nlmega) #only scale data on the 2000 previously-identified variable features
nlmega <- RunPCA(nlmega, verbose = FALSE, features = VariableFeatures(object = nlmega))
nlmega <- RunUMAP(nlmega, dims = 1:30, min.dist = 0.2, spread = 0.7, verbose = FALSE, seed.use = 42)
nlmega <- FindNeighbors(nlmega, dims = 1:30, verbose = FALSE)
nlmega <- FindClusters(nlmega, verbose = FALSE, resolution = c(0.4, 0.6, 0.8, 1.0))

View(nlmega@meta.data)

#######################################Make UMAPs
Idents(nlmega) <- "RNA_snn_res.0.8" #28 clusters
#Idents(nlmega) <- "RNA_snn_res.0.7" #25 clusters
Idents(nlmega) <- "Clustlabs" #28 clusters
unique(nlmega$Clustlabs)
BTandPlasma <- subset(nlmega, idents = c("B", "Naive T", "Plasma"))
BTPplot <- DimPlot(BTandPlasma, cols = V2NewColnlmegaLabs, group.by = "Clustlabs", raster = FALSE)
BTPplot

LabelClusters(BTPplot, id = "Clustlabs", 
              color = unique(ggplot_build(BTPplot)$data[[1]]$colour), 
              size = 5, repel = T, box.padding = 1,
              bg.colour = "black", bg.r = .08,
              force = 50,
              force_pull = 50)

#nlplot <- DimPlot(nlmega, label = TRUE, cols = nlmegaColors, repel = TRUE, group.by = "Clustlabs", raster = FALSE)
# NewColnlmegaLabs <- stack(NewColnlmega) %>%
#   select("old" = "ind", values) %>%
#   inner_join(lookupImm, by = "old") %>%
#   select("Clustlabs" = ".", values) %>%
#   deframe()

V2NewColnlmegaLabs <- stack(V2NewColnlmega) %>%
  select("old" = "ind", values) %>%
  inner_join(lookupNLMEG, by = "old") %>%
  select("Clustlabs" = ".", values) %>%
  deframe()
V2NewColnlmegaLabs

nlplot <- DimPlot(nlmega, cols = V2NewColnlmegaLabs, group.by = "Clustlabs", raster = FALSE)

#DimPlot(nlmega, group.by = "Clustlabs", cols = NewColnlmegaLabs, label = TRUE, raster = FALSE)
set.seed(35)
LabelClusters(nlplot, id = "Clustlabs", 
              color = unique(ggplot_build(nlplot)$data[[1]]$colour), 
              size = 6, repel = T, box.padding = 1,
              bg.colour = "black", bg.r = .08,
              force = 90,
              force_pull = 70,
              max.overlaps = Inf) +
  ggtitle("Global Clustering Skin & Blood") + NoLegend()


ggsave(filename = "TEST 2 V2_COLORS Global Clustering Skin & Blood NOLEGEND.png", 
       plot = last_plot(), 
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/FINAL_CTRL_VS_SSC/nlmega", 
       width = 1920, 
       height = 1080, 
       dpi = 150,
       units = "px")

nlmeganoNA$Disease_Status[grep("SSC", nlmeganoNA$Disease_Status)] <- "SSc" #grammar
nlplot_group <- DimPlot(nlmeganoNA, 
                        cols = c("Control" = "#20b0a8", "SSc" = "#f98110"), 
                        label = FALSE, 
                        group.by = "Disease_Status", 
                        raster = FALSE) +
  ggtitle("Disease Status") + 
  theme(legend.text=element_text(size=15))

nlplot_group 

ggsave(filename = "NEW Disease Status.png",
       plot = nlplot_group, 
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/FINAL_CTRL_VS_SSC/nlmega", 
       width = 1920, #1000
       height = 1080, #700
       dpi = 200, #150
       units = "px")

nlplot_subtype <- DimPlot(nlmega, label = TRUE, group.by = "Disease_Subtype", raster = FALSE)
ggsave(filename = "Disease Subtype.pdf", 
       plot = nlplot_subtype, 
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/Plots/", 
       width = 11, 
       height = 8.5, 
       units = "in")

nlplot_tissue <- DimPlot(nlmega, label = TRUE, group.by = "Tissue", raster = FALSE)
ggsave(filename = "Tissue.pdf", 
       plot = nlplot_tissue, 
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/Plots/", 
       width = 11, 
       height = 8.5, 
       units = "in")


#######Find Cluster marker genes
nlmega.markers <- FindAllMarkers(nlmega, 
                               only.pos = TRUE, 
                               min.pct = 0.25, 
                               logfc.threshold = 0.25,
                               slot = "data")

saveRDS(nlmega.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/CellMarkers/NEWnlmega.markers.rds')

#nlmega cluster 0 vs 16
Idents(nlmega) <- "RNA_snn_res.0.8"
nlmega.16vs0.markers <- FindMarkers(nlmega,
                              ident.1 = "16",
                              ident.2 = "0",
                              group.by = "RNA_snn_res.0.8",
                              slot = "data",
                              test.use = "wilcox",
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25)

View(nlmega.16vs0.markers)


#####show top10 genes per cluster
top10 <- nlmega.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/CellMarkers/NEWtop10nlmega.markers_res0.8.csv')

######Visualize top10 markers
DoHeatmap(subset(nlmega, downsample = 100), features = top10$gene) + NoLegend()

######save markers in csv for external analysis
write.csv(nlmega.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/CellMarkers/NEWnlmega.markers_res0.8.csv')

##########################################################################################################

#subset Stromal Compartment
newstromal <- subset(nlmega, idents = c(1, 2, 5, 13, 14, 17, 20, 21, 4, 19, 7, 26)) #± cluster 23 = cycling cells

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
newstromal <- FindVariableFeatures(newstromal, selection.method = "vst", nfeatures = 2000)

top10VFnewstromal <- head(VariableFeatures(newstromal), 10)

newstromal <- ScaleData(newstromal) #only scale data on the 2000 previously-identified variablefeatures
newstromal <- RunPCA(newstromal, verbose = FALSE, features = VariableFeatures(object = newstromal))


newstromal <- JackStraw(newstromal, num.replicate = 100)
newstromal <- ScoreJackStraw(newstromal, dims = 1:20)
JackStrawPlot(newstromal, dims = 1:20)
ElbowPlot(newstromal, ndims = 50) # I will choose the first 16 PCAs since they seem to explain the majority of the variance

DimHeatmap(newstromal, dims = 14:20) # none of these seem to contain any MT genes (except for some PCs but not entire PCs defined on MT genes)
VizDimLoadings(newstromal, dims = 1:16, reduction = "pca")


newstromal <- RunUMAP(newstromal, dims = 1:16, min.dist = 0.2, spread = 0.7, verbose = FALSE, seed.use = 42)
DimPlot(newstromal, cols = Colnlmega, label = T)
newstromal <- FindNeighbors(newstromal, dims = 1:16, verbose = FALSE)
newstromal <- FindClusters(newstromal, verbose = FALSE, resolution = c(0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2))

View(newstromal@meta.data)
#Choose clustering resolution and Plot
Idents(newstromal) <- "RNA_snn_res.0.6" 
length(unique(newstromal$RNA_snn_res.0.6))
#Res 1.0 = 22 clusters
#Res 0.9 = 19 Clusters
#Res.0.8 = 18 clusters
#Res.0.6 = 17 clusters

DimPlot(newstromal, group.by = "RNA_snn_res.0.6", raster = F, label = T)
DimPlot(newstromal, group.by = "Disease_Status", raster = FALSE, label = TRUE)
DimPlot(newstromal, group.by = "Patient_ID", raster = FALSE) + NoLegend()


ggsave(filename = "Stromal comp-PatientID.png",
       plot = last_plot(),
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/NewStromal/", 
       width = 11, 
       height = 8.5, 
       units = "in")

#FB subpopulations: https://www.sciencedirect.com/science/article/pii/S0022202X20324039#bib27

#Cluster A1
FeaturePlot(newstromal, features = c("IGFBP6", "PI16", "SLPI", "WISP2"))
#Cluster A2
FeaturePlot(newstromal, features = c("APCDD1", "COL18A1", "COMP", "NKD2"))
#Cluster A3
FeaturePlot(newstromal, features = c("ELN", "RGCC", "SGCA", "WIF1"))
#Cluster A4
FeaturePlot(newstromal, features = c("FBN1", "PCOLCE2", "PRG4", "SFRP4"))

FeaturePlot(newstromal, features = c("ACTA2", "SFRP2", "PRSS23", "THBS1", "DPP4", "SFRP4", "FNDC1"))

FeaturePlot(newstromal, features = c("LGR5", "EGFR", "ACTA2", "SFRP4", "SFRP2"))

#percent <- Percent_Expressing(seurat_object = stromal, features = c("LGR5", "ACTA2"), entire_object = TRUE)
#percent


#Find Cluster Markers
stromal.markers <- FindAllMarkers(newstromal, 
                                 only.pos = TRUE, 
                                 min.pct = 0.25, 
                                 logfc.threshold = 0.25,
                                 slot = "data")

top10strom <- stromal.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10strom, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/NewStromal/top10newstromal.markers_res1.csv')
write.csv(stromal.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/NewStromal/newstromal.markers_res1.csv')

View(nlmega@meta.data)


#Detect heterotypic multiplets and filter them out ????? not really
VlnPlot(newstromal, features = "nCount_RNA", group.by = "RNA_snn_res.0.6", pt.size = 0)


#################################################### IMMUNE COMP
################ T CELLS ###############
#subset T cell Compartment
tcell <- subset(nlmega, idents = c(0, 3, 6, 16, 22, 27)) #±23 = prolif/cycling cells

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
tcell <- FindVariableFeatures(tcell, selection.method = "vst", nfeatures = 2000)

top10VFtcell <- head(VariableFeatures(tcell), 10)

tcell <- ScaleData(tcell) #only scale data on the 2000 previously-identified variablefeatures


tcell <- RunPCA(tcell, verbose = FALSE, features = VariableFeatures(object = tcell))

tcell <- RunUMAP(tcell, dims = 1:30, min.dist = 0.01, spread = 2, verbose = FALSE, seed.use = 42)

tcell <- FindNeighbors(tcell, dims = 1:30, verbose = FALSE)
tcell <- FindClusters(tcell, verbose = FALSE, resolution = c(0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2))


#Choose clustering resolution and Plot
Idents(tcell) <- "RNA_snn_res.0.8"
#Res 0.3 = 21 clusters
#########################Res 0.4 = 26 clusters
#Res 0.6 = 34 Clusters
#Res.0.8 = 38 clusters


DimPlot(tcell, cols = ColTcell2, raster = F, label = T)
DimPlot(tcell, group.by = "Disease_Status", raster = FALSE, label = TRUE)
DimPlot(tcell, group.by = "Tissue", raster = FALSE, label = TRUE)

DimPlot(tcell, group.by = "Patient_ID", raster = FALSE) + NoLegend()

FeaturePlot(tcell, features = c("CD4", "TCF7", "FOXP3", "IL2RA", "CD40LG", "CD8A", "GZMA", "GZMB", "GZMK", "PRF1"), ncol = 5)
FeaturePlot(tcell, features = c("HBB", "HBA2"))
FeaturePlot(tcell, features = c("GNLY", "NKG7"))



ggsave(filename = "T-cell comp-Patient.pdf",
       plot = last_plot(),
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/", 
       width = 11, 
       height = 8.5, 
       units = "in")

tcell.markers <- FindAllMarkers(tcell, 
                                only.pos = TRUE, 
                                min.pct = 0.25, 
                                logfc.threshold = 0.25,
                                slot = "data")

top10tcell <- tcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10tcell, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/top10tcell.markers_res0.8.csv')
write.csv(tcell.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcell.markers_res0.8.csv')

#clust 4 vs 2
clust4vsclust2 <- FindMarkers(tcell, 
                              ident.1 = "4",
                              ident.2 = "2",
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25,
                              slot = "data")

top20tcellclust4vsclust2 <- clust4vsclust2 %>% top_n(n = 20, wt = avg_log2FC)
write.csv(top20tcellclust4vsclust2, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/top20tcellclust4vsclust2.csv')

#clust 25 vs 24
clust25vsclust24 <- FindMarkers(tcell, 
                              ident.1 = "25",
                              ident.2 = "24",
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25,
                              slot = "data")

top20tcellclust25vsclust24 <- clust25vsclust24 %>% top_n(n = 20, wt = avg_log2FC)
top20tcellclust25vsclust24
write.csv(top20tcellclust25vsclust24, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/top20tcellclust4vsclust2.csv')



#########################################################################################################
################ B CELLS ###############

bcell <- subset(nlmega, idents = c(23, 24, 25, 11))

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
bcell <- FindVariableFeatures(bcell, selection.method = "vst", nfeatures = 2000)

top10VFbcell <- head(VariableFeatures(bcell), 10)

bcell <- ScaleData(bcell) #only scale data on the 2000 previously-identified variablefeatures


bcell <- RunPCA(bcell, verbose = FALSE, features = VariableFeatures(object = bcell))
bcell <- RunUMAP(bcell, dims = 1:30, verbose = FALSE, seed.use = 42)

bcell <- FindNeighbors(bcell, dims = 1:30, verbose = FALSE)
bcell <- FindClusters(bcell, verbose = FALSE, resolution = c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2))


#Choose clustering resolution and Plot
Idents(bcell) <- "RNA_snn_res.0.8"
#Res 0.2 = 7 clusters
#Res 0.3 = 7 clusters
#Res 0.4 = 8 clusters
#Res 0.6 = 10 Clusters
########################Res 0.8 = 11 clusters
#Res 0.9 = 12 clusters
#Res 1 = 13 clusters
#Res 1.2 = 13 clusters

DimPlot(bcell, cols = ColBcell, raster = F, label = T)
DimPlot(bcell, group.by = "Disease_Status", raster = FALSE, label = TRUE)
DimPlot(bcell, group.by = "Tissue", raster = FALSE, label = TRUE)
DimPlot(bcell, group.by = "Patient_ID", raster = FALSE) + NoLegend()

FeaturePlot(bcell, features = c("CD19", "MS4A1", "CD27", "CD38"))
FeaturePlot(bcell, features = c("FCER1A", "CST3"))
FeaturePlot(bcell, features = c("IL3RA", "GZMB", "SERPINF1", "ITM2C"))

ggsave(filename = "B-cell comp-localclusters(Res-0.8).pdf",
       plot = last_plot(),
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/", 
       width = 11, 
       height = 8.5, 
       units = "in")

bcell.markers <- FindAllMarkers(bcell, 
                                only.pos = TRUE, 
                                min.pct = 0.25, 
                                logfc.threshold = 0.25,
                                slot = "data")

top10bcell <- bcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10bcell, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/top10bcell.markers_res0.8.csv')
write.csv(bcell.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/bcell.markers_res0.8.csv')

#######################################################

bcell <- subset(nlmega, idents = c(23, 24, 25, 11))

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
bcell <- FindVariableFeatures(bcell, selection.method = "vst", nfeatures = 2000)

top10VFbcell <- head(VariableFeatures(bcell), 10)

bcell <- ScaleData(bcell) #only scale data on the 2000 previously-identified variablefeatures


bcell <- RunPCA(bcell, verbose = FALSE, features = VariableFeatures(object = bcell))
bcell <- RunUMAP(bcell, dims = 1:30, verbose = FALSE, seed.use = 42)

bcell <- FindNeighbors(bcell, dims = 1:30, verbose = FALSE)
bcell <- FindClusters(bcell, verbose = FALSE, resolution = c(0.2, 0.3, 0.4, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2))


#Choose clustering resolution and Plot
Idents(bcell) <- "RNA_snn_res.0.8"
#Res 0.2 = 7 clusters
#Res 0.3 = 7 clusters
#Res 0.4 = 8 clusters
#Res 0.6 = 10 Clusters
########################Res 0.8 = 11 clusters
#Res 0.9 = 12 clusters
#Res 1 = 13 clusters
#Res 1.2 = 13 clusters

DimPlot(bcell, cols = ColBcell, raster = F, label = T)
DimPlot(bcell, group.by = "Disease_Status", raster = FALSE, label = TRUE)
DimPlot(bcell, group.by = "Tissue", raster = FALSE, label = TRUE)
DimPlot(bcell, group.by = "Patient_ID", raster = FALSE) + NoLegend()

FeaturePlot(bcell, features = c("CD19", "MS4A1", "CD27", "CD38"))
FeaturePlot(bcell, features = c("FCER1A", "CST3"))
FeaturePlot(bcell, features = c("IL3RA", "GZMB", "SERPINF1", "ITM2C"))

ggsave(filename = "B-cell comp-localclusters(Res-0.8).pdf",
       plot = last_plot(),
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/", 
       width = 11, 
       height = 8.5, 
       units = "in")

bcell.markers <- FindAllMarkers(bcell, 
                                only.pos = TRUE, 
                                min.pct = 0.25, 
                                logfc.threshold = 0.25,
                                slot = "data")

top10bcell <- bcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10bcell, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/top10bcell.markers_res0.8.csv')
write.csv(bcell.markers, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/bcell.markers_res0.8.csv')
























################ NEW B CELLS (without pDCs) and better PCA selection to mitigate mt genes ###############

newbcell <- subset(nlmega, idents = c(11, 24))
newbcell <- newbcell[, !is.na(newbcell@meta.data$Disease_Status)] #get rid of patients who have NAs for Disease Status
count(is.na(newbcell@meta.data$Disease_Status)) #check NA count

#Check how many Control or SSc
length(unique(newbcell@meta.data[grep("Control", newbcell$Disease_Status), 6])) # 32 Controls in newbcell
length(unique(newbcell@meta.data[grep("SSC", newbcell$Disease_Status), 6])) #78 SSC in newbcell

#Fix grammar and levels
newbcell$Disease_Status[grep("SSC", newbcell$Disease_Status)] <- "SSc" #grammar
newbcell$Disease_Subtype[grep("DSSC", newbcell$Disease_Subtype)] <- "dcSSc" #grammar
newbcell$Disease_Subtype[grep("LSSC", newbcell$Disease_Subtype)] <- "lcSSc" #grammar
newbcell$Disease_Subtype <- factor(newbcell$Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc"))
levels(newbcell$Disease_Subtype)



#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
newbcell <- FindVariableFeatures(newbcell, selection.method = "vst", nfeatures = 2000)

top10VFnewbcell <- head(VariableFeatures(newbcell), 10)

newbcell <- ScaleData(newbcell) #only scale data on the 2000 previously-identified variablefeatures


newbcell <- RunPCA(newbcell, verbose = FALSE, features = VariableFeatures(object = newbcell))
DimHeatmap(newbcell, dims = 1:16) # none of these seem to contain any MT genes (except for some PCs but not entire PCs defined on MT genes)
VizDimLoadings(newbcell, dims = 1:16, reduction = "pca")

newbcell <- JackStraw(newbcell, num.replicate = 100)
newbcell <- ScoreJackStraw(newbcell, dims = 1:20)
JackStrawPlot(newbcell, dims = 1:16)
ElbowPlot(newbcell, ndims = 50) # I will choose the first 16 PCAs since they seem to explain the majority of the variance

newbcell <- RunUMAP(newbcell, dims = 1:16, verbose = FALSE, seed.use = 42) # chose the first 16 PCs








newbcell <- FindNeighbors(newbcell, dims = 1:16, verbose = FALSE)
newbcell <- FindClusters(newbcell, verbose = FALSE, resolution = c(0.1, 0.2, 0.3, 0.4, 0.6, 0.8, 1.0))


#Choose clustering resolution and Plot
Idents(newbcell) <- "RNA_snn_res.0.3"
length(unique(newbcell$RNA_snn_res.0.2))
#Res 0.1 = 2 Clusters
#Res 0.2 = 5 clusters
############################Res 0.3 = 6 Clusters
#Res 0.4 = 7 clusters
#Res 0.6 = 9 Clusters
#Res 0.8 = 11 clusters
#Res 1 = 12 clusters

DimPlot(newbcell, cols = Colnewbcell, label = TRUE, raster = FALSE)
DimPlot(newbcell, group.by = "Disease_Status", label = TRUE, raster = FALSE, repel = TRUE)
DimPlot(newbcell, group.by = "Patient_ID", label = FALSE, raster = FALSE) + NoLegend()
DimPlot(newbcell, group.by = "Tissue", label = TRUE, raster = FALSE)

ggsave(filename = "B-cell comp-localclusters(Res-0.3).png",
       plot = last_plot(),
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/Bcell_PURE", 
       width = 11, 
       height = 8.5, 
       units = "in")


#Find cell markers for annotations
newbcell.markers <- FindAllMarkers(newbcell, 
                                only.pos = TRUE, 
                                min.pct = 0.25, 
                                logfc.threshold = 0.25,
                                slot = "data")

top10newbcell <- newbcell.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(top10newbcell, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/Bcell_PURE/Markers/top10newbcell.markers_res0.3.csv')
write.csv(newbcell.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/Bcell_PURE/Markers/newbcell.markers_res0.3.csv')


#Difference between 4 and 0
newbcell.markers <- FindMarkers(newbcell, 
                                ident.1 = 
                                   only.pos = TRUE, 
                                   min.pct = 0.25, 
                                   logfc.threshold = 0.25,
                                   slot = "data")

View(newbcell@meta.data)
?FindMarkers()































################ MonoMacro ###############
#the resulting object mmMyAnnot will later be used downstream for DE analysis and GSEA
Idents(nlmega) <- "RNA_snn_res.0.8"

mmMyAnnot <- subset(nlmega, idents = c(8, 9, 10, 15))

Idents(mmMyAnnot) <- "Disease_Status"
mmMyAnnot <- subset(mmMyAnnot, idents = c("Control", "SSC"))
sum(is.na(mmMyAnnot$Disease_Status)) #no NAs now

unique(mmMyAnnot$Disease_Status)
unique(mmMyAnnot$Disease_Subtype)
mmMyAnnot$Disease_Status[grep("SSC", mmMyAnnot$Disease_Status)] <- "SSc" #grammar
mmMyAnnot$Disease_Subtype[grep("DSSC", mmMyAnnot$Disease_Subtype)] <- "dcSSc" #grammar
mmMyAnnot$Disease_Subtype[grep("LSSC", mmMyAnnot$Disease_Subtype)] <- "lcSSc" #grammar

##update object to Seurat v5
options(warn = 0)
mmMyAnnot <- UpdateSeuratObject(mmMyAnnot)

#normalize the data
mmMyAnnot <- NormalizeData(mmMyAnnot)

#rerun findVariableFeatures + ScaleData(on those VF) + RunPCA + RunUMAP + FindNeighbors + FindClusters
mmMyAnnot <- FindVariableFeatures(mmMyAnnot, selection.method = "vst", nfeatures = 2000)

top10VFmmMyAnnot <- head(VariableFeatures(mmMyAnnot), 10)
top10VFmmMyAnnot

mmMyAnnot <- ScaleData(mmMyAnnot) #only scale data on the 2000 previously-identified variablefeatures

mmMyAnnot <- RunPCA(mmMyAnnot, verbose = FALSE, features = VariableFeatures(object = mmMyAnnot))

#Choose which dims to use
ElbowPlot(mmMyAnnot, ndims = 50)
mmMyAnnot <- JackStraw(mmMyAnnot, num.replicate = 100)
mmMyAnnot <- ScoreJackStraw(mmMyAnnot, dims = 1:20)
JackStrawPlot(mmMyAnnot, dims = 1:20) # I choose 15

#Run UMAP
mmMyAnnot <- RunUMAP(mmMyAnnot, dims = 1:15, verbose = FALSE, seed.use = 42)

#Neighbors + Clusters
mmMyAnnot <- FindNeighbors(mmMyAnnot, dims = 1:15, verbose = FALSE)
mmMyAnnot <- FindClusters(mmMyAnnot, verbose = FALSE, resolution = c(0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.2))

length(levels(mmMyAnnot$RNA_snn_res.0.2))
#Choose clustering resolution and Plot

Idents(mmMyAnnot) <- "RNA_snn_res.0.2"
Idents(mmMyAnnot) <- "Annots"
#Res0.1 = 5 cluts
################Res0.2 = 8 clusters
#Res 0.3 = 11 clusters
#Res 0.4 = 14 clusters
#Res 0.5 = 14
#Res 0.6 = 15 clusters
ColmmMyAnnot
DimPlot(mmMyAnnot, cols = ColmmMyAnnot, raster = F, label = T) +
  ggtitle("Monocytes and Macrophages—Local Clusters (Res-0.2)") +
  theme(plot.title = element_text(hjust = 0.5))

p <- DimPlot(mmMyAnnot, group.by = "AmitAnnot", raster = F, label = F) +
  ggtitle("Monocytes and Macrophages—AmitAnnot") +
  theme(plot.title = element_text(hjust = 0.5))

LabelClusters(plot = p, id = "AmitAnnot", color = unique(ggplot_build(p)$data[[1]]$colour), 
              repel = TRUE, bg.color = "black", bg.r = 0.05)


DimPlot(mmMyAnnot, group.by = "Disease_Status", raster = FALSE, label = TRUE) +
  ggtitle("Monocytes and Macrophages—Local Disease Status") +
  theme(plot.title = element_text(hjust = 0.5))


DimPlot(mmMyAnnot, group.by = "Tissue", raster = FALSE, label = TRUE) +
  ggtitle("Monocytes and Macrophages—Local Tissue") +
  theme(plot.title = element_text(hjust = 0.5))

DimPlot(mmMyAnnot, group.by = "Patient_ID", raster = FALSE) + NoLegend() +
  ggtitle("Monocytes and Macrophages—Local Patient ID") +
  theme(plot.title = element_text(hjust = 0.5))

ggsave(filename = "Monocytes and Macrophages—Annots.png",
       plot = last_plot(),
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro", 
       width = 11, 
       height = 8.5, 
       units = "in")


FeaturePlot(mmMyAnnot, features = c("CD19", "MS4A1", "CD27", "CD38"))

#CD14+ monocytes
FeaturePlot(mmMyAnnot, features = c("CD14", "LYZ"))

#FCGR3A+ monocytes
FeaturePlot(mmMyAnnot, features = c("FCGR3A", "MS4A7"))

#Conventional DCs
FeaturePlot(mmMyAnnot, features = c("FCER1A", "CST3"))

#pDCs --> NOT PRESENT HERE
FeaturePlot(mmMyAnnot, features = c("IL3RA", "GZMB", "SERPINF1", "ITM2C"))

ggsave(filename = "mmMyAnnot comp-localclusters(Res-0.4).pdf",
       plot = last_plot(),
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/mmMyAnnot/", 
       width = 11, 
       height = 8.5, 
       units = "in")

mmMyAnnot.markers <- FindAllMarkers(mmMyAnnot, 
                                only.pos = TRUE, 
                                min.pct = 0.25, 
                                logfc.threshold = 0.25,
                                slot = "data")

nlmega@meta.data %>%
  filter(RNA_snn_res.0.8 %in% "24") %>% summarize(Count = n())

top10mmMyAnnot <- mmMyAnnot.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10mmMyAnnot

write.csv(top10mmMyAnnot, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro/Markers/top10mmMyAnnot.markers_res.0.2.csv')
write.csv(mmMyAnnot.markers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro/Markers/mmMyAnnot.markers_res.0.2.csv')


#Add annotations for the clusters
clustnamedf <- data.frame(mmMyAnnot$RNA_snn_res.0.2) %>%
  dplyr::rename("Clusts" = "mmMyAnnot.RNA_snn_res.0.2")

clustlookup <- data.frame(Annots = c("0" = "CD14+ Monocyte", "1" = "DC", "2" = "Mf", 
                                     "3" = "CD16+ Monocyte", "4" = "DC_XCR1", "5" = "Mf_TREM2",
                                     "6" = "FB-like", "7" = "LC")) %>%
  rownames_to_column(var = "Clusts")

clusts <- clustnamedf %>%
  rownames_to_column(var = "rn") %>%
  left_join(clustlookup) %>%
  column_to_rownames(var = "rn")

mmMyAnnot <- AddMetaData(mmMyAnnot, clusts, col.name = "Annots") #Append my Cluster Annots to finalnewbcell metadata
View(mmMyAnnot@meta.data)

mmMyAnnot$Annots <- factor(mmMyAnnot$Annots, levels = clustlookup[1:8, 2])

#################################################################################


 #######################Check clusters for marker expression to refine clusters#################
FeaturePlot(mega, features = c("CD74", "IL1B")) + theme(plot.title = element_text(size=10))

#neutrophils
FeaturePlot(mega, features = c("S100A9", "S100A8", "ELANE", "FCGR3B", "MPO", "CEACAM3")) + theme(plot.title = element_text(size=10))
#eos
FeaturePlot(mega, features = c("RNASE2", "EPX", "PRG2", "TPSB2", "SIGLEC8")) + theme(plot.title = element_text(size=10))
#basophils
FeaturePlot(mega, features = c("CPA3", "HDC", "CMA1", "TPSAB1", "MS4A2")) + theme(plot.title = element_text(size=10))

#CD4+ T cells
FeaturePlot(tcell, features = c("CD3E", "CD4")) + theme(plot.title = element_text(size=10))
FeaturePlot(tcell, features = c("TCF7", "CCR7", "IL4", "IL10", "IL17A")) + theme(plot.title = element_text(size=10))

#CD8+ T cells
FeaturePlot(tcell, features = c("CD3E", "CD8A", "CD27"))+ theme(plot.title = element_text(size=10))
    #naive
    FeaturePlot(tcell, features = c("CD3E", "CD8A", "PTPRC", "CCR7", "SELL", "LEF1"))+ theme(plot.title = element_text(size=10))
    #CM CD8+
    FeaturePlot(tcell, features = c("CD3E", "CD8A", "CD27", "SELL", "PTPRC", "CD44", "CXCR3", "FAS", "CD28"), ncol = 5) + theme(plot.title = element_text(size=10))
    #CD8+ EM
    FeaturePlot(tcell, features = c("CD3E", "CD8A", "CD27", "GZMK", "GZMA", "PRF1"))+ theme(plot.title = element_text(size=10))
    
    FeaturePlot(tcell, features = c("CD4", "CD8A"))

#Th1 cells
FeaturePlot(tcell, features = c("CD4", "IFNG", "TNF", "IL2", "CXCL10", "IL12RB2"))+ theme(plot.title = element_text(size=10))

#Th2 cells
FeaturePlot(mega, features = c("TCF7", "CCR7", "GATA3", "IL4", "FOXP3"))+ theme(plot.title = element_text(size=10))

#Treg
FeaturePlot(tcell, features = c("IL2RA", "FOXP3", "CTLA4", "IL1R2"))+ theme(plot.title = element_text(size=10))

#FeaturePlot(tcell, features = c("IL2RA", "RGS1", "IL32", "GAPDH", "S100A4", "PKM", "LGALS1", "BIRC3"))

#CD8+ T cells
FeaturePlot(tcell, features = c("CD8A", "GZMA", "GZMB", "GZMK", "PRF1", "CCL5", "KLRC1", "BCLRF1", "KLRG1", "IL10", "IL5", "IL3", ncol = 6)) + theme(plot.title = element_text(size=10))
FeaturePlot(tcell, features = c("GZMK", "TOX", "NFATC2", "BATF"))
#B cells
FeaturePlot(tcell, features = c("CD19", "CLEC4C"))+ theme(plot.title = element_text(size=10))


#gdT
FeaturePlot(tcell, features = c("TRDV2", "NKG7", "GZMA", "FCGR3A", "LTB", "KLRB1", "TRGC1")) + theme(plot.title = element_text(size=10))

#Platelets
FeaturePlot(tcell, features = c("PF4", "PPBP", "FCER1G", "ITGA2B", "GP1BA")) + theme(plot.title = element_text(size=10))


FeaturePlot(nlmega, features = c("PTPRC", "CD3E", "CD4")) + theme(plot.title = element_text(size=10))

FeaturePlot(SSc, features = c("LPAR1")) + theme(plot.title = element_text(size=10))
FeaturePlot(healthy, features = c("LPAR1")) + theme(plot.title = element_text(size=10))


###########CHECK IF CYCLING CELL CLUSTERS COME FROM WEIRD individuals or just patients#############
#Cluster 23 = cycling cells

cycling <- subset(nlmega, subset = RNA_snn_res.0.8 == 23)
DimPlot(cycling, raster = FALSE, group.by = "Patient_ID") + NoLegend()
# ==> this cluster is composed of multiple individuals (controls + patients) with very little outliers
# therefore it is a normal feature here


View(nlmega@meta.data)
##CTRL vs SSc FeaturePlots
p1 <- FeaturePlot(healthy, features = c("IGHA1")) + theme(plot.title = element_text(size=10))
ggsave(filename = "CTRL plasma cells.pdf",
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/",
       plot = p1,
       device = "pdf",
       height = 8.5,
       width = 11,
       units = "in")

p2 <- FeaturePlot(SSc, features = c("IGHA1")) + theme(plot.title = element_text(size=10))
ggsave(filename = "SSc plasma cells.pdf",
       plot = p2,
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/",
       device = "pdf",
       height = 8.5,
       width = 11,
       units = "in")


#Mitochondrial gene percentage FeaturePlot
FeaturePlot(nlmega, features = "percent.mt") + theme(plot.title = element_text(size=10))


DotPlot(mega, features = c("MS4A1", "GNLY", "CD3E", "CD14", "FCER1A", "FCGR3A", "LYZ", "PPBP",
                           "CD8A")) + theme(axis.text.x = element_text(angle = 90))


DimPlot(sub, label.size = 4, repel = TRUE, label = TRUE, raster = FALSE)
#fwrite(clusterids, "/vast/palmer/scratch/hinchcliff/dan46/MTfixclusterids.csv")

Idents(nlmega) <- 'RNA_snn_res.0.8'
DimPlot(nlmega)
##################################################################################


######################ASSIGN CELL TYPE IDENTITY TO CLUSTERS#######################

new.cluster.ids <- c("T cells 1", "Fibroblasts 1", "Fibroblasts 2", "T cells 2", "SMC/MFB/Peri1", 
                     "Fibroblasts 3", "T cells 3", "VascEndoT 1", "DC", "Macrophages", "cMonocytes/DC3", 
                     "B cells", "Keratinocytes", "Fibroblasts 4", "Fibroblasts 5", "ncMonocytes/DC4", 
                     "T cells 4", "Fibroblasts 6", "Mast cells/Eos/Baso", "SMC/MFB/Peri2", "Fibroblasts 7",
                     "Melanocytes", "T cells 5", "Cycling", "Plasma cells", "pDC", "VascEndoT 2", "T cells 6",
                     )

names(new.cluster.ids) <- levels(pbmc)
pbmc <- RenameIdents(pbmc, new.cluster.ids)
DimPlot(pbmc, reduction = "umap", label = TRUE, pt.size = 0.5) + NoLegend()

DimPlot(nlmega, group.by = "Patient_ID", raster = FALSE) + NoLegend()
FeaturePlot(mega, group.by = Patient_ID)

View(mega@meta.data)


################################################################################




######################SingleR annotations#######################

##################run SingleR on nlmega
#load in reference 
library(celldex)
library(scRNAseq)
hpca.ref <- celldex::HumanPrimaryCellAtlasData()

#downsample because object too huge and will take too long
nlmega.small <- subset(nlmega, downsample = 1000)

#run automated annotations using broad labels
library(SingleR)
pred.nlmega.small <- SingleR(test = as.SingleCellExperiment(nlmega.small), ref = hpca.ref, assay.type.test=1,
                      labels = hpca.ref$label.main)

nlmega.small$singlr_main_labels <- pred.nlmega.small$labels

#creat color palette for dimplot
P33 = createPalette(33,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P33)
names(P33) <- levels(as.factor(nlmega.small@meta.data$singlr_main_labels))

View(nlmega.small@meta.data)

plot <- DimPlot(nlmega.small, cols = P33, group.by = "singlr_main_labels", label=FALSE, raster = FALSE, repel = TRUE)

#transfer ident information to LabelClusters(don't have to do this anymore, as long as I group.by above)
plot$data$singlr_main_labels <- nlmega.small@meta.data$singlr_main_labels
all(rownames(plot$data) == rownames(nlmega.small@meta.data))

#fancy plot
plot <- LabelClusters(plot = plot, id = "singlr_main_labels", color = unique(ggplot_build(plot)$data[[1]]$colour), 
              repel = TRUE, force = 25, force_pull = 0.5, bg.color = "black", bg.r = 0.05)
#save fancy plot
ggsave(filename = "nlmega.small.SinglR.mainlabs1.pdf",
       plot = plot,
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/", 
       width = 11, 
       height = 8.5, 
       units = "in")

### Cross-reference my cluster annotations with SingleR
nlmegaCrossRef <- nlmega.small@meta.data[, c(39, 43)]
#nlmegaCrossReftop20 <- nlmegaCrossRef[rowid(nlmegaCrossRef$RNA_snn_res.0.8) < 21,]


data.frame(rowid(nlmegaCrossRef$RNA_snn_res.0.8))

nlmegaCrossReftop20 <- nlmegaCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.8) %>% 
  sample_n(size = 20) %>% column_to_rownames()

write.csv(nlmegaCrossReftop20, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/(new)nlmegaCrossReftop20.csv')

#stromal

#######################t-cell 1
#reference <- LoadH5Seurat("/vast/palmer/scratch/hinchcliff/dan46/SPA/PBMC_refSatija/pbmc_multimodal.h5seurat")
#DimPlot(object = reference, reduction = "wnn.umap", group.by = "celltype.l2", label = TRUE, label.size = 3, repel = TRUE) + NoLegend()

library(celldex)
hpca.ref <- celldex::HumanPrimaryCellAtlasData()

library(scRNAseq)

library(SingleR)
pred.newbcell.HPCA <- SingleR(test = as.SingleCellExperiment(newbcell), ref = hpca.ref, assay.type.test=1,
                     labels = hpca.ref$label.fine)

newbcell$singlr_HPCA_fine_labels <- pred.newbcell.HPCA$labels
length(unique(newbcell$singlr_HPCA_fine_labels)) # 39 labels


P39 = createPalette(39,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P39)
names(P39) <- levels(as.factor(newbcell@meta.data$singlr_HPCA_fine_labels))

##no plot because too many levels
pplot <- DimPlot(newbcell, cols = P39, group.by = "singlr_HPCA_fine_labels", label=FALSE, raster = FALSE, repel = TRUE)
pplot + NoLegend()

##fancy plot
ppplot <- LabelClusters(plot = pplot, id = "singlr_HPCA_fine_labels", color = unique(ggplot_build(pplot)$data[[1]]$colour), 
                      repel = TRUE, force = 25, force_pull = 0.5, bg.color = "black", bg.r = 0.05) + NoLegend()
ppplot
#save fancy plot
# ggsave(filename = "tcell.SinglR.finelabs.pdf",
#        plot = tplot,
#        device = "pdf", 
#        path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/", 
#        width = 11, 
#        height = 8.5, 
#        units = "in")

### Cross-reference my cluster annotations with SingleR
tcellCrossRef <- tcell@meta.data[, c(37, 46, 47)]

tcellCrossReftop20 <- tcellCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.4) %>% 
  sample_n(size = 20) %>% column_to_rownames()

write.csv(tcellCrossReftop20, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcellCrossReftop20.csv')

####################### run SingleR custom ref file on tcell : BACH dataset t cells

#load in Bacher T cell data (activated + stimulated T cells (CD154+ and CD69+))
library(ExperimentHub)
eh <- ExperimentHub()
query(eh, BacherTCellData())

#assign bacherTcelldata to an object
bach <- BacherTCellData()
bach #104 417 cells

#lognormalize counts (first, install package scuttle)
library(scuttle)

bach <- logNormCounts(bach)
names(colData(bach))

#convert tcell to SingleCellExperiment
t <- as.SingleCellExperiment(tcell)

#run cell labeling
pred.tcellbach <- SingleR(test = t, ref = bach, assay.type.test=1,
                      labels = bach$new_cluster_names)

#append bach labels to tcell object metadata
tcell$singlr_bach_labels <- pred.tcellbach$labels
View(tcell@meta.data)
###########################
#######################################











#######################t-cell 1

library(celldex)
immune.ref <- celldex::DatabaseImmuneCellExpressionData()

pred.tcell <- SingleR(test = as.SingleCellExperiment(tcell), ref = immune.ref, assay.type.test=1,
                      labels = immune.ref$label.fine)

tcell$immuneref_fine_labels <- pred.tcell$labels

ColImmuneref = createPalette(15,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(ColImmuneref)
names(ColImmuneref) <- levels(as.factor(tcell@meta.data$immuneref_fine_labels))

##fancy plot
tplot <- DimPlot(tcell, cols = ColImmuneref, group.by = "immuneref_fine_labels", label=FALSE, raster = FALSE, repel = TRUE)
tplot <- LabelClusters(plot = tplot, id = "immuneref_fine_labels", color = unique(ggplot_build(tplot)$data[[1]]$colour), 
                       repel = TRUE, force = 50, force_pull = 0.1, bg.color = "black", bg.r = 0.05) + NoLegend()

tplot
#save fancy plot
 ggsave(filename = "tcell.SinglR.immuneref.finelabs1.pdf",
        plot = tplot,
        device = "pdf", 
        path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/", 
        width = 11, 
        height = 8.5, 
        units = "in")

### Cross-reference my cluster annotations with SingleR
names(tcell@meta.data)
tcellCrossRef <- tcell@meta.data[, c(37, 47, 48, 50)]

tcellCrossReftop20 <- tcellCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.4) %>% 
  sample_n(size = 20) %>% column_to_rownames()

write.csv(tcellCrossReftop20, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcellCrossReftop20.csv')




########IMMUNE DATABASE REF FOR B CELLS
pred.newbcell.immuneref <- SingleR(test = as.SingleCellExperiment(newbcell), ref = immune.ref, assay.type.test=1,
                      labels = immune.ref$label.fine)

newbcell$singlr_immuneref_fine_labels <- pred.newbcell.immuneref$labels
length(unique(newbcell$singlr_immuneref_fine_labels))

ColbImmuneref = createPalette(14,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(ColbImmuneref)
names(ColbImmuneref) <- levels(as.factor(newbcell@meta.data$singlr_immuneref_fine_labels))

##fancy plot
bplot <- DimPlot(newbcell, cols = ColbImmuneref, group.by = "singlr_immuneref_fine_labels", label=FALSE, raster = FALSE, repel = TRUE)
bplot <- LabelClusters(plot = bplot, id = "singlr_immuneref_fine_labels", color = unique(ggplot_build(bplot)$data[[1]]$colour), 
                       repel = TRUE, force = 50, force_pull = 0.1, bg.color = "black", bg.r = 0.05) + NoLegend()

bplot
#save fancy plot
ggsave(filename = "bcell.SinglR.immuneref.finelabs1.pdf",
       plot = bplot,
       device = "pdf",
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/",
       width = 11,
       height = 8.5,
       units = "in")


######################

########IMMUNE DATABASE REF FOR MonoMacros
pred.mm <- SingleR(test = as.SingleCellExperiment(mmMyAnnot), ref = immune.ref, assay.type.test=1,
                      labels = immune.ref$label.fine)

mmMyAnnot$immuneref_fine_labels <- pred.mm$labels
unique(mmMyAnnot$immuneref_fine_labels)

ColMMImmuneref = createPalette(11,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(ColMMImmuneref)
names(ColMMImmuneref) <- levels(as.factor(mmMyAnnot$immuneref_fine_labels))
names(ColMMImmuneref)

##fancy plot
mmplot <- DimPlot(mmMyAnnot, cols = ColMMImmuneref, group.by = "immuneref_fine_labels", label=FALSE, raster = FALSE, repel = TRUE)
mmplot <- LabelClusters(plot = mmplot, id = "immuneref_fine_labels", color = unique(ggplot_build(mmplot)$data[[1]]$colour), 
                       repel = TRUE, force = 50, force_pull = 0.1, bg.color = "black", bg.r = 0.05) + NoLegend()

mmplot
#save fancy plot

ggsave(filename = "monomacro.SinglR.immuneref.finelabs2.pdf",
       plot = mmplot,
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/", 
       width = 11, 
       height = 8.5, 
       units = "in")


#######################


####HPCA fine labels for monomacro
hpca.ref <- celldex::HumanPrimaryCellAtlasData()

pred.mm.hpca <- SingleR(test = as.SingleCellExperiment(mmMyAnnot), ref = hpca.ref, assay.type.test=1,
                      labels = hpca.ref$label.fine)


mmMyAnnot$singlr_hpca_fine_labels <- pred.mm.hpca$labels

View(mmMyAnnot@meta.data)



########### Monaco PBMC ref dataset ==> good for T cell and B cell subsets
monaco.ref <- celldex::MonacoImmuneData()
monaco.ref #114 cells


#run cell labeling
pred.tcell.monaco <- SingleR(test = as.SingleCellExperiment(tcell), ref = monaco.ref, assay.type.test=1,
                             labels = monaco.ref$label.fine)
###### # # # # #
pred.newbcell.monaco <- SingleR(test = as.SingleCellExperiment(newbcell), ref = monaco.ref, assay.type.test=1,
                             labels = monaco.ref$label.fine)
# # # # # # # # # #
pred.monomacro.monaco <- SingleR(test = as.SingleCellExperiment(mmMyAnnot), ref = monaco.ref, assay.type.test=1,
                             labels = monaco.ref$label.fine)

#append monacofine labels to tcell/bcell object metadata
tcell$singlr_monaco_labels <- pred.tcell.monaco$labels
# # # # # # # #
newbcell$singlr_monaco_labels <- pred.newbcell.monaco$labels
 # #@ # # # # # # #
mmMyAnnot$singlr_monaco_labels <- pred.monomacro.monaco$labels



View(mmMyAnnot@meta.data)

length(unique(mmMyAnnot$singlr_monaco_labels))

ColmmMyAnnotMonaco = createPalette(23,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(ColmmMyAnnotMonaco)
names(ColmmMyAnnotMonaco) <- levels(as.factor(mmMyAnnot$singlr_monaco_labels))

##fancy plot
mplot <- DimPlot(mmMyAnnot, group.by = "singlr_hpca_fine_labels", label=FALSE, raster = FALSE, repel = TRUE)
mplot <- LabelClusters(plot = mplot, id = "singlr_hpca_fine_labels", color = unique(ggplot_build(mplot)$data[[1]]$colour), 
                       repel = TRUE, force = 50, force_pull = 0.1, bg.color = "black", bg.r = 0.05) + NoLegend()

mplot


ggsave(filename = "newbcell.SinglR.Monaco.labs.png",
       plot = bplot,
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/Bcell_PURE", 
       width = 11, 
       height = 8.5, 
       units = "in")

#generate Cross-referencing table for T cells
names(tcell@meta.data)
tcellCrossRef <- tcell@meta.data[, c(37, 47, 48, 50, 51)]

tcellCrossReftop50 <- tcellCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.4) %>% 
  sample_n(size = 50) %>% column_to_rownames()

write.csv(tcellCrossReftop50, '/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcellCrossReftop50.csv')

#now for b cells
names(newbcell@meta.data)
newbcellCrossRef <- newbcell@meta.data[, c(46, 43, 47, 48, 49)]

newbcellCrossReftop40 <- newbcellCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.3) %>% 
  sample_n(size = 40) %>% column_to_rownames()

write.csv(newbcellCrossReftop40, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/Bcell_PURE/Markers/newbcellCrossReftop40.csv')


#now for monomacros
names(mmMyAnnot@meta.data)
mmMyAnnotCrossRef <- mmMyAnnot@meta.data[, c(45, 43, 50, 51, 52)]

mmMyAnnotCrossReftop50 <- mmMyAnnotCrossRef %>% 
  rownames_to_column() %>% 
  group_by(RNA_snn_res.0.2) %>% 
  sample_n(size = 50) %>% column_to_rownames()

write.csv(mmMyAnnotCrossReftop50, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro/Markers/mmMyAnnotCrossReftop50.csv')

#############################################################
ColMMMonacoref = createPalette(23,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(ColMMMonacoref)
names(ColMMMonacoref) <- levels(as.factor(monomacro$singlr_monaco_labels))

##fancy plot
MMmonplot <- DimPlot(monomacro, cols = ColMMMonacoref, group.by = "singlr_monaco_labels", label=FALSE, raster = FALSE, repel = TRUE)
MMmonplot <- LabelClusters(plot = MMmonplot, id = "singlr_monaco_labels", color = unique(ggplot_build(MMmonplot)$data[[1]]$colour), 
                       repel = TRUE, max.overlaps = Inf, force = 20, force_pull = 0.1, bg.color = "black", bg.r = 0.05) + NoLegend()


MMmonplot
#save fancy plot
ggsave(filename = "monomacro.SinglR.Monaco.labs2.pdf",
       plot = MMmonplot,
       device = "pdf", 
       path = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/", 
       width = 11, 
       height = 8.5, 
       units = "in")

################RUNNING CHETAH ON tcell WITH HPCA ref dataset
library(CHETAH)
library(celldex)
library(scRNAseq)
library(SingleR)

hpca.ref <- celldex::HumanPrimaryCellAtlasData()
hpca.ref <- as(hpca.ref, "SingleCellExperiment")


t <- as.SingleCellExperiment(tcell)
t <- CHETAHclassifier(input = t, ref_cells = hpca.ref, input_c = "logcounts", ref_ct = "label.fine")

tcell$CHETAH_hpca_fine_labels <- t$celltype_CHETAH

PlotCHETAH(input = t)

View(tcell@meta.data)
#compare tcell RNA[scale.data] to seurat ref RNA[scale.data]?
reference <- LoadH5Seurat("/vast/palmer/scratch/hinchcliff/dan46/SPA/PBMC_refSatija/pbmc_multimodal.h5seurat")
DimPlot(object = reference, reduction = "wnn.umap", group.by = "celltype.l2", label = TRUE, label.size = 3, repel = TRUE) + NoLegend()
View(reference)


##################run SingleR on nlmega
#load in reference 
library(celldex)
library(scRNAseq)
hpca.ref <- celldex::HumanPrimaryCellAtlasData()

#run automated annotations using broad labels
library(SingleR)
pred.bcell <- SingleR(test = as.SingleCellExperiment(bcell), ref = hpca.ref, assay.type.test=1,
                             labels = hpca.ref$label.fine)

bcell$singlr_main_labels <- pred.bcell$labels
levels(as.factor(bcell$singlr_main_labels))
#creat color palette for dimplot
P33 = createPalette(33,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P33)
names(P33) <- levels(as.factor(nlmega.small@meta.data$singlr_main_labels))

View(bcell@meta.data)

plot <- DimPlot(bcell, group.by = "singlr_main_labels", label=TRUE, raster = FALSE, repel = F) + NoLegend()
plot
#transfer ident information to LabelClusters(don't have to do this anymore, as long as I group.by above)
plot$data$singlr_main_labels <- nlmega.small@meta.data$singlr_main_labels
all(rownames(plot$data) == rownames(nlmega.small@meta.data))

#fancy plot
plot <- LabelClusters(plot = plot, id = "singlr_main_labels", color = unique(ggplot_build(plot)$data[[1]]$colour), 
                      repel = TRUE, force = 25, force_pull = 0.5, bg.color = "black", bg.r = 0.05)


####################################################################


##############Doublet Detection#################
library(scDblFinder)
#T cells
t <- as.SingleCellExperiment(tcell)
colLabels(t) <- tcell$RNA_snn_res.0.4
dbl.t <- findDoubletClusters(t)

View(dbl.t)
#outlier approach
library(scater)
chosen.doublet.t <- rownames(dbl.t)[isOutlier(dbl.t$num.de, type="lower", log=TRUE)]
chosen.doublet.t


FeaturePlot(stromal, features = c("LGR5", "MYL6", "ACTB", "TPM1", "COL12A1", "MFAP5", "PRG4", "CILP"))

##################################Identification of patient outliers in clustering
###############STROMAL

DimPlot(SScStrom, group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()
#DimPlot(SScStrom, cells = grep("pt01050", SScStrom$Patient_ID), group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()

select.cells <- CellSelector(plot = plot)
select.cells

#FB outlier patient = pt01033
SScStrom@meta.data[select.cells, 6]

#SMC/pericyte outlier patients = pt01050 + pt01051
select2 <- CellSelector(plot = plot)
SScStrom@meta.data[select2, 6]

#############T cells
DimPlot(SScTcell, group.by = "Patient_ID", label = F, raster = F, shuffle = T)
#DimPlot(SScTcell, cells = grep("pt...", tcell$Patient_ID), group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()

####no clusters are stark outliers
# nlmega@meta.data[grep("-", nlmega$Patient_ID),]
# nlmega[grep("-", nlmega$Patient_ID)]

seltcell <- CellSelector(plot = plot)
seltcell

#############B cells
DimPlot(SScBcell, group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()
####no clusters are stark outliers


############# MonoMacro
DimPlot(SScMM, group.by = "Patient_ID", label = F, raster = F, shuffle = T)
DimPlot(SScMM, cells = grep("pt01024", SScMM$Patient_ID), group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()

testclust <- c(grep("pt01033", SScMM$Patient_ID), grep("pt03016", SScMM$Patient_ID))
DimPlot(SScMM, cells = testclust, group.by = "Patient_ID", label = F, raster = F, shuffle = T) + NoLegend()

####outliers = pt03016 + pt01033
# nlmega@meta.data[grep("-", nlmega$Patient_ID),]
# nlmega[grep("-", nlmega$Patient_ID)]

selMM <- CellSelector(plot = plot)
selMM
SScMM@meta.data[selMM, 6]

 




















#########################
library("stringr")
library(dplyr)
cellannot <- read.table("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LGR5 Metadata Cell Annotations.txt", 
                        sep = "\t", 
                        header = TRUE,
                        row.names = 1)

cellannot <- cellannot %>% dplyr::rename(Well_ID = "X", AmitAnnot = "X.1")


# Get the well ID and amp batch ID from the barcode in the meta.data
barcode_parts <- strsplit(rownames(nlmega@meta.data), "_")

well_id <- sapply(barcode_parts, "[", 3)
amp_batch_id <- sapply(barcode_parts, "[", 2)

# Create a new data frame with the matching rows
matching_rows <- match(paste(well_id, amp_batch_id), paste(cellannot$Well_ID, cellannot$Amp_batch_ID))

new_data <- data.frame(barcode = rownames(nlmega@meta.data)[!is.na(matching_rows)], 
                       AmitAnnot = cellannot$AmitAnnot[matching_rows[!is.na(matching_rows)]])

#append to nlmega metadata
nlmega <- AddMetaData(nlmega, new_data, col.name = "AmitAnnot")


######################### SAME THING BUT FOR PBMC = APPEND AMITANNOT FOR PBMCs) ######################

View(PBMC@meta.data)
# Get the well ID and amp batch ID from the barcode in the meta.data
barcode_parts <- strsplit(rownames(PBMC@meta.data), "_")

well_id <- sapply(barcode_parts, "[", 3)
amp_batch_id <- sapply(barcode_parts, "[", 2)

# Create a new data frame with the matching rows
matching_rows <- match(paste(well_id, amp_batch_id), paste(cellannot$Well_ID, cellannot$Amp_batch_ID))

new_data <- data.frame(barcode = rownames(PBMC@meta.data)[!is.na(matching_rows)], 
                       AmitAnnot = cellannot$AmitAnnot[matching_rows[!is.na(matching_rows)]])

#append to PBMC metadata
PBMC <- AddMetaData(PBMC, new_data, col.name = "AmitAnnot")

######################### load in azimuth annotation ############################
library(tibble)
AziAnnot <- read.table("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/LGR5azimuth_pred.tsv", 
                        sep = "\t", 
                        header = TRUE,
                        row.names = 1)
View(AziAnnot)


new_data <- data.frame(barcode = rownames(PBMC@meta.data), 
                       PBMCclusters = PBMC$RNA_snn_res.0.8,
                       AziAnnot = AziAnnot$predicted.celltype.l2)

tc <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/tc.RDS")
TC_annot <- data.frame(barcode = rownames(tc@meta.data),
                       tcRes.0.2 = tc$RNA_snn_res.0.2)

BC_annot <- data.frame(barcode = rownames(finalnewbcell@meta.data),
                       BcellAnnot = finalnewbcell$Annots)

merged_data <- new_data %>%
  left_join(TC_annot, by = "barcode") %>%
  left_join(BC_annot, by = "barcode") %>%
  column_to_rownames(var = "barcode")

PBMC <- AddMetaData(PBMC, merged_data, col.name = "AziAnnot")

View(PBMC@meta.data)




#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#
nlmega
Idents(nlmega) <- "RNA_snn_res.0.8"
rownames(nlmega)[grep("^MCP", rownames(nlmega))]
VlnPlot(stromal, features = c("IL6", "TNF", "OSM", "IL1B", "COL1A1", "COL3A1", 
                             "TGFB1", "TGFB2", "TGFB3", "CCL2", "TIMP1", "FN1", "TNC"), 
        group.by = "Disease_Status",
        pt.size = 0)







#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~






#add annots to nlmega
#Add annotations for the clusters
nlmegclustnamedf <- data.frame(Clusts = nlmega$RNA_snn_res.0.8)
head(nlmegclustnamedf)

#take lookup table from totimmunecellprops.R
lookupImm

#Add clustlabs to totimmcell metadata
nlmegclustlabs <- data.frame(old = nlmega$RNA_snn_res.0.8) %>%
  rownames_to_column(var = "Cells") %>%
  inner_join(lookupImm, by = "old") %>%
  column_to_rownames(var = "Cells") %>%
  dplyr::rename("Clustlabs" = ".") %>%
  select(Clustlabs)
head(nlmegclustlabs)

nlmega <- AddMetaData(nlmega, nlmegclustlabs, col.name = "Clustlabs") #Append my Cluster Annots to nlmega metadata
names(nlmega@meta.data)
unique(nlmega@meta.data)[,45]
unique(nlmega$Clustlabs)


##COLORS FOR PLOT
#Create color vector for merging
nlmegaColors <- stack(Colnlmega) %>%
  select("old" = "ind", values) %>%
  inner_join(lookupImm, by = "old") %>%
  select("Clustlabs" = ".", values) %>%
  deframe()

nlmegaColors

nlmegaColorsheatmap <- stack(Colnlmega) %>%
  select("old" = "ind", values) %>%
  inner_join(lookupImm, by = "old")# %>%
  select("Clustlabs" = ".", values) %>%
  deframe()
nlmegaColorsheatmap
############### NLMEGA CLUSTER CELL MARKER HEATMAP ##################
nlmega.markers_res0.8 <- read_csv(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/CellMarkers/NEWtop10nlmega.markers_res0.8.csv")
View(nlmega.markers_res0.8)

#create nlmega without NAs
Idents(nlmega) <- "Disease_Status"
nlmeganoNA <- subset(nlmega, idents = c("Control", "SSC"))
unique(nlmeganoNA$Disease_Status)
unique(nlmeganoNA$Disease_Subtype)
nlmeganoNA$Disease_Status[grep("SSC", nlmeganoNA$Disease_Status)] <- "SSc" #grammar
nlmeganoNA$Disease_Subtype[grep("DSSC", nlmeganoNA$Disease_Subtype)] <- "dcSSc" #grammar
nlmeganoNA$Disease_Subtype[grep("LSSC", nlmeganoNA$Disease_Subtype)] <- "lcSSc" #grammar

testtab <- data.frame(Patient_ID = nlmeganoNA$Patient_ID) %>% 
  group_by(Patient_ID) %>% 
  mutate(num = n()) %>% 
  distinct(Patient_ID, num) %>%
  ungroup() 

unique(testtab$Patient_ID)
  testtab$num
head(testtab)

#average cells per patientID sample
avgcell <- testtab %>% summarize(Average = mean(num))
avgcell

nlmeganoNA

#create downsamples nlmeganoNA for heatmap
Idents(nlmeganoNA) <- "RNA_snn_res.0.8"
nlmeganoNA.small <- subset(nlmeganoNA, downsample = 300)
nlmeganoNA.small <- ScaleData(nlmeganoNA.small, features = nlmega.markers_res0.8$gene)

nlmeganoNA.small$Clustlabs <- factor(nlmeganoNA.small$Clustlabs, levels = c("Naive T", 
                                                                            "Fibro_1", 
                                                                            "Fibro_2",
                                                                            "NK/gdT",
                                                                            "Pericyte", 
                                                                            "Fibro_5", 
                                                                            "sT_eff", 
                                                                            "Endo",
                                                                            "DC",
                                                                            "Mf",
                                                                            "CD14+ Mo", #make sure this is right
                                                                            "B",
                                                                            "Krt",
                                                                            "Fibro_13",
                                                                            "Fibro_14",
                                                                            "CD16+ Mo", #make sure this is right
                                                                            "T", 
                                                                            "Fibro_17",
                                                                            "Mast", 
                                                                            "SMC",
                                                                            "FB_20",
                                                                            "Mlncyte",
                                                                            "IFN-I T",
                                                                            "Junk",
                                                                            "Plasma",
                                                                            "pDC",
                                                                            "EndoT",
                                                                            "S100B+/CD8+ T"))
#DoHeatmap(nlmeganoNA.small, features = nlmega.markers_res0.8$gene, slot = "scale.data", raster = TRUE)
unique(nlmeganoNA.small$Clustlabs)
############################################# complexheatmap version
nlmegadegmat <- nlmeganoNA.small@assays$RNA@scale.data[nlmega.markers_res0.8$gene, ]

#df for cluster color correspondance
nlmegMD <- data.frame(Clustlabs = nlmeganoNA.small$Clustlabs)
#View(nlmegMD)

nlmeglevel <- unique(nlmeganoNA$RNA_snn_res.0.8) %>% sort()

#cluster_anno <- factor(nlmeganoNA.small$RNA_snn_res.0.8, levels = nlmeglevel)
cluster_anno <- nlmeganoNA.small$Clustlabs
cluster_anno

myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)
#nlmega.markers_res0.8$gene
#View(nlmega.markers_res0.8)
nlmegShowGenes <- nlmega.markers_res0.8$gene[c(11,
                                               22,
                                               32,
                                               41,
                                               63,
                                               74,
                                               82,
                                               96,
                                               101,
                                               111,
                                               121,
                                               132,
                                               145,
                                               151,
                                               161,
                                               171,
                                               183,
                                               191,
                                               202, #FB_20
                                               211, #melanocytes
                                               221,
                                               248,
                                               254,
                                               264,
                                               271)]

nlmegHAtop = HeatmapAnnotation(df = nlmegMD, which = "column",
                              col = list(Clustlabs = V2NewColnlmegaLabs),
                              show_legend = FALSE,
                              show_annotation_name = FALSE) 
                                         
nlmegHAright = rowAnnotation(foo = anno_mark(at = which(rownames(nlmegadegmat) %in% nlmegShowGenes),
                                        labels = rownames(nlmegadegmat)[rownames(nlmegadegmat)%in%nlmegShowGenes],
                                        labels_gp = gpar(fontsize=7),
                                        extend = unit(0, "mm"),
                                        link_width = unit(5, "mm"),
                                        link_gp = gpar(lineheight = 0.01)))


nlmegheatmap <- Heatmap(nlmegadegmat, name = "Expression",  
        column_split = cluster_anno,
        cluster_columns = FALSE,
        show_column_dend = FALSE,
        cluster_column_slices = TRUE,
        column_title_gp = gpar(fontsize = 8),
        column_gap = unit(0.5, "mm"),
        cluster_rows = FALSE,
        show_row_dend = FALSE,
        show_row_names = FALSE,
        col = colorRamp2(myBreaks, myCol),
        row_names_gp = gpar(fontsize = 6),
        column_title_rot = 90,
        top_annotation = nlmegHAtop, #HeatmapAnnotation(foo = anno_block(gp = gpar(fill = scales::hue_pal()(28)))),
        right_annotation = nlmegHAright,
        show_column_names = FALSE,
        use_raster = TRUE)

png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/FINAL_CTRL_VS_SSC/nlmega/V2_COLORS_HIRES_Cluster_Gene_Markers_of_Global_Object.png", 
    height = 6, 
    width = 10, 
    units = "in",
    res = 300)

draw(nlmegheatmap,
     padding = unit(c(2, 2, 2, 5), "mm"),
     column_title ="Cluster Gene Markers of Global Object", 
     column_title_gp = gpar(fontsize = 15, fontface = "bold"))

dev.off()



View(nlmega@meta.data)


#~#~#~#~#~#~#~#~#~#~#~#~#~#~# VIOLIN PLOTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
Idents(nlmega) <- "RNA_snn_res.0.8"
strom <- subset(nlmega, idents = c("1", "2", "5", "13", "14", "17", "20"))

VlnPlot(strom, features = c("EGFR"), pt.size = 0, raster = FALSE)


################## nlmega NICHES prep: Find Doublets  ####################

######1. Doublet Detection with Clusters ###########

# Like 'findMarkers', this function will automatically
# retrieve cluster assignments from 'colLabels'.
library(scDblFinder)
sce.nlmega <- as.SingleCellExperiment(nlmega)

dbl.out <- findDoubletClusters(sce.nlmega, clusters = sce.nlmega$Clustlabs)
dbl.out

#lower threshold
library(scater)
chosen.doublet <- rownames(dbl.out)[isOutlier(dbl.out$num.de, type="lower", log=TRUE)]
chosen.doublet

#find markers for plotting heatmap
library(scran)
colLabels(sce.nlmega) <- sce.nlmega$Clustlabs
colLabels(sce.nlmega)
markers <- findMarkers(sce.nlmega, direction="up")
dbl.markers <- markers[["T"]]
dbl.markers

library(scater)
chosen <- rownames(dbl.markers)[dbl.markers$Top <= 10]
plotHeatmap(sce.nlmega, order_columns_by="label", colour_columns_by = "Clustlabs", column_annotation_colors = V2NewColnlmegaLabs,
            features=chosen, center=TRUE, symmetric=TRUE, zlim=c(-5, 5))
tcol <- list(V2NewColnlmegaLabs)
tcol <- V2NewColnlmegaLabs %>% stack() %>% select(values, ind) %>% deframe()
tcol



######2. Doublet detection by simulation ##########

library(BiocSingular)
set.seed(100)

# Setting up the parameters for consistency with denoisePCA();
# this can be changed depending on your feature selection scheme.
dbl.dens <- computeDoubletDensity(sce.nlmega, 
                                  d=ncol(reducedDim(sce.nlmega)))
dbl.dens
summary(dbl.dens)

sce.nlmega$DoubletScore <- dbl.dens
plotUMAP(sce.nlmega, colour_by="DoubletScore")
#View(nlmega@meta.data)
DblScore <- data.frame(rn = paste0(sce.nlmega$orig.ident, "_", sce.nlmega$AmpBatch, "_", sce.nlmega$Well), DblScore = sce.nlmega$DoubletScore) %>% column_to_rownames("rn")
head(DblScore)

#identify large outliers of doublet score within each sample, convert to doublet calls
dbl.calls <- doubletThresholding(data.frame(score=dbl.dens),
                                 method="griffiths", 
                                 perSample = TRUE,
                                 returnType="call")
sce.nlmega$DblCalls <- dbl.calls

summary(dbl.calls)
plotColData(sce.nlmega, x="label", y="DoubletScore", colour_by=I(dbl.calls))

names(nlmega@meta.data)

DblStuff

#Doublet Classification
set.seed(10010101)

#samples = independant capture ==> so unique ampbatch/well combo??
sce.nlmega.dbl <- scDblFinder(sce.nlmega,
                              samples = "AmpBatch",
                              clusters=colLabels(sce.nlmega))
sce.nlmega.dbl
plotUMAP(sce.nlmega.dbl, colour_by="scDblFinder.score")

sce.nlmega$DoubletClassification <- sce.nlmega.dbl$scDblFinder.score


##convert to seurat object
#nlmega.convert <- as.Seurat(sce.nlmega, counts = "counts", data=NULL)
#names(nlmega.convert@meta.data)

#transfer labels back to my main nlmega object
DblStuff <- data.frame(rn = paste0(sce.nlmega$orig.ident, "_", sce.nlmega$AmpBatch, "_", sce.nlmega$Well), 
                       DblScore = sce.nlmega$DoubletScore,
                       DblCalls = sce.nlmega$DblCalls,
                       DblClassification = sce.nlmega$DoubletClassification) %>% column_to_rownames("rn")

nlmega[["DoubletScore"]] <- DblStuff$DblScore
nlmega[["DoubletCalls"]] <- DblStuff$DblCalls
nlmega[["DoubletClassification"]] <- DblStuff$DblClassification


#Grammar + Subset to only include control and SSc
nlmega.NICHES <- subset(nlmega, idents = c("Control", "SSC"))
unique(nlmega.NICHES$Disease_Status)
unique(nlmega.NICHES$Disease_Subtype)

nlmega.NICHES$Disease_Status[grep("SSC", nlmega.NICHES$Disease_Status)] <- "SSc" #grammar
nlmega.NICHES$Disease_Subtype[grep("DSSC", nlmega.NICHES$Disease_Subtype)] <- "dcSSc" #grammar
nlmega.NICHES$Disease_Subtype[grep("LSSC", nlmega.NICHES$Disease_Subtype)] <- "lcSSc" #grammar

#save files
saveRDS(nlmega.NICHES, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmega_NICHESPREP_24_07_2023.rds")



##############################SAVE DATA#############################
saveRDS(mega, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/mega_SPA.rds")
#saveRDS(stromal, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/stromal.rds")
saveRDS(newstromal, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/newstromal.rds")

saveRDS(nlmega, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmega.rds")
saveRDS(nlmega, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmega_COPY_07_05_2023.rds")
saveRDS(nlmega, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmega_COPY_13_07_2023.rds")

saveRDS(nlmeganoNA, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmeganoNA.rds")
saveRDS(nlmeganoNA.small, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmeganoNA.small.rds")
saveRDS(tcellCrossReftop20, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcellCrossReftop20.rds")
saveRDS(nlmegaCrossReftop20, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/nlmegaCrossReftop20.rds")
saveRDS(pred.tcell, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/pred.tcell.fine.rds")
saveRDS(pred.nlmega.small, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/pred.nlmega.main.rds")
saveRDS(pred.tcellbach, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/pred.tcell.bach.rds")
saveRDS(newbcell, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/newbcell.RDS")
saveRDS(PBMC, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/PBMC.rds")
saveRDS(mmMyAnnot, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/mmMyAnnot.rds")


saveRDS(tcell, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/tcell.rds")
saveRDS(ColTcell, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/ColTcell.rds")
saveRDS(ColBcell, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/ColBcell.rds")
saveRDS(bcell, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Bcell-DC/bcell.rds")
saveRDS(Colmonomacro, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/Colmonomacro.rds")
saveRDS(monomacro, file = "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/MonoMacro/monomacro.rds")
saveRDS(dbl.t, "/vast/palmer/scratch/hinchcliff/dan46/SPA/NoLung/SubClusters/Tcell/dbl.t.rds")


