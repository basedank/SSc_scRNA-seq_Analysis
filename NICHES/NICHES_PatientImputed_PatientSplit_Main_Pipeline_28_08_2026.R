########################## NICHES w/ Patient split -- IMPUTED

#load in packages
require(Seurat)
require(NICHES)
require(SeuratWrappers)
library(SeuratData)
library(tidyr)
library(tibble)
library(dplyr)
library(ComplexHeatmap)

# Set WD
setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS")


#!#!#!#!#!#!#!#!#!#!#! LOAD IN OBJECTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#

#cell.to.cell
cell.to.cell <- readRDS("cell.to.cell_PatientImputed_PatientSplit_03_09_2026.rds")

#system.to.cell
system.to.cell <- readRDS("system.to.cell.PatientImputed_PatientSplit_03_09_2026.rds")

#cell.to.system
cell.to.system <- readRDS("cell.to.system_PatientImputed_PatientSplit_03_09_2026.rds")

#temp
temp <- readRDS("tempNICHES.PatientImputed_PatientSplit_03_09_2026.rds")

#imm.mes
imm.mes <- readRDS("imm.mes.rds")

#myeloid.mes
myeloid.mes <- readRDS("myeloid.mes.rds")

#load in split object
load('/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_nlmega_PatientImputed_PatientSplit_03_09_2026')

#load in scc.list intermediate object
load('/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/RDS/NICHES_scc.list_PatientImputed_PatientSplit_03_09_2026')

# Load Data
nlmega.NICHES <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/nlmega_NICHESPREP_24_07_2023.rds")

#################################################### Delete Cycling Cells
unique(nlmega.NICHES$Clustlabs)
nlmega.NICHES #119068 cells
sum(nlmega.NICHES$Clustlabs == "Cycling Cells") #417 cells

Idents(nlmega.NICHES) <- "Clustlabs"
nlmega.NICHES.noCyc <- subset(nlmega.NICHES, subset = Clustlabs != "Cycling Cells")
sum(nlmega.NICHES.noCyc$Clustlabs == "Cycling Cells") #0 cells
unique(nlmega.NICHES$Clustlabs)
nlmega.NICHES.noCyc # 118651 cells

#remove cycling cells from factor levels
levels(nlmega.NICHES.noCyc$RNA_snn_res.0.8)
length(unique(nlmega.NICHES.noCyc$RNA_snn_res.0.8)) #check to see if there are any Cycling cells left

length(levels(nlmega.NICHES.noCyc$Clustlabs))
levels(nlmega.NICHES.noCyc$Clustlabs)

library(forcats)
nlmega.NICHES.noCyc$RNA_snn_res.0.8 <- fct_drop(nlmega.NICHES.noCyc$RNA_snn_res.0.8) #removes Cycling cells (23) from levels
nlmega.NICHES.noCyc$Clustlabs <- fct_drop(nlmega.NICHES.noCyc$Clustlabs) #removes Cycling cells (23) from levels

length(levels(nlmega.NICHES.noCyc$RNA_snn_res.0.8))
levels(nlmega.NICHES.noCyc$RNA_snn_res.0.8)

length(levels(nlmega.NICHES.noCyc$Clustlabs))
levels(nlmega.NICHES.noCyc$Clustlabs)


#Scale data. Not necessary here but just sanity check
nlmega.NICHES.noCyc <- ScaleData(
  nlmega.NICHES.noCyc,
  features = rownames(nlmega.NICHES.noCyc)
)

# Set and check idents for celltype crossings
Idents(nlmega.NICHES.noCyc) <- "Patient_ID"

# Inspect data
table(Idents(nlmega.NICHES.noCyc))
table(nlmega.NICHES.noCyc$Disease_Status, nlmega.NICHES.noCyc$Patient_ID)


# Set and check idents for celltype crossings
table(nlmega.NICHES.noCyc$Patient_ID) == table(Idents(nlmega.NICHES.noCyc))

#1. Split by sample
split <- SplitObject(nlmega.NICHES.noCyc, split.by = 'Patient_ID')
split

# Make sure that data is normalized
split <- lapply(X = split, FUN = function(x) {
  x <- NormalizeData(x)
})

#2. Impute by sample
options(warn = 1)
set.seed(1234)
for (i in seq_along(split)) {

  sample_name <- names(split)[i]

  message(
    "Starting ", i, "/", length(split),
    ": ", sample_name,
    " at ", Sys.time()
  )

  t0 <- Sys.time()

  split[[i]] <- RunALRA(split[[i]])

  t1 <- Sys.time()

  message(
    "Finished ", sample_name,
    " in ",
    round(as.numeric(difftime(t1, t0, units = "mins")), 1),
    " minutes"
  )

  gc()
}

# Save imputed data
gc()
save(split,file='/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_nlmega_PatientImputed_PatientSplit_03_09_2026')

#2b. Add metadata
for(i in 1:length(split)){
Idents(split[[i]]) <- split[[i]]$RNA_snn_res.0.8
split[[i]] <- RenameIdents(split[[i]],c("1"='Mesenchyme',     #FB
                                          "2"='Mesenchyme',     #FB
                                          "5"='Mesenchyme',     #FB            
                                          "13"='Mesenchyme',      #FB     
                                          "14"='Mesenchyme',    #FB     
                                          "17"='Mesenchyme'  ,   #FB           
                                          "20"='Mesenchyme',     #FB
                                          "4" = 'Mesenchyme', #Pericytes
                                          "19" = 'Mesenchyme', #SMC
                                        
                                          "0"='Immune',       #Naive T cells
                                          "3"='Immune',           #NK/gdT
                                          "6"='Immune',         #skinT cells
                                          "11"='Immune',    #B cells
                                          "16"='Immune',   #T cells
                                          "22"='Immune',  #IFNy T cells
                                          "24"='Immune',     #plasma
                                          "25"='Immune',    #pDC
                                          "27"='Immune',   #S100B+ CD8+ T cells
                                        
                                          "8"='Immune',       #DC       
                                          "9"='Immune',        #Mf    
                                          "10"='Immune',       #cMo   (CD14+)
                                          "15"='Immune',   #ncMo (CD16+)
                                          "18"='Immune',       #Mast
                                        
                                          "12"='Epithelium', #Keratinocytes
                                          "21"='Epithelium' , #Melanocytes/Schwann  
                                        
                                          "7" = 'Endothelium',  #VascEndoT  
                                          "26" = 'Endothelium' #Lymphatic
                                        ))

split[[i]]$CellClass <- Idents(split[[i]])
Idents(split[[i]]) <- split[[i]]$Clustlabs
}

#3. Run NICHES, with all three outputs selected
scc.list <- list()
set.seed(1234)
for(i in 1:length(split)){
  print(i)
  scc.list[[i]] <- RunNICHES(split[[i]],
                             LR.database = "fantom5",
                             species = "human",
                             assay = "alra",
                             cell_types = "Clustlabs",
                             meta.data.to.map = names(split[[i]]@meta.data),
                             SystemToCell = T,
                             CellToCell = T,
                             CellToSystem = T)
}
names(scc.list) <- names(split)     


# Save NICHE'D data
gc()
save(scc.list,file='/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_NICHES_scc.list_PatientImputed_PatientSplit_03_09_2026')

#4. Merge outputs together for each analysis
temp.list <- list()
for(i in 1:length(scc.list)){
  temp.list[[i]] <- scc.list[[i]]$CellToCell # Isolate CellToCell Signaling
}
cell.to.cell <- merge(temp.list[[1]],temp.list[2:length(temp.list)])
cell.to.cell

#save
saveRDS(cell.to.cell, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_cell.to.cell_PatientImputed_PatientSplit_03_09_2026.rds")



temp.list <- list()
for(i in 1:length(scc.list)){
  temp.list[[i]] <- scc.list[[i]]$SystemToCell # Isolate SystemToCell Signaling
}
system.to.cell <- merge(temp.list[[1]],temp.list[2:length(temp.list)])
system.to.cell

#save
saveRDS(system.to.cell, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_system.to.cell.PatientImputed_PatientSplit_03_09_2026.rds")



temp.list <- list()
for(i in 1:length(scc.list)){
  temp.list[[i]] <- scc.list[[i]]$CellToSystem # Isolate CellToSystem Signaling
}
cell.to.system <- merge(temp.list[[1]],temp.list[2:length(temp.list)])
cell.to.system

#save
saveRDS(cell.to.system, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_cell.to.system_PatientImputed_PatientSplit_03_09_2026.rds")

















#5. Clean niches data
cell.to.cell
table(Idents(cell.to.cell))
table(Idents(cell.to.cell),cell.to.cell$Patient_ID.Joint) #Daniel: sanity check ==> these L-R interactions are happening within each patient
VlnPlot(cell.to.cell,
        features = 'nFeature_CellToCell',
        group.by = 'Disease_Status.Joint',
        pt.size=0,log = T)

VlnPlot(cell.to.cell,
        features = 'nFeature_CellToCell',
        group.by = 'Patient_ID.Joint',
        pt.size=0,log = T) + NoLegend()

temp <- subset(cell.to.cell,nFeature_CellToCell>100) #subset to more than 100 L-R interactions per cell-cell combo? Maybe try 50 later
temp


Layers(temp[["CellToCell"]]) #check layers before

# Reproduce the old merged-assay behavior
DefaultAssay(temp) <- "CellToCell"
temp <- JoinLayers(
  temp,
  assay = "CellToCell"
)

Layers(temp[["CellToCell"]]) #check layers after

VlnPlot(temp,
        features = 'nFeature_CellToCell',
        group.by = 'Disease_Status.Joint',
        pt.size=0,log = T)

VlnPlot(temp,
        features = 'nFeature_CellToCell',
        group.by = 'Patient_ID.Joint',
        pt.size=0,log = T)+NoLegend()

#6. Visualization
# Perform initial visualization
temp <- ScaleData(temp)
temp <- FindVariableFeatures(temp)
temp <- RunPCA(temp,npcs = 100)
ElbowPlot(temp,ndim=100) #I'd say anywhere 20-25 PCA dims are to be kept
PCHeatmap(temp,balanced=T,cells=200,dims=1:9)
PCHeatmap(temp,balanced=T,cells=200,dims=10:18)
PCHeatmap(temp,balanced=T,cells=200,dims=19:27)
PCHeatmap(temp,balanced=T,cells=200,dims=28:36)

#continue on with pipeline
temp <- RunUMAP(temp,dims = 1:20)

p1 <- DimPlot(temp,group.by = 'Disease_Status.Sending',shuffle = T, raster = FALSE)
p2 <- DimPlot(temp,group.by = 'Patient_ID.Sending',shuffle = T, raster = FALSE)+NoLegend()
p3 <- DimPlot(temp,group.by = 'CellClass.Sending',shuffle = T,label = T, raster = FALSE)
p4 <- DimPlot(temp,group.by = 'CellClass.Receiving',shuffle = T,label = T, raster = FALSE)
cowplot::plot_grid(p1,p2,p3,p4)

DimPlot(temp,group.by = 'DoubletCalls.Sending',shuffle = T,label = T, raster = FALSE)


#save plot
library(ggplot2)
ggsave(filename = "Cell-Cell Overview (Filtered 100) - 26-08-2026.png",
       plot = last_plot(),
       device = "png",
       path = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Plots",
       width = 11,
       height = 8.5,
       units = "in")

#save file
saveRDS(temp, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/RDS/tempfilt100LRinteractions_NICHES_PatientImputed_PatientSplit_26_08_2026.rds")




#################################################################################
###################    Look at Immune-Mesenchyme interaction     ################
#################################################################################

imm.mes <- subset(temp,subset=CellClass.Sending == 'Immune')
imm.mes <- subset(imm.mes,subset=CellClass.Receiving == 'Mesenchyme')
#imm.mes <- subset(imm.mes,subset=CellClass.Sending != 'Multiplet')
imm.mes

table(imm.mes$CellClass.Joint)
imm.mes <- ScaleData(imm.mes)
imm.mes <- FindVariableFeatures(imm.mes)
imm.mes <- RunPCA(imm.mes)

ElbowPlot(imm.mes,ndims = 50) #16 PCAs seems reasonable to keep
imm.mes <- RunUMAP(imm.mes,dims = 1:16)
imm.mes <- FindNeighbors(imm.mes,dims = 1:16)
imm.mes <- FindClusters(imm.mes,resolution = 0.3)
DimPlot(imm.mes)

#save file
saveRDS(imm.mes, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/RDS/imm.mes_PatientImputed_PatientSplit_26_08_2026.rds")


#################### COLORS #########################
library(Polychrome)

# #colors for signaling archetype imm.mes
# P11 = createPalette(11,  c("#ff0000", "#00ff00", "#0000ff"))
# swatch(P11)
# names(P11) <- levels(imm.mes$CellToCell_snn_res.0.3)
# ColImmMesArch <- P11
# saveRDS(ColImmMesArch, file = "ColImmMesArch.27.08.2023.rds")
ColImmMesArch <- readRDS(file = "ColImmMesArch.27.08.2023.rds")

# #Colors for Clustlabs Sending = Immune
# P14 = createPalette(14,  c("#ff0000", "#00ff00", "#0000ff"))
# swatch(P14)
# names(P14) <- unique(imm.mes$Clustlabs.Sending)
# ColImm <- P14
# saveRDS(ColImm, file = "ColImm.27.08.2023.rds")
ColImm <- readRDS(file = "ColImm.27.08.2023.rds")

#Colors for Clustlabs Receiving = Mesenchyme
# P9 = createPalette(9,  c("#ff0000", "#00ff00", "#0000ff"))
# swatch(P9)
# names(P9) <- unique(imm.mes$Clustlabs.Receiving)
# P9[4] <- "#000000" #change Fibro_PTGDS color to more visible: black
# P9
# ColMes <- P9
#saveRDS(ColMes, file = "ColMes.27.08.2023.rds")
ColMes <- readRDS(file = "ColMes.27.08.2023.rds")

#Colors for patient id
P116 = createPalette(116,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P116)
names(P116) <- levels(imm.mes$Patient_ID.Sending)

Idents(imm.mes) <- "CellToCell_snn_res.0.3"

#Plots
p1 <- DimPlot(imm.mes, group.by = 'Disease_Status.Sending')
p2 <- DimPlot(imm.mes, cols = P11, group.by = "CellToCell_snn_res.0.3")+ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(imm.mes, cols = P14, group.by = "Clustlabs.Sending")
p4 <- DimPlot(imm.mes, cols = P9, group.by = "Clustlabs.Receiving")
p5 <- DimPlot(imm.mes, group.by = "Tissue.Sending")
p6 <- DimPlot(imm.mes, group.by = "Tissue.Receiving")

cowplot::plot_grid(p1,p2,p3,p4,p5,p6)
p1+p2+p3+p4+p5

p7 <- DimPlot(imm.mes,cols = P116, group.by = "Patient_ID.Sending") + theme(legend.text=element_text(size=6))
#str_wrap(names(P9), width = 3, whitespace_only = FALSE)
p7

#save plot
ggsave(filename = "Imm.Mes Patient_ID.png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/Plots/imm.mes",
       width = 11,
       height = 8.5,
       units = "in")

p8 <- FeaturePlot(imm.mes,'WNT7A?LRP6',order = T,pt.size = 1,max.cutoff = 6)
p9 <- FeaturePlot(imm.mes,'EREG?EGFR',order = T,pt.size = 1,max.cutoff = 6) #'PDGFB?PDGFRB'
cowplot::plot_grid(p8, p9)





########Find markers
#mark.imm.mes <- FindMarkers(imm.mes,ident.1 = '1',only.pos = T) #I don't understand what pct.1 and pct.2 is in this case
#mark.imm.mes$ratio <- mark.imm.mes$pct.1/mark.imm.mes$pct.2
#View(mark.imm.mes)
#Idents(imm.mes) # = levels(imm.mes$CellToCell_snn_res.0.3)

Idents(imm.mes) <- "Disease_Status.Joint" #unique(imm.mes$Disease_Status.Joint)
Idents(imm.mes)

#Find upregulated L-R interactions among diseased cells
DEG.imm.mes <- FindMarkers(imm.mes,ident.1 = 'SSc - SSc', only.pos = T)
DEG.imm.mes$ratio <- DEG.imm.mes$pct.1/DEG.imm.mes$pct.2
View(DEG.imm.mes)
write.csv(DEG.imm.mes, file = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/imm.mes/Markers/SSc-SSc.DEGs.imm.mes.csv")


FeaturePlot(imm.mes, features = c("SPP1—ITGAV"))







#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#

#Myeloid cells (Clustlabs.Sending == "Mf", "DC", "CD14+ Mo", "CD16+ Mo") -- Mesenchyme
myeloid.mes <- subset(temp,subset=Clustlabs.Sending== c("CD14+ Mo", "CD16+ Mo", "DC", "Mf"))
myeloid.mes <- subset(myeloid.mes,subset=CellClass.Receiving=='Mesenchyme')
#myeloid.mes <- subset(myeloid.mes,subset=CellClass.Sending!='Multiplet')

table(myeloid.mes$CellClass.Joint)
table(myeloid.mes$Clustlabs.Sending, myeloid.mes$Clustlabs.Receiving)
myeloid.mes <- ScaleData(myeloid.mes)
myeloid.mes <- FindVariableFeatures(myeloid.mes)
myeloid.mes <- ScaleData(myeloid.mes)
myeloid.mes <- RunPCA(myeloid.mes)

ElbowPlot(myeloid.mes,ndims = 50) #I chose the first 11 dims
myeloid.mes <- RunUMAP(myeloid.mes,dims = 1:11)
myeloid.mes <- FindNeighbors(myeloid.mes,dims = 1:11)
myeloid.mes <- FindClusters(myeloid.mes,resolution = 0.4) #i also tried 0.5
DimPlot(myeloid.mes)

#save file
saveRDS(myeloid.mes, file = "myeloid.mes.PatientSplit.27.08.2023.rds")

Idents(myeloid.mes) <- "CellToCell_snn_res.0.4"

#color for myeloid.mes signaling archetype
# P7 = createPalette(7,  c("#ff0000", "#00ff00", "#0000ff"))
# swatch(P7)
# names(P7) <- levels(myeloid.mes$CellToCell_snn_res.0.4)
# Colmyeloid.mes <- P7
# saveRDS(Colmyeloid.mes, file = "Colmyeloid.mes.27.08.2023.rds")
Colmyeloid.mes <- readRDS(file = "Colmyeloid.mes.27.08.2023.rds")

#color for patients myeloid.mes
length(unique(myeloid.mes$Patient_ID.Joint))

P108 = createPalette(108,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P108)
names(P108) <- levels(myeloid.mes$Patient_ID.Joint)

p1 <- DimPlot(myeloid.mes,group.by = 'Disease_Status.Sending')
p2 <- DimPlot(myeloid.mes, cols = P7, group.by = "CellToCell_snn_res.0.4") + ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(myeloid.mes, cols = ColImm, group.by = 'Clustlabs.Sending')
p4 <- DimPlot(myeloid.mes, cols = P9, group.by = 'Clustlabs.Receiving')
p5 <- DimPlot(myeloid.mes, group.by = 'Tissue.Sending')
p6 <- DimPlot(myeloid.mes, group.by = 'Tissue.Receiving')
p1+p2+p3+p4+p5+p6

DimPlot(myeloid.mes[myeloid.mes$Patient_ID.Sending["pt01023"]],cols=P105, group.by = Patient_ID.Sending)
p5

p7 <- DimPlot(myeloid.mes,cols = P108, group.by = "Patient_ID.Joint") + theme(legend.text=element_text(size=6))
p7


ggsave(filename = "Myeloid.mes Patient_ID.png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/myeloid.mes/Plots",
       width = 15,
       height = 8.5,
       units = "in")

# #Code to find out which Patient_ID contributes to cluster 6 = driven by 1 individual (Ctrl008?)
# cluster_six_cells <- myeloid.mes@meta.data %>%
#   filter(CellToCell_snn_res.0.4 == 6)
# View(cluster_six_cells)


myeloid.mes[myeloid.mes$Patient_ID.Sending["pt01023"]]
unique(myeloid.mes$Patient_ID.Sending)u

#Identify patients
ptplot <- DimPlot(myeloid.mes, cols = P108, group.by = "Patient_ID.Sending", raster = FALSE) + NoLegend()
ptplot

#it is Ctrl008 in this case!
LabelClusters(ptplot, id = "Patient_ID.Sending", 
              color = unique(ggplot_build(ptplot)$data[[1]]$colour), 
              size = 5, repel = T, box.padding = 0.1,
              force = 1,
              force_pull = 1,
              max.overlaps = Inf) 


Idents(myeloid.mes) # = the idents are still on the CellToCell_snn_res.0.4

##once again, no idea what the ident.1 = "5" means... maybe find markers that are driving the signaling archetype 5 (CellClass_snn_res.0.3 = "5")?
#mark.myeloid.mes <- FindMarkers(myeloid.mes,ident.1 = '5',only.pos = T)
#mark.myeloid.mes$ratio <- mark.myeloid.mes$pct.1/mark.myeloid.mes$pct.2
#View(mark.myeloid.mes)

Idents(myeloid.mes) <- "Disease_Status.Joint" #unique(imm.mes$Disease_Status.Joint)
Idents(myeloid.mes)

#Find upregulated L-R interactions among diseased cells
DEG.myeloid.mes <- FindMarkers(myeloid.mes,ident.1 = 'SSc - SSc',only.pos = T) #I don't understand what pct.1 and pct.2 is in this case
DEG.myeloid.mes$ratio <- DEG.myeloid.mes$pct.1/DEG.myeloid.mes$pct.2
View(DEG.myeloid.mes)
write.csv(DEG.myeloid.mes, file = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/myeloid.mes/Markers/SSc-SSc.DEGs.myeloid.mes.csv")




#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#

#Imm-Imm
imm.imm <- subset(temp,subset=CellClass.Sending=='Immune')
imm.imm <- subset(imm.imm,subset=CellClass.Receiving=='Immune')
#imm.imm <- subset(imm.imm,subset=CellClass.Sending!='Multiplet')
table(imm.imm$CellClass.Joint)
imm.imm <- ScaleData(imm.imm)
imm.imm <- FindVariableFeatures(imm.imm)
imm.imm <- ScaleData(imm.imm)
imm.imm <- RunPCA(imm.imm)
ElbowPlot(imm.imm,ndims = 50) #little drop-off after 16 pcas
imm.imm <- RunUMAP(imm.imm,dims = 1:16)
imm.imm <- FindNeighbors(imm.imm,dims = 1:16)
imm.imm <- FindClusters(imm.imm,resolution = 0.2)
DimPlot(imm.imm)

#0.4 = 15 clusters
#0.2 = 11 clusters

#save file
saveRDS(imm.imm, file = "imm.imm.PatientSplit.27.08.2023.rds")


Idents(imm.imm) <- "CellToCell_snn_res.0.2"

##generate colors
#Colimm.imm = createPalette(11,  c("#ff0000", "#00ff00", "#0000ff"))
#swatch(Colimm.imm)
#names(Colimm.imm) <- levels(imm.imm$CellToCell_snn_res.0.2)
#saveRDS(Colimm.imm, file = "Colimm.imm.27.08.2023.rds")
Colimm.imm <- readRDS(file = "Colimm.imm.27.08.2023.rds")

unique(imm.imm$Patient_ID.Joint)
P111 = createPalette(111,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P111)
names(P111) <- levels(imm.imm$Patient_ID.Joint)

#Plots
DimPlot(imm.imm)
p1 <- DimPlot(imm.imm,group.by = 'Disease_Status.Sending')
p2 <- DimPlot(imm.imm, cols = Colimm.imm)+ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(imm.imm, cols = ColImm, group.by = 'Clustlabs.Sending')
p4 <- DimPlot(imm.imm, cols = ColImm, group.by = 'Clustlabs.Receiving')
p5 <- DimPlot(imm.imm, group.by = 'Tissue.Sending')
p6 <- DimPlot(imm.imm, group.by = 'Tissue.Receiving')
p1+p2+p3+p4+p5+p6


p7 <- DimPlot(imm.imm, cols = P111, group.by = "Patient_ID.Joint") + theme(legend.text=element_text(size=6))
p7


ggsave(filename = "Imm.Imm Patient_ID.png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/imm.imm/Plots",
       width = 15,
       height = 8.5,
       units = "in")


##Find upregulated L-R interactions among diseased cells
Idents(imm.imm) <- "Disease_Status.Joint" #unique(imm.mes$Disease_Status.Joint)
Idents(imm.imm)

DEG.imm.imm <- FindMarkers(imm.imm,ident.1 = 'SSc - SSc',only.pos = T)
DEG.imm.imm$ratio <- DEG.imm.imm$pct.1/DEG.imm.imm$pct.2
View(DEG.imm.imm)
write.csv(DEG.imm.imm, file = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/imm.imm/Markers/SSc-SSc.DEGs.imm.imm.csv")



#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#


#Mes-Imm
unique(temp$CellClass.Sending)
mes.imm <- subset(temp,subset=CellClass.Sending=='Mesenchyme')
mes.imm <- subset(mes.imm,subset=CellClass.Receiving=='Immune')
#mes.imm <- subset(mes.imm,subset=CellClass.Sending!='Multiplet')
table(mes.imm$CellClass.Joint)
mes.imm <- ScaleData(mes.imm)
mes.imm <- FindVariableFeatures(mes.imm)
mes.imm <- ScaleData(mes.imm)
mes.imm <- RunPCA(mes.imm)
ElbowPlot(mes.imm,ndims = 50) #little drop-off after 15 pcas
mes.imm <- RunUMAP(mes.imm,dims = 1:15)
mes.imm <- FindNeighbors(mes.imm,dims = 1:15)
mes.imm <- FindClusters(mes.imm,resolution = 0.2)
DimPlot(mes.imm)

#save file
saveRDS(mes.imm, file = "mes.immPatientSplit.27.08.2023.rds")

Idents(mes.imm) <- "CellToCell_snn_res.0.2" # 13 clusters

#generate colors
P15 = createPalette(15,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P15)
names(P15) <- levels(mes.imm$CellToCell_snn_res.0.3)

P122 = createPalette(122,  c("#ff0000", "#00ff00", "#0000ff"))
swatch(P122)
names(P122) <- levels(mes.imm$Patient_ID.Joint)
################################################ i left off here on 27/08/2023
#Plots
DimPlot(mes.imm)
p1 <- DimPlot(mes.imm, group.by = 'Disease_Status.Sending')
p2 <- DimPlot(mes.imm) + ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(mes.imm, cols = ColMes, group.by = 'Clustlabs.Sending')
p4 <- DimPlot(mes.imm, cols = ColImm, group.by = 'Clustlabs.Receiving')
p1+p2+p3+p4

  p5 <- DimPlot(mes.imm, cols = P122, group.by = "Patient_ID.Joint") + theme(legend.text=element_text(size=4))
p5

p6 <- DimPlot(mes.imm, group.by = 'Tissue.Sending')
p7 <- DimPlot(mes.imm, group.by = 'Tissue.Receiving')
cowplot::plot_grid(p6, p7)

ggsave(filename = "Mes.Imm Tissue.png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/Plots/",
       width = 11,
       height = 8.5,
       units = "in")


##Find upregulated L-R interactions among diseased cells
Idents(mes.imm) <- "Disease_Status.Joint" #unique(imm.mes$Disease_Status.Joint)
Idents(mes.imm)

DEG.mes.imm <- FindMarkers(mes.imm,ident.1 = 'SSc - SSc',only.pos = T)
DEG.mes.imm$ratio <- DEG.mes.imm$pct.1/DEG.mes.imm$pct.2
View(DEG.mes.imm)
write.csv(DEG.mes.imm, file = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/Markers/SSc-SSc.DEGs.mes.imm.csv")




#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#

#Epi-End
epi.end <- subset(temp,subset=CellClass.Sending=='Epithelium')
epi.end <- subset(epi.end,subset=CellClass.Receiving=='Endothelium')
epi.end <- subset(epi.end,subset=CellClass.Sending!='Multiplet')
table(epi.end$CellClass.Joint)
epi.end <- ScaleData(epi.end)
epi.end <- FindVariableFeatures(epi.end)
epi.end <- RunPCA(epi.end)
ElbowPlot(epi.end,ndims = 50)
epi.end <- RunUMAP(epi.end,dims = 1:8)
epi.end <- FindNeighbors(epi.end,dims = 1:8)
epi.end <- FindClusters(epi.end,resolution = 0.4)
DimPlot(epi.end)
p1 <- DimPlot(epi.end,group.by = 'Disease_Status.Sending')
p2 <- DimPlot(epi.end)+ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(epi.end,group.by = 'Manuscript_Identity.Sending')
p4 <- DimPlot(epi.end,group.by = 'Manuscript_Identity.Receiving')
mark.epi.end <- FindMarkers(epi.end,ident.1 = '5',only.pos = T)
mark.epi.end$ratio <- mark.epi.end$pct.1/mark.epi.end$pct.2
View(mark.epi.end)
p5 <- FeaturePlot(epi.end,'FGF2—FGFR1',order = T,pt.size = 1,max.cutoff = 6)
p6 <- FeaturePlot(epi.end,'BMP5—ACVR2A',order = T,pt.size = 1,max.cutoff = 4)
cowplot::plot_grid(p1,p2,p3,p4,p5,p6)

#Epi-Epi
epi.epi <- subset(temp,subset=CellClass.Sending=='Epithelium')
epi.epi <- subset(epi.epi,subset=CellClass.Receiving=='Epithelium')
epi.epi <- subset(epi.epi,subset=CellClass.Sending!='Multiplet')
table(epi.epi$CellClass.Joint)
epi.epi <- ScaleData(epi.epi)
epi.epi <- FindVariableFeatures(epi.epi)
epi.epi <- RunPCA(epi.epi)
ElbowPlot(epi.epi,ndims = 50)
epi.epi <- RunUMAP(epi.epi,dims = 1:8)
epi.epi <- FindNeighbors(epi.epi,dims = 1:8)
epi.epi <- FindClusters(epi.epi,resolution = 0.4)
DimPlot(epi.epi)
p1 <- DimPlot(epi.epi,group.by = 'Disease_Status.Sending')
p2 <- DimPlot(epi.epi)+ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(epi.epi,group.by = 'Manuscript_Identity.Sending')
p4 <- DimPlot(epi.epi,group.by = 'Manuscript_Identity.Receiving')
mark.epi.epi <- FindMarkers(epi.epi,ident.1 = '1',only.pos = T)
mark.epi.epi$ratio <- mark.epi.epi$pct.1/mark.epi.epi$pct.2
View(mark.epi.epi)
p5 <- FeaturePlot(epi.epi,'WNT7A—FZD5',order = T,pt.size = 1,max.cutoff = 6)
p6 <- FeaturePlot(epi.epi,'NOV—NOTCH1',order = T,pt.size = 1,max.cutoff = 6)
cowplot::plot_grid(p1,p2,p3,p4,p5,p6)
FeaturePlot(epi.epi,'WNT7A—FZD5',order = T,pt.size = 1,max.cutoff = 6)
FeaturePlot(epi.epi,'NOV—NOTCH1',order = T,pt.size = 1,max.cutoff = 6)
FeaturePlot(epi.epi,'FGF2—FGFR3',order = T,pt.size = 1,max.cutoff = 6)
FeaturePlot(epi.epi,'IGF2—IGF2R',order = T,pt.size = 1,max.cutoff = 30)

#Epi-Imm
epi.imm <- subset(temp,subset=CellClass.Sending=='Epithelium')
epi.imm <- subset(epi.imm,subset=CellClass.Receiving=='Immune')
epi.imm <- subset(epi.imm,subset=CellClass.Sending!='Multiplet')
table(epi.imm$CellClass.Joint)
epi.imm <- ScaleData(epi.imm)
epi.imm <- FindVariableFeatures(epi.imm)
epi.imm <- RunPCA(epi.imm)
ElbowPlot(epi.imm,ndims = 50)
epi.imm <- RunUMAP(epi.imm,dims = 1:25)
epi.imm <- FindNeighbors(epi.imm,dims = 1:25)
epi.imm <- FindClusters(epi.imm,resolution = 0.4)
DimPlot(epi.imm)
p1 <- DimPlot(epi.imm,group.by = 'Disease_Status.Sending')
p2 <- DimPlot(epi.imm)+ggplot2::ggtitle('Signaling Archetype')
p3 <- DimPlot(epi.imm,group.by = 'Manuscript_Identity.Sending')
p4 <- DimPlot(epi.imm,group.by = 'Manuscript_Identity.Receiving')
mark.epi.imm <- FindMarkers(epi.imm,ident.1 = '4',only.pos = T)
mark.epi.imm$ratio <- mark.epi.imm$pct.1/mark.epi.imm$pct.2
View(mark.epi.imm)
p5 <- FeaturePlot(epi.imm,'LTB—LTBR',order = T,pt.size = 1,max.cutoff = 30) #TNF-C
p6 <- FeaturePlot(epi.imm,'TNF—TNFRSF1A',order = T,pt.size = 1,max.cutoff = 15)
cowplot::plot_grid(p1,p2,p3,p4,p5,p6)

save(mark.epi.end,file = 'mark.epi.end.Robj')
save(mark.imm.mes,file = 'mark.imm.mes.Robj')
save(mark.epi.epi,file = 'mark.epi.epi.Robj')
save(mark.epi.imm,file = 'mark.epi.imm.Robj')



########### Imm-Mes Cell-to-Cell Heatmap #################
View(DEG.imm.mes)
DEG.imm.mes
colnames(DEG.imm.mes)

#filter out markers
Imm.mes.markers.filt <- DEG.imm.mes %>%
  dplyr::filter(p_val_adj < 0.05)

Imm.mes.markers.filt
  
dim(DEG.imm.mes)
dim(Imm.mes.markers.filt)
rownames(Imm.mes.markers.filt)
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# START BUILDING HEATMAP #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 

#Create dataframe with Cell to Cell L-R interactions
CtC_imm.mes_matrix <- data.frame(imm.mes@assays$CellToCell@data[rownames(Imm.mes.markers.filt),])
head(CtC_imm.mes_matrix)
View(CtC_imm.mes_matrix)

head(colnames(CtC_imm.mes_matrix))#colnames of the dense matrix
head(colnames(imm.mes@assays$CellToCell@data[rownames(Imm.mes.markers.filt),])) #colnames of the sparse matrix

colnames(CtC_imm.mes_matrix) <- colnames(imm.mes@assays$CellToCell@data[rownames(Imm.mes.markers.filt),]) #change periods in dense matrix names back to em-dashes
head(colnames(CtC_imm.mes_matrix)) #colnames of the dense matrix


#scale the L-R expression matrix
CtC_imm.mes_matrix.scaled <- t(apply(CtC_imm.mes_matrix, 1, scale))
colnames(CtC_imm.mes_matrix.scaled)
colnames(CtC_imm.mes_matrix.scaled) <- colnames(CtC_imm.mes_matrix) #add in correct column names
View(CtC_imm.mes_matrix.scaled)
View(CtC_imm.mes_matrix)

dim(CtC_imm.mes_matrix.scaled) #26 rows, 26601 columns


#pullout CD14+ monocytes
pulloutCD14 <- data.frame(Sending = imm.mes$SendingType) %>%
  filter(Sending == "CD14+ Mo")
head(pulloutCD14)
View(pulloutCD14)

cd14 <- CtC_imm.mes_matrix[,rownames(pulloutCD14)]
cd14.scaled <- t(apply(cd14, 1, scale))
colnames(cd14.scaled) <- colnames(cd14) #add in correct column names
View(cd14.scaled)

#Load in color palettes:
library(circlize)
library(viridisLite)
#z_score_ <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)
V2NewColnlmegaLabs <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/V2NewColnlmegaLabs.rds")


# Create a data frame with the metadata for each sample
metadataCtC_imm.mes <- data.frame('Sending_Cell_Type' = imm.mes$SendingType,
                          'Receiving_Cell_Type' = imm.mes$ReceivingType,
                          'Disease_Status' = imm.mes$Disease_Status.Receiving,
                          'Disease_Subtype' = factor(imm.mes$Disease_Subtype.Receiving, levels = c("Control", "lcSSc", "dcSSc")),
                          'Patient_ID' = imm.mes$Patient_ID.Receiving,
                          row.names = rownames(imm.mes@meta.data))
metadataCtC_imm.mes

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~ PLOTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~
##########################Set order of columns
#metadataCtC_imm.mes$Cell_Type <- factor(metadataCtC_imm.mes$Cell_Type, levels = levels(top2.StC.markers.filt$cluster))
#levels(metadataCtC_imm.mes$Cell_Type)
col_order_CtC_imm.mes <- order(metadataCtC_imm.mes$Sending_Cell_Type, 
                               metadataCtC_imm.mes$Receiving_Cell_Type, 
                               metadataCtC_imm.mes$Disease_Status, 
                               metadataCtC_imm.mes$Disease_Subtype)
head(col_order_CtC_imm.mes)

# Set up the row and column annotations
library(ComplexHeatmap)

CtC_imm.mes_annot_col = HeatmapAnnotation(df = metadataCtC_imm.mes, which = "column", 
                                          col = list(Sending_Cell_Type = V2NewColnlmegaLabs,
                                                     Receiving_Cell_Type = V2NewColnlmegaLabs,
                                                     Disease_Status = c("Control" = "#30E3DF", "SSc" = "#f98110"),
                                                     Disease_Subtype = c("Control" = "#30E3DF", "lcSSc" = "#FCE22A", "dcSSc" = "#F94A29"),
                                          annotation_label = c(Sending_Cell_Type = "Sending Cell",
                                                               Receiving_Cell_Type = "Receiving Cell",
                                                               Disease_Status = "Disease Status", 
                                                               Disease_Subtype = "Disease Subtype",
                                                               Patient_ID. = "Patient ID"),
                                          annotation_name_gp = gpar(fontface="bold"),
                                          annotation_name_side = "right"),
                                          show_legend = FALSE)


split_col_CtC_imm.mes <- data.frame(Receiving_Cell_Type = imm.mes$ReceivingType, 
                                    Disease_Status = imm.mes$ReceivingType)#, Disease_Status = factor(tempStC$Disease_Status, levels = c("Control", "SSc")))

CtC_ht_imm.mes <- ComplexHeatmap::Heatmap(cd14.scaled, #StC_ht_matrix.scaled, 
                                  col = colorRamp2(myBreaks, myCol),#z_score_StC,
                                  cluster_rows = FALSE,
                                  column_order = rownames(metadataCtC_imm.mes[col_order_CtC_imm.mes,]), #extract cellnames ordered by annotation ordering
                                  cluster_columns = FALSE, #TRUE
                                  cluster_column_slices = FALSE,
                                  column_split = split_col_CtC_imm.mes,#split_col_heat_StC,
                                  column_title_rot = 0,
                                  column_title_gp = gpar(fontsize = 0),
                                  top_annotation = CtC_imm.mes_annot_col,
                                  #column_labels = rownames(CtC_imm.mes_matrix.scaled), #gt_render(rownames(mmMyAnnot@meta.data), padding = unit(c(, 10, 2, 10), "pt")),
                                  show_column_dend = FALSE,
                                  show_column_names = FALSE,
                                  show_heatmap_legend = FALSE,
                                  row_names_gp = gpar(fontsize = 6.5),
                                  row_names_max_width = unit(6.5, "cm"),
                                  #row_labels = rnPOI_GSEA$labs,
                                  use_raster = FALSE)#,
#raster_device = "CairoJPEG",
#raster_by_magick = TRUE,
#raster_magick_filter = "Lanczos")

?ComplexHeatmap::Heatmap()
#Create Legends
lgd1 = Legend(col_fun = colorRamp2(myBreaks, myCol), 
              title = "Z-Score")

lgd2 = Legend(labels = names(V2NewColnlmegaLabs),
              legend_gp = gpar(fill = V2NewColnlmegaLabs),
              title = "Sending/Receiving Cell")

lgd3 = Legend(legend_gp = gpar(fill = c("#30E3DF", "#f98110")), 
              labels = c("Control", "SSc"),
              at = c("Control", "SSc"),
              title = "Disease Status")

lgd4 = Legend(labels = c("Control", "lcSSc", "dcSSc"), 
              legend_gp = gpar(fill = c("#30E3DF", "#FCE22A", "#F94A29")), 
              title = "Disease Subtype")


#pack legends
pack_CtC = packLegend(lgd1, lgd2, lgd3, lgd4, 
                      column_gap = unit(5, "mm"))

#concatenate heatmap with topannotation
ht_list_StC <- HA_top_StC %v% StC_ht

#Draw Heatmap with Legends
png(filename = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/imm.mes/Plots/CellToCell_DEG_SSc_vs_Control.png", 
    height = 8, 
    width = 20,#10 
    units = "in",
    res = 800)

draw(CtC_ht_imm.mes,
     gap = unit(0, "mm"),
     #ht_gap = unit(0, "mm"),
     adjust_annotation_extension = TRUE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = pack_CtC, 
     heatmap_legend_side = "right",
     column_title ="System to Cell All_Tissues Clustlabs", 
     column_title_gp = gpar(fontsize = 20))

dev.off()



###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################
###################################################################################################

##System to Cell
#5. Clean niches data
# let's look at how the aberrant basaloid cells are messing things up, first
system.to.cell
table(Idents(system.to.cell))
length(um)
unique(Idents(tempStC))

table(Idents(system.to.cell),system.to.cell$Patient_ID) #Daniel: sanity check ==> these L-R interactions are happening within each patient
VlnPlot(system.to.cell,
        features = 'nFeature_SystemToCell',
        group.by = 'Disease_Status',
        pt.size=0,log = T)

VlnPlot(system.to.cell,
        features = 'nFeature_SystemToCell',
        group.by = 'Patient_ID',
        pt.size=0,log = T) + NoLegend()

tempStC <- subset(system.to.cell,nFeature_SystemToCell>100) #subset to more than 100 L-R interactions per cell-cell combo? Maybe try 50 later
tempStC


VlnPlot(tempStC,
        features = 'nFeature_SystemToCell',
        group.by = 'Disease_Status',
        pt.size=0,log = T)

VlnPlot(tempStC,
        features = 'nFeature_SystemToCell',
        group.by = 'Patient_ID',
        pt.size=0,log = T)+NoLegend()

#6. Visualization
# Perform initial visualization
tempStC <- ScaleData(tempStC)
tempStC <- FindVariableFeatures(tempStC)
tempStC <- ScaleData(tempStC)
tempStC <- RunPCA(tempStC,npcs = 100)
ElbowPlot(tempStC,ndim=100) #14 PCAs good, but 20 better. Ima try 20
PCHeatmap(tempStC,balanced=T,cells=200,dims=1:9)
PCHeatmap(tempStC,balanced=T,cells=200,dims=10:18)
PCHeatmap(tempStC,balanced=T,cells=200,dims=19:27)
PCHeatmap(tempStC,balanced=T,cells=200,dims=28:36)

#save file before creation of umap
#saveRDS(tempStC, file = "tempStCb4UMAP.27.07.2023.rds")

#continue on with pipeline
tempStC <- RunUMAP(tempStC,dims = 1:14)

names(tempStC@meta.data)
p1 <- DimPlot(tempStC,group.by = 'Disease_Status',shuffle = T, raster = FALSE)
p2 <- DimPlot(tempStC,group.by = 'Patient_ID',shuffle = T, raster = FALSE)+NoLegend()
p3 <- DimPlot(tempStC,group.by = 'CellClass',shuffle = T,label = T, raster = FALSE)
p4 <- DimPlot(tempStC,group.by = 'CellClass',shuffle = T,label = T, raster = FALSE)
cowplot::plot_grid(p1,p2,p3)

#save plot
library(ggplot2)
ggsave(filename = "System-Cell PtSplit & Imputed Overview (Filtered 100).png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/StC",
       width = 11,
       height = 8.5,
       units = "in")

#save file after creation of umap
saveRDS(tempStC, file = "tempStCfinal.04.09.2023.rds")

#Find L-R interactions which are specific to specific cell types
Idents(tempStC) <- "Clustlabs"
StC.markers <- FindAllMarkers(tempStC, 
                                 only.pos = TRUE, 
                                 min.pct = 0.25, 
                                 logfc.threshold = 0.25,
                                 slot = "data")
dim(StC.markers)
StC.markers.filt <- subset(StC.markers, subset = p_val_adj < 0.05) #take only stat sig markers
StC.markers.filt
dim(StC.markers.filt)

#add matching cell class for correct heatmap order later on
ord <- data.frame(cluster = tempStC$Clustlabs, CellClass = tempStC$CellClass) %>% distinct(cluster, .keep_all = TRUE)
rownames(ord) <- NULL
ord # 28 unique clustlabs so correct # of CellClass

StC.markers.filt <- StC.markers.filt %>%
  inner_join(ord, by = "cluster")
StC.markers.filt

top10.StC.markers.filt <- StC.markers.filt %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10.StC.markers.filt$gene #only display these genes in heatmap

top2.StC.markers.filt <- StC.markers.filt %>% group_by(CellClass, cluster) %>% top_n(n = 2, wt = avg_log2FC)
top2.StC.markers.filt
top2.StC.markers.filt$gene #only display these genes in heatmap
levels(top2.StC.markers.filt$cluster)

#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# START BUILDING HEATMAP #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 
#Create dataframe with System to Cell L-R interactions
StC_ht_matrix <- data.frame(tempStC@assays$SystemToCell@data)
head(StC_ht_matrix)
data.frame(tempStC@assays$SystemToCell@data)

colnames(StC_ht_matrix) #colnames of the dense matrix
colnames(tempStC@assays$SystemToCell@data) #colnames of the sparse matrix

colnames(StC_ht_matrix) <- colnames(tempStC@assays$SystemToCell@data) #change periods in dense matrix names back to em-dashes
colnames(StC_ht_matrix) #colnames of the dense matrix

View(cell.to.cell)
View(StC_ht_matrix)

#scale the L-R expression matrix
StC_ht_matrix.scaled <- t(apply(StC_ht_matrix, 1, scale))
colnames(StC_ht_matrix.scaled)
colnames(StC_ht_matrix.scaled) <- colnames(StC_ht_matrix) #add in correct column names
View(StC_ht_matrix.scaled)
View(StC_ht_matrix)

dim(StC_ht_matrix.scaled)#2373 rows
length(top2.StC.markers.filt$gene) #56 rows
ht_genes <- unique(top2.StC.markers.filt$gene) #remove duplicates
ht_genes
top2.StC.markers.filt$gene

StC_ht_matrix.scaled.markers <- StC_ht_matrix.scaled[ht_genes,]
dim(StC_ht_matrix.scaled.markers) #that worked
unique(StC_ht_matrix.scaled.markers)
View(StC_ht_matrix.scaled.markers)

#Load in color palettes:
library(circlize)
library(viridisLite)
z_score_StC <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)

# Create a data frame with the metadata for each sample
metadataStC <- data.frame('Cell_Class' = tempStC$CellClass,
                          'Cell_Type' = tempStC$Clustlabs,
                          'Disease_Status' = tempStC$Disease_Status,
                          'Disease_Subtype' = factor(tempStC$Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc")),
                          'Tissue' = tempStC$Tissue,
                          'Patient_ID' = tempStC$Patient_ID,
                          row.names = rownames(tempStC@meta.data))
metadataStC

unique(metadataStC$Cell_Class)
#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~ PLOTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~
##########################Set order of columns
#col_order_StC <- with(metadataStC, order(`Cell Class`, fct_rev(Disease_Subtype), Disease_Activity))
metadataStC$Cell_Type <- factor(metadataStC$Cell_Type, levels = levels(top2.StC.markers.filt$cluster))
levels(metadataStC$Cell_Type)
col_order_StC <- order(metadataStC$Cell_Class, metadataStC$Cell_Type, metadataStC$Disease_Status, metadataStC$Disease_Subtype, metadataStC$Tissue)
head(col_order_StC)
# Set up the row and column annotations
library(ComplexHeatmap)
library(GetoptLong)

StC_heatmap_annot_col = HeatmapAnnotation(df = metadataStC, which = "column", 
                                      col = list(Cell_Class = c("Mesenchyme" = "#F5C63C", "Epithelium" = "#BB5098", 
                                                                "Endothelium" = "#7A5197", "Immune" = "#F47F6B", "Cycling" = "#5344A9"),
                                                 Cell_Type = V2NewColnlmegaLabs,
                                                 Disease_Status = c("Control" = "#30E3DF", "SSc" = "#f98110"),
                                                 Disease_Subtype = c("Control" = "#30E3DF", "lcSSc" = "#FCE22A", "dcSSc" = "#F94A29"),
                                                 Tissue = c("Skin" = "green", "Blood" = "red")),
                                      annotation_label = c(Cell_Class = "Cell Class",
                                                           Cell_Type = "Cell Type",
                                                           Disease_Status = "Disease Status", 
                                                           Disease_Subtype = "Disease Subtype",
                                                           Tissue = "Tissue",
                                                           Patient_ID = "Patient ID"),
                                      annotation_name_gp = gpar(fontface="bold"),
                                      annotation_name_side = "right",
                                      show_legend = FALSE)

# HA_top_StC = HeatmapAnnotation(empty = anno_empty(border = TRUE, height = unit(5, "mm")),
#                                 show_legend = FALSE)
View(tempStC@meta.data)
split_col_heat_StC <- data.frame(Cell_Class = tempStC$CellClass, Cell_Type = tempStC$Clustlabs)#, Disease_Status = factor(tempStC$Disease_Status, levels = c("Control", "SSc")))

StC_ht <- ComplexHeatmap::Heatmap(StC_ht_matrix.scaled.markers, #StC_ht_matrix.scaled, 
                                    col = colorRamp2(myBreaks, myCol),#z_score_StC,
                                    cluster_rows = FALSE,
                                    #column_order = rownames(metadataStC[col_order_StC,]), #extract cellnames ordered by annotation ordering
                                    cluster_columns = TRUE, #TRUE
                                    cluster_column_slices = FALSE,
                                    column_split = split_col_heat_StC,#split_col_heat_StC,
                                    column_title_rot = 0,
                                    column_title_gp = gpar(fontsize = 0),
                                    #column_gap = unit(c(1, 4, 1, 4, 1, 4, 1), "mm"), #for disease status
                                    #column_gap = unit(c(1, 1, 4, 1, 1, 4, 1, 1, 4, 1, 1), "mm"), #for disease subtype
                                    top_annotation = StC_heatmap_annot_col,
                                    column_labels = rownames(StC_ht_matrix.scaled), #gt_render(rownames(mmMyAnnot@meta.data), padding = unit(c(, 10, 2, 10), "pt")),
                                    show_column_dend = FALSE,
                                    show_column_names = FALSE,
                                    show_heatmap_legend = FALSE,
                                    row_names_gp = gpar(fontsize = 6.5),
                                    row_names_max_width = unit(6.5, "cm"),
                                    #row_labels = rnPOI_GSEA$labs,
                                    use_raster = TRUE)#,
                                    #raster_device = "CairoJPEG",
                                    #raster_by_magick = TRUE,
                                    #raster_magick_filter = "Lanczos")

#Create Legends
lgd1 = Legend(col_fun = colorRamp2(myBreaks, myCol), 
            title = "Z-Score")

lgd2 = Legend(legend_gp = gpar(fill = c("#30E3DF", "#f98110")), 
              labels = c("Control", "SSc"),
              at = c("Control", "SSc"),
              title = "Disease Status")

lgd3 = Legend(labels = c("Mesenchyme", "Epithelium", "Endothelium", "Immune", "Cycling"),
              legend_gp = gpar(fill = c("#F5C63C", "#BB5098", "#7A5197","#F47F6B","#5344A9")),
              title = "Cell Class")

lgd4 = Legend(labels = c("Control", "lcSSc", "dcSSc"), 
              legend_gp = gpar(fill = c("#30E3DF", "#FCE22A", "#F94A29")), 
              title = "Disease Subtype")

lgd5 = Legend(labels = names(V2NewColnlmegaLabs),
              legend_gp = gpar(fill = V2NewColnlmegaLabs),
              title = "Cell Type")

# l6 = Legend(labels = c("Skin Score ? 10", "10 < Skin Score < 20", "Skin Score ? 20"), 
#             legend_gp = gpar(fill = c("#2B3467", "#BAD7E9", "#EB455F")), 
#             title = "Disease Activity")

#pack legends
pack_StC = packLegend(lgd1, lgd2, lgd3, lgd4, lgd5, column_gap = unit(5, "mm"))

#concatenate heatmap with topannotation
ht_list_StC <- HA_top_StC %v% StC_ht

#Draw Heatmap with Legends
png(filename = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/Plots/SystemToCell_AllTissues_Imputed/SystemToCell_DEG_celltype(clustlabs).png", 
    height = 8, 
    width = 10, 
    units = "in",
    res = 800)

draw(StC_ht,
     gap = unit(0, "mm"),
     #ht_gap = unit(0, "mm"),
     adjust_annotation_extension = TRUE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = pack_StC, 
     heatmap_legend_side = "right",
     column_title ="System to Cell All_Tissues Clustlabs", 
     column_title_gp = gpar(fontsize = 20))

dev.off()

library(GetoptLong)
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

group_block_anno(1:2, "empty", gp = gpar(fill = "#FB625C"), label = "CD14+ Mo")
group_block_anno(3:4, "empty", gp = gpar(fill = "#EBE681"), label = "DC")
group_block_anno(5:6, "empty", gp = gpar(fill = "#0DC8CE"), label = "Mf")
group_block_anno(7:8, "empty", gp = gpar(fill = "#9B90F9"), label_gp = gpar(fontsize = 10), label = "CD16+ Mo")

dev.off()































###################################################################################################
###################################################################################################
###################################################################################################
###################################### Cell to System #############################################
###################################################################################################
###################################################################################################
###################################################################################################
cell.to.system <- readRDS("/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/RDS/cell.to.system.PatientSplit.27.08.2023.rds")

##Cell To System
#5. Clean niches data
# let's look at how the aberrant basaloid cells are messing things up, first
cell.to.system
table(Idents(cell.to.system))
cell.to.system$SendingType

table(Idents(cell.to.system),cell.to.system$Patient_ID) #Daniel: sanity check ==> these L-R interactions are happening within each patient
VlnPlot(cell.to.system,
        features = 'nFeature_CellToSystem',
        group.by = 'Disease_Status',
        pt.size=0,log = T)

VlnPlot(cell.to.system,
        features = 'nFeature_CellToSystem',
        group.by = 'Patient_ID',
        pt.size=0,log = T) + NoLegend()

tempCtS <- subset(cell.to.system,nFeature_CellToSystem>100) #subset to more than 100 L-R interactions per cell-cell combo? Maybe try 50 later
tempCtS


VlnPlot(tempCtS,
        features = 'nFeature_CellToSystem',
        group.by = 'Disease_Status',
        pt.size=0,log = T)

VlnPlot(tempCtS,
        features = 'nFeature_CellToSystem',
        group.by = 'Patient_ID',
        pt.size=0,log = T)+NoLegend()

#6. Visualization
# Perform initial visualization
tempCtS <- ScaleData(tempCtS)
tempCtS <- FindVariableFeatures(tempCtS)
tempCtS <- ScaleData(tempCtS)
tempCtS <- RunPCA(tempCtS,npcs = 100)
ElbowPlot(tempCtS,ndim=100) #13 PCAs good
PCHeatmap(tempCtS,balanced=T,cells=200,dims=1:9)
PCHeatmap(tempCtS,balanced=T,cells=200,dims=10:18)
PCHeatmap(tempCtS,balanced=T,cells=200,dims=19:27)
PCHeatmap(tempCtS,balanced=T,cells=200,dims=28:36)

#continue on with pipeline
tempCtS <- RunUMAP(tempCtS,dims = 1:13)

names(tempCtS@meta.data)
p1 <- DimPlot(tempCtS,group.by = 'Disease_Status',shuffle = T, raster = FALSE)
p2 <- DimPlot(tempCtS,group.by = 'Patient_ID',shuffle = T, raster = FALSE)+NoLegend()
p3 <- DimPlot(tempCtS,group.by = 'CellClass',shuffle = T,label = T, raster = FALSE)
p4 <- DimPlot(tempCtS,group.by = 'CellClass',shuffle = T,label = T, raster = FALSE)
cowplot::plot_grid(p1,p2,p3)

#interactive plot
HoverLocator(plot = p2, information = FetchData(tempCtS, vars = c("ident", "Patient_ID")))

#save plot
library(ggplot2)
ggsave(filename = "Cell-System PtSplit & Imputed Overview (Filtered 100).png",
       plot = last_plot(),
       device = "png",
       path = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/CtS",
       width = 11,
       height = 8.5,
       units = "in")

#save file after creation of umap
saveRDS(tempCtS, file = "/vast/palmer/scratch/hinchcliff/dan46/NICHES/NoCycling_PatientSplit/RDS/tempCtSfinal.09.11.2023.rds")

#Find L-R interactions which are specific to specific cell types
Idents(tempCtS) <- "Clustlabs"
CtS.markers <- FindAllMarkers(tempCtS, 
                              only.pos = TRUE, 
                              min.pct = 0.25, 
                              logfc.threshold = 0.25,
                              slot = "data")
dim(CtS.markers)
CtS.markers.filt <- subset(CtS.markers, subset = p_val_adj < 0.05) #take only stat sig markers
CtS.markers.filt
dim(CtS.markers.filt)

#add matching cell class for correct heatmap order later on
ord <- data.frame(cluster = tempCtS$Clustlabs, CellClass = tempCtS$CellClass) %>% distinct(cluster, .keep_all = TRUE)
rownames(ord) <- NULL
ord # 28 unique clustlabs so correct # of CellClass

CtS.markers.filt <- CtS.markers.filt %>%
  inner_join(ord, by = "cluster")
CtS.markers.filt

top10.CtS.markers.filt <- CtS.markers.filt %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
top10.CtS.markers.filt$gene #only display these genes in heatmap

top2.CtS.markers.filt <- CtS.markers.filt %>% group_by(CellClass, cluster) %>% top_n(n = 2, wt = avg_log2FC)
top2.CtS.markers.filt
top2.CtS.markers.filt$gene #only display these genes in heatmap
levels(top2.CtS.markers.filt$cluster)