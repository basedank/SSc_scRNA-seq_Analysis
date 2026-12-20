##############MONOMACRO DE testing between healthy and diseased

##Load in libraries
library(Seurat)
library(tibble)
library(forcats)
library(tidyverse)
library(speckle)
library(ggstance)
library(ggthemes)
library(Polychrome)
library(patchwork)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(tidyr)
library(ggnewscale)
library(purrr)
library(patchwork)
library(ggpubr)
library(scales)
library(rstatix)
library(gridExtra)
library(ComplexHeatmap)

#Load in objects
mmMyAnnot <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/mmMyAnnot.rds")


#create identical object for testzonesubtypefinal
Idents(mmMyAnnot) <- "Annots"
unique(mmMyAnnot$Annots)
testzonesubtypefinal <- subset(mmMyAnnot, idents = c("CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf"))
unique(testzonesubtypefinal$Annots)
testzonesubtypefinal$Annots <- fct_drop(testzonesubtypefinal$Annots)
unique(testzonesubtypefinal$Annots)

testzonesubtypefinal <- ScaleData(testzonesubtypefinal, features = rownames(testzonesubtypefinal))




# stop and generate quality dimplot for myeloid object and then also check the featureplot cluster-defining genes



#Plot
clust1 <- DimPlot(mmMyAnnot, group.by = "Annots", label = FALSE, raster = FALSE, repel = TRUE)
clust1

plot2 <- LabelClusters(plot = clust1, id = "Annots", color = unique(ggplot_build(clust1)$data[[1]]$colour), 
                       repel = TRUE, force = 80, force_pull = 0.5, bg.color = "black", bg.r = 0.05, #force 25
                       size = 4.5) +
  ggtitle("Myeloid Subclustering Amit") 

plot2


#Save plot
#ggplot2::ggsave(filename = "Final_Myeloid_Subclustering_AMIT_RES_0.2.png",
plot = plot2, 
device = "png", 
path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots", 
width = 1920, #1000
height = 1080, #700
dpi = 150, #150
units = "px")




#now see markers and labeling and create feature plots
mmMyAnnot.markers <- read.csv('/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro/Markers/mmMyAnnot.markers_res.0.2.csv')

top20mmMyAnnot <- mmMyAnnot.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)

top20mmMyAnnot
#write.csv(top20mmMyAnnot, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NoLung/SubClusters/newmonomacro/Markers/top20mmMyAnnot.markers_res.0.2.csv')


data.frame("Cluster" = mmMyAnnot$RNA_snn_res.0.2, "Annots" = mmMyAnnot$Annots) %>% 
  rownames_to_column("rn") %>% select(Cluster, Annots) %>% distinct(Cluster, .keep_all = TRUE) %>%
  group_by(Cluster) %>% arrange(Cluster) %>% ungroup()


fp <- FeaturePlot(mmMyAnnot, features = c("RNASE1", "SELENOP", "C1QA", "FOLR2", "MS4A4A", "SLC40A1",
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












FeaturePlot(mmMyAnnot, features = c("IFI27", "FCGR3A", "FCN1"))
DimPlot(mmMyAnnot, label = TRUE)





















#Sanity check for testzonesubtypefinal (presence/absence of NAs)
sum(is.na(testzonesubtypefinal$Disease_Status)) # 0 NA's
names(testzonesubtypefinal@meta.data)
unique(testzonesubtypefinal$Disease_Duration)

#casewhen the skinscore
testzonesubtypefinal@meta.data <- testzonesubtypefinal@meta.data %>%
  dplyr::rename("Disease_Duration" = "Duration") %>%
  mutate(Skin_Score = dplyr::case_when(
    Skin_Score <= 10   ~ "LowSS",
    Skin_Score > 10 & Skin_Score < 20 ~ "InterSS",
    Skin_Score >= 20  ~ "HighSS",),
    Skin_Score = factor(Skin_Score, levels = c("HighSS", "InterSS", "LowSS")),
    
    Autoantibody_Cat = recode(Autoantibody_Cat, 
                              "ACA" = "ACA",
                              "ACA/Urnp" = "ACA+Anti-U1RNP",
                              "ANA" = "Other ANA",
                              "Neg" = "Negative",
                              "RNAPIII" = "Anti-RNA Pol III",
                              "scl70" = "Anti-Scl-70"),
    # Reorder Autoantibodies by descending frequency
    Autoantibody_Cat = fct_infreq(Autoantibody_Cat),
    Autoantibody_Cat = fct_rev(Autoantibody_Cat), # optional: reverse to get descending order
    Disease_Duration = case_when(Disease_Duration == "?" ~ "0", 
                                 TRUE ~ Disease_Duration),
    Disease_Duration = as.numeric(Disease_Duration),
    Disease_Duration = dplyr::case_when(
      Disease_Duration == "?" ~ "NA",
      Disease_Duration <= 3 & Disease_Duration > 0 ~ "Early",
      Disease_Duration > 3 & Disease_Duration < 10 ~ "Intermediate",
      Disease_Duration >= 10  ~ "Late",),
    Disease_Duration = factor(
      Disease_Duration,
      levels = c("NA", "Early", "Intermediate", "Late")),
    Disease_Status = factor(Disease_Status, levels = c("Control", "SSc")),
    Disease_Subtype = factor(Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc"))) %>%
    dplyr::rename("Autoantibodies" = "Autoantibody_Cat")
  

unique(testzonesubtypefinal$Skin_Score)
unique(testzonesubtypefinal$Autoantibodies)
unique(testzonesubtypefinal$Disease_Duration)
unique(testzonesubtypefinal$Disease_Status)
unique(testzonesubtypefinal$Disease_Subtype)


#±#±#±#±#±#±#±#±#±#±#± CD14+ Monocyte #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Annots"
unique(testzonesubtypefinal$Annots)

#Subset testzonesubtypefinal to just CD14+ Monocyte
cd14 <- subset(testzonesubtypefinal, idents = "CD14+ Monocyte")
table(cd14$Annots)

#Set idents
Idents(cd14) <- cd14$Disease_Status

#DE Testing
cd14_DE_SSc_vs_Ctrl <- FindAllMarkers(cd14,
                                      slot = "data",
                                      test.use = "wilcox",
                                      only.pos = FALSE, #TRUE
                                      min.pct = 0.05, 
                                      logfc.threshold = .1)

cd14_DE_SSc_vs_Ctrl$ratio <- cd14_DE_SSc_vs_Ctrl$pct.1/cd14_DE_SSc_vs_Ctrl$pct.2

cd14_DE_SSc_vs_Ctrl <- cd14_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "CD14+ Mo") %>%
  arrange(desc(avg_log2FC))

cd14_DE_SSc_vs_Ctrl <- subset(cd14_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(cd14_DE_SSc_vs_Ctrl)
cd14_DE_SSc_vs_Ctrl
#write.csv(cd14_DE_SSc_vs_Ctrl, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/MyeloidDEGs_Status/NoShitGenes/CD14_Mo.csv")


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#




#±#±#±#±#±#±#±#±#±#±#± DC #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Annots"
unique(testzonesubtypefinal$Annots)

#Subset testzonesubtypefinal to just DC
DC <- subset(testzonesubtypefinal, idents = "DC")
table(DC$Annots)

#Set idents
Idents(DC) <- DC$Disease_Status

#DE Testing
DC_DE_SSc_vs_Ctrl <- FindAllMarkers(DC,
                                    slot = "data",
                                    test.use = "wilcox",
                                    only.pos = FALSE, #TRUE
                                    min.pct = 0.05, 
                                    logfc.threshold = .1)

DC_DE_SSc_vs_Ctrl$ratio <- DC_DE_SSc_vs_Ctrl$pct.1/DC_DE_SSc_vs_Ctrl$pct.2

DC_DE_SSc_vs_Ctrl <- DC_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "DC") %>%
  arrange(desc(avg_log2FC))

DC_DE_SSc_vs_Ctrl <- subset(DC_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(DC_DE_SSc_vs_Ctrl)
DC_DE_SSc_vs_Ctrl
#write.csv(DC_DE_SSc_vs_Ctrl, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/MyeloidDEGs_Status/NoShitGenes/DC.csv")

#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#



#±#±#±#±#±#±#±#±#±#±#± Mf #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Annots"
unique(testzonesubtypefinal$Annots)

#Subset testzonesubtypefinal to just Mf
Mf <- subset(testzonesubtypefinal, idents = "Mf")
table(Mf$Annots)

#Set idents
Idents(Mf) <- Mf$Disease_Status
#VlnPlot(Mf, features = "SPP1", group.by = "Disease_Status")

#DE Testing
Mf_DE_SSc_vs_Ctrl <- FindAllMarkers(Mf,
                                    slot = "data",
                                    test.use = "wilcox",
                                    only.pos = FALSE, #TRUE
                                    min.pct = 0.05, 
                                    logfc.threshold = .1)

Mf_DE_SSc_vs_Ctrl$ratio <- Mf_DE_SSc_vs_Ctrl$pct.1/Mf_DE_SSc_vs_Ctrl$pct.2

Mf_DE_SSc_vs_Ctrl <- Mf_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "Mf") %>%
  arrange(desc(avg_log2FC))

Mf_DE_SSc_vs_Ctrl <- subset(Mf_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(Mf_DE_SSc_vs_Ctrl)
Mf_DE_SSc_vs_Ctrl
#write.csv(Mf_DE_SSc_vs_Ctrl, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/MyeloidDEGs_Status/NoShitGenes/Mf.csv")


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#







#±#±#±#±#±#±#±#±#±#±#± CD16+ Monocyte #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(testzonesubtypefinal) <- "Annots"
unique(testzonesubtypefinal$Annots)

#Subset testzonesubtypefinal to just Naive B
cd16 <- subset(testzonesubtypefinal, idents = "CD16+ Monocyte")
table(cd16$Annots)

#Set idents
Idents(cd16) <- cd16$Disease_Status

#DE Testing
cd16_DE_SSc_vs_Ctrl <- FindAllMarkers(cd16,
                                      slot = "data",
                                      test.use = "wilcox",
                                      only.pos = FALSE, #TRUE
                                      min.pct = 0.05, 
                                      logfc.threshold = .1)

cd16_DE_SSc_vs_Ctrl$ratio <- cd16_DE_SSc_vs_Ctrl$pct.1/cd16_DE_SSc_vs_Ctrl$pct.2

cd16_DE_SSc_vs_Ctrl <- cd16_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "CD16+ Mo") %>%
  arrange(desc(avg_log2FC))

cd16_DE_SSc_vs_Ctrl <- subset(cd16_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(cd16_DE_SSc_vs_Ctrl)
cd16_DE_SSc_vs_Ctrl
#write.csv(cd16_DE_SSc_vs_Ctrl, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/MyeloidDEGs_Status/NoShitGenes/CD16_Mo.csv")

#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#








# # #±#±#±#±#±#±#±#±#±#±#± DC_XCR1 #±#±#±#±#±#±#±#±#±#±#±#±#±#
#  Idents(mmMyAnnot) <- "Annots"
#  unique(mmMyAnnot$Annots)
#  
#  #Subset mmMyAnnot to just DC_XCR1
#  DC_XCR1 <- subset(mmMyAnnot, idents = "DC_XCR1")
#  table(DC_XCR1$Annots)
#  
#  #Set idents
#  Idents(DC_XCR1) <- DC_XCR1$Disease_Status
#  
#  #DE Testing
#  DC_XCR1_DE_SSc_vs_Ctrl <- FindAllMarkers(DC_XCR1,
#                                          slot = "data",
#                                          test.use = "wilcox",
#                                          only.pos = TRUE,
#                                          min.pct = 0.05, 
#                                          logfc.threshold = .1)
#  
#  DC_XCR1_DE_SSc_vs_Ctrl$ratio <- DC_XCR1_DE_SSc_vs_Ctrl$pct.1/DC_XCR1_DE_SSc_vs_Ctrl$pct.2
#  DC_XCR1_DE_SSc_vs_Ctrl <- subset(DC_XCR1_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
#    mutate(CellType = "DC_XCR1") %>%
#    arrange(desc(avg_log2FC))
#  
#  View(DC_XCR1_DE_SSc_vs_Ctrl)
# 
# 
# #±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#
# 
# 
# 
# 
# 
# 
# 
# 
# # #±#±#±#±#±#±#±#±#±#±#± Mf_TREM2 #±#±#±#±#±#±#±#±#±#±#±#±#±#
#   Idents(mmMyAnnot) <- "Annots"
#   unique(mmMyAnnot$Annots)
#   
#   #Subset testzonesubtypefinal to just Mf_TREM2
#   Mf_TREM2 <- subset(mmMyAnnot, idents = "Mf_TREM2")
#   table(Mf_TREM2$Annots)
#   
#   #Set idents
#   Idents(Mf_TREM2) <- Mf_TREM2$Disease_Status
#   
#   #DE Testing
#   Mf_TREM2_DE_SSc_vs_Ctrl <- FindAllMarkers(Mf_TREM2,
#                                           slot = "data",
#                                           test.use = "wilcox",
#                                           only.pos = TRUE,
#                                           min.pct = 0.05, 
#                                           logfc.threshold = .1)
#   
#   Mf_TREM2_DE_SSc_vs_Ctrl$ratio <- Mf_TREM2_DE_SSc_vs_Ctrl$pct.1/Mf_TREM2_DE_SSc_vs_Ctrl$pct.2
#   Mf_TREM2_DE_SSc_vs_Ctrl <- subset(Mf_TREM2_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
#     mutate(CellType = "Mf_TREM2") %>%
#     arrange(desc(avg_log2FC))
#  
#  View(Mf_TREM2_DE_SSc_vs_Ctrl)
# 
# ##NO DEGs
# 
# #±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#
# 
# 
# 
# 
# 
# 
# 
# 
# #±#±#±#±#±#±#±#±#±#±#± FB-like #±#±#±#±#±#±#±#±#±#±#±#±#±#
#  Idents(mmMyAnnot) <- "Annots"
#  unique(mmMyAnnot$Annots)
#  
#  #Subset mmMyAnnot to just FB-like
#  FBlk <- subset(mmMyAnnot, idents = "FB-like")
#  table(FBlk$Annots)
#  
#  #Set idents
#  Idents(FBlk) <- FBlk$Disease_Status
#  
#  #DE Testing
#  FBlk_DE_SSc_vs_Ctrl <- FindAllMarkers(FBlk,
#                                          slot = "data",
#                                          test.use = "wilcox",
#                                          only.pos = TRUE,
#                                          min.pct = 0.05, 
#                                          logfc.threshold = .1)
#  
#  FBlk_DE_SSc_vs_Ctrl$ratio <- FBlk_DE_SSc_vs_Ctrl$pct.1/FBlk_DE_SSc_vs_Ctrl$pct.2
#  FBlk_DE_SSc_vs_Ctrl <- subset(FBlk_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
#    mutate(CellType = "FB-like") %>%
#    arrange(desc(avg_log2FC))
# 
# View(FBlk_DE_SSc_vs_Ctrl)
# 
# #±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#
# 
# 
# 
# 
# #±#±#±#±#±#±#±#±#±#±#± LC #±#±#±#±#±#±#±#±#±#±#±#±#±#
#  Idents(mmMyAnnot) <- "Annots"
#  unique(mmMyAnnot$Annots)
#  
#  #Subset mmMyAnnot to just LC
#  LC <- subset(mmMyAnnot, idents = "LC")
#  table(LC$Annots)
#  
#  #Set idents
#  Idents(LC) <- LC$Disease_Status
#   
#  #DE Testing
#  LC_DE_SSc_vs_Ctrl <- FindAllMarkers(LC,
#                                          slot = "data",
#                                          test.use = "wilcox",
#                                          only.pos = TRUE,
#                                          min.pct = 0.05, 
#                                          logfc.threshold = .1)
#  
#  LC_DE_SSc_vs_Ctrl$ratio <- LC_DE_SSc_vs_Ctrl$pct.1/LC_DE_SSc_vs_Ctrl$pct.2
#  LC_DE_SSc_vs_Ctrl <- subset(LC_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
#    mutate(CellType = "LC") %>%
#    arrange(desc(avg_log2FC))
#  
# View(LC_DE_SSc_vs_Ctrl)


#no DEGs


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#


#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#Volcano Plot = one sided
head(cd14_DE_SSc_vs_Ctrl)
head(DC_DE_SSc_vs_Ctrl)
head(Mf_DE_SSc_vs_Ctrl)
head(cd16_DE_SSc_vs_Ctrl)

MMDEGsVolPlot_Ctrl_vs_SSc <- cd14_DE_SSc_vs_Ctrl %>%
  bind_rows(DC_DE_SSc_vs_Ctrl, Mf_DE_SSc_vs_Ctrl, cd16_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Subtype = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Subtype, ratio, CellType) %>%
  remove_rownames() %>%
  filter(Subtype %in% "SSc")
head(MMDEGsVolPlot_Ctrl_vs_SSc)
dim(MMDEGsVolPlot_Ctrl_vs_SSc)
View(MMDEGsVolPlot_Ctrl_vs_SSc)


MMDEGsVolPlot_Ctrl_vs_SSc <- MMDEGsVolPlot_Ctrl_vs_SSc[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",MMDEGsVolPlot_Ctrl_vs_SSc$gene),]
length(grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",MMDEGsVolPlot_Ctrl_vs_SSc$gene))

library(EnhancedVolcano)
ColMMDEGs_volplot <- c("CD14+ Mo" = "#Baa9c9", "DC" = "#3c7942", "Mf" = "#e2b7b3", "CD16+ Mo" = "#3dbbc7")

png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/AMIT_MM_DEG_VolPlot.png", 
    height = 3.9, 
    width = 8.27, 
    units = "in",
    res = 300)

amitvolplot <- EnhancedVolcano(MMDEGsVolPlot_Ctrl_vs_SSc,
                               title = NULL, subtitle = NULL, 
                               drawConnectors = TRUE,
                               x = "avg_log2FC", 
                               y = "p_val_adj", 
                               lab = MMDEGsVolPlot_Ctrl_vs_SSc$gene,
                               labSize = 3, 
                               FCcutoff = 0.5, 
                               pCutoff = 0.05,
                               xlim = c(-1.5, 1.5),
                               colCustom = ColMMDEGs_volplot[MMDEGsVolPlot_Ctrl_vs_SSc$CellType],
                               colAlpha = 0.9,
                               caption = NULL) +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.margin = margin(0.25, 0.25, 0, 1, "cm"),  # Add more space (top=1cm, right=2cm, bottom=1cm, left=1cm)
    axis.title.x = element_text(size = 8),  # Smaller x-axis label size
    axis.title.y = element_text(size = 8),  # Smaller y-axis label size
    axis.text.x = element_text(size = 6),   # Smaller x-axis tick labels
    axis.text.y = element_text(size = 6),   # Smaller y-axis tick labels
    legend.position = "right",  # Keep legend on the right
    legend.direction = "vertical",  # Arrange legend vertically
    legend.box = "vertical",  # Arrange legend vertically
    legend.spacing.y = unit(0.5, "cm"),  # Adjust vertical spacing of legend
    legend.text = element_text(size = 6),  # Smaller legend text size
    legend.margin = margin(t = 0, r = 0, b = 0, l = 0),  # Minimize space around the legend
    legend.spacing.x = unit(0.2, "cm")  # Slightly increase space between the plot and legend
  )

amitvolplot

library(cowplot)
# Combine the volcano plot and caption
final_plot <- ggdraw(amitvolplot) +
  draw_label(
    "Total = 1682 variables", 
    x = 0.95, y = 0.025,  # Adjust x and y to position caption at bottom-right
    hjust = 1, vjust = 0,  # Align caption to the bottom-right
    size = 6  # Match text size to axis label size
  )

# Display the final plot
final_plot


ggsave(
  filename = "testFINAL_AmitVolPlot.pdf",
  plot = final_plot,
  dpi = 300,
  device = "pdf",
  path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/",
  width = 8.27,   # Individual plot width
  height = 3.9, # Individual plot height
  units = "in"
)
s#------------------------------------------------------------------------------------#




#----------------------------Combine all dataframes into one df------------------------#
MMDegs <- cd14_DE_SSc_vs_Ctrl %>%
  bind_rows(DC_DE_SSc_vs_Ctrl, Mf_DE_SSc_vs_Ctrl, cd16_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  dplyr::select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames() %>%
  group_by(CellType, Disease_Status) %>%
  arrange(avg_log2FC, .by_group = TRUE) %>%
  ungroup()
head(MMDegs)
View(MMDegs)
dim(MMDegs)


#saveRDS(MMDegs, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/MMDegs26.11.2023.rds")
#MMDegs <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/MMDegs26.11.2023.rds")

dim(MMDegs)
dim(tMMDegs)

length(grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3", MMDegs$gene))
MMDegs[grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3", MMDegs$gene),]

#clean it
MMDegsfilt1 <- MMDegs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3", MMDegs$gene),] %>%
  tibble() %>%
  filter(p_val_adj < 0.05) %>%
  filter(avg_log2FC > 0.5) %>%
  group_by(CellType, Disease_Status) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  ungroup() #%>%
# group_by(CellType) %>%
# #top_n(20, avg_log2FC) %>%
# ungroup()
MMDegsfilt1
View(MMDegsfilt1)
dim(MMDegsfilt1)
#saveRDS(MMDegsfilt1, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/MMDegsFILTERED26.11.2023.rds")
#MMDegsfilt1 <- readRDS(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/MMDegsFILTERED26.11.2023.rds")
#saveRDS(MMDegsfilt1, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/MMDegsFILTERED26.11.2023.rds")


#MMDegsfilt1 <- readRDS(file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/MMDegsFILTERED26.11.2023.rds")
#write.csv(MMDegsfilt1, file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/AMIT/Tables/AMIT_MMDegsfiltered.csv")
MMDegsfilt1 <- readRDS(file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/MMDegsFILTERED21.08.2026.rds")
View(MMDegsfilt1)


MMDegsCountSummary <- MMDegs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3", MMDegs$gene),] %>%
  filter(p_val_adj < 0.05) %>%
  filter(avg_log2FC > 0.5) %>%
  group_by(CellType) %>%
  summarize(count = n())
MMDegsCountSummary






#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# START BUILDING HEATMAP #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 
#Load in color palettes:
library(circlize)
library(viridisLite)
z_score_MMDEG <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)

GSEAzscore <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
pozscore <- colorRamp2(c(-4, -2, 0, 2, 4), viridis(5)[c(1, 2, 3, 4, 5)])
ColMMDEGs <- c("CD14+ Monocyte" = "#FB625C", "DC" = "#FEB57C", "Mf" = "#EBE681", 
               "CD16+ Monocyte" = "#38D3A1", "DC_XCR1" = "#0DC8CE",
               "Mf_TREM2" = "#5AABF2", "FB-like" = "#9B90F9", "LC" = "#C57DE5")


#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
MMmarkp <- MMDegsfilt1 %>% #MMDegs
  distinct(gene, .keep_all = TRUE) %>%
  mutate(CellType = factor(CellType, levels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo"))) %>% #set factor Celltype so rowsplit done correctly
  arrange(CellType)
View(MMmarkp)
dim(MMmarkp)
head(MMmarkp)

unique(MMmarkp$CellType) # ok so it is in order, good

# Create matrix for ComplexHeatMap input
testzonesubtypefinal <- ScaleData(testzonesubtypefinal, features = rownames(testzonesubtypefinal))

MMmat <- testzonesubtypefinal@assays$RNA@scale.data[MMmarkp$gene,] #subset scale.data on sig monomacro SSC_vs_Control DEGS #was MMDegsfilt1$gene

# Create a data frame with the metadata for each sample
metadataDE_mm = data.frame('Disease_Status' = testzonesubtypefinal$Disease_Status,
                           'Disease_Subtype' = factor(testzonesubtypefinal$Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc")),
                           #'Disease_Activity' = testzonesubtypefinal$Skin_Score,
                           'Disease_Duration' = testzonesubtypefinal$Disease_Duration,
                           'Auto_Antibody' = testzonesubtypefinal$Autoantibodies,
                           'Patient_ID' = testzonesubtypefinal$Patient_ID,
                           row.names = colnames(MMmat))

##filter out clusters of interest
#metadataDE_mm_interest <- metadataDE_mm %>% filter(Clusters %in% c("CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf"))
#unique(metadataDE_mm_interest$Clusters)

#Order the column annotations based per cluster then per disease status
########## col_order <- order(metadata$Clusters, metadata$Disease_Status, metadata$Disease_Subtype)
#col_orderDE_mm <- with(metadataDE_mm, order(Clusters, fct_rev(Disease_Subtype), Disease_Activity))#, Disease_Duration))

# Set up the row and column annotations
ha_col_mm = HeatmapAnnotation(df = metadataDE_mm, which = "column", 
                              col = list(Disease_Status = c("Control" = "#30E3DF", "SSc" = "#f98110"),
                                         Disease_Subtype = c("Control" = "#30E3DF", "lcSSc" = "#FCE22A", "dcSSc" = "#F94A29"),
                                         Disease_Duration = c("NA" = "#001B79", "Early" = "#1640D6", "Intermediate" = "#ED5AB3", "Late" = "#FF90C2"),
                                         Auto_Antibody = c("Negative" = "#423f3f", "Other ANA" = "#F16745", "ACA" = "#FFC65D", "ACA+Anti-U1RNP" = "#7BC8A4", "Anti-Scl-70" = "#4CC3D9", "Anti-RNA Pol III" = "#93648D")
                                         #Disease_Activity = c("LowSS" = "#2B3467", "InterSS" = "#BAD7E9", "HighSS" = "#EB455F")
                              ),
                              annotation_label = c(Disease_Status = "Group", 
                                                   Disease_Subtype = "SubG",
                                                   Disease_Duration = "DDur",
                                                   Auto_Antibody = "AA",
                                                   #Disease_Activity = "Disease Activity",
                                                   Patient_ID = "PtID"),
                              annotation_name_gp = gpar(fontface="bold", fontsize = 9),
                              show_legend = FALSE)

HA_top = HeatmapAnnotation(empty = anno_empty(border = FALSE, height = unit(5, "mm")),
                           show_legend = FALSE)
#genes_to_show <- rownames(MMmat)[c(1:7, 9, 12, 16, 18, 19, 21, 22, 60, 61, 67, 70:79, 90, 91, 92, 93)]

# haright = rowAnnotation(foo = anno_mark(at = which(rownames(MMmat) %in% genes_to_show),
#                                    labels = rownames(MMmat)[rownames(MMmat)%in%genes_to_show]),
#                         simple_anno_size = unit(1, "mm"))


split_col_heatmm_degs <- data.frame(Clusters = testzonesubtypefinal$Annots, Group = factor(testzonesubtypefinal$Disease_Status, levels = c("Control", "SSc")))


#Make heatmap
heatmm <- ComplexHeatmap::Heatmap(MMmat, 
                                  col = colorRamp2(myBreaks, myCol),
                                  cluster_rows = TRUE,
                                  cluster_row_slices = FALSE,
                                  row_order = rownames(MMmat),
                                  #column_order = rownames(metadataDE_mm[col_orderDE_mm,]), #extract cellnames ordered by annotation ordering
                                  cluster_columns = TRUE,
                                  cluster_column_slices = FALSE,
                                  column_split = split_col_heatmm_degs,
                                  row_split = MMmarkp$CellType,
                                  row_gap = unit(c(2,2,2), "mm"),
                                  top_annotation = ha_col_mm,
                                  column_labels = colnames(MMmat),
                                  column_title_gp = gpar(fontsize = 0),
                                  column_title_rot = 45,
                                  column_gap = unit(c(1, 4, 1, 4, 1, 4, 1), "mm"),
                                  #column_title = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo", "DC_nXCR1", "Mf_TREM2", "FB-like", "LC"),
                                  show_column_dend = FALSE,
                                  show_row_dend = FALSE,
                                  show_column_names = FALSE,
                                  row_title = c("CD14+ Monocyte", "Dendritic Cell", "Macrophage", "CD16+\nMo"),
                                  row_title_gp = gpar(fontsize = 8),
                                  show_row_names = TRUE,
                                  show_heatmap_legend = FALSE,
                                  #right_annotation = haright,
                                  row_names_gp = gpar(fontsize = 5),
                                  use_raster = FALSE)#,
# raster_device = "CairoJPEG",
# raster_by_magick = TRUE,
# raster_magick_filter = "Lanczos")
#Create Legends
mmlgd1 = Legend(col_fun = colorRamp2(myBreaks, myCol), 
                title = "Z-Score")

mmlgd2 = Legend(legend_gp = gpar(fill = c("#30E3DF", "#f98110")), 
                labels = c("Control", "SSc"),
                at = c("Control", "SSc"),
                title = "Disease Status")

mmlgd4 = Legend(labels = c("Control", "lcSSc", "dcSSc"), 
                legend_gp = gpar(fill = c("#30E3DF", "#FCE22A", "#F94A29")), 
                title = "Disease Subtype")

mmlgd6 = Legend(labels = c("Skin Score ≤ 10", "10 < Skin Score < 20", "Skin Score ≥ 20"), 
                legend_gp = gpar(fill = c("#2B3467", "#BAD7E9", "#EB455F")), 
                title = "Disease Activity")

mmlgd7 = Legend(labels = c("Negative", "Other ANA", "ACA", "ACA+Anti-U1RNP", "Anti-Scl-70", "Anti-RNA Pol III"),
                legend_gp = gpar(fill = c("#423f3f", "#F16745", "#FFC65D", "#7BC8A4", "#4CC3D9", "#93648D")),
                title = "Auto-Antibody")

mmlgd8 = Legend(labels = c("NA", "Early", "Intermediate", "Late"),
                legend_gp = gpar(fill = c("#001B79", "#1640D6", "#ED5AB3", "#FF90C2")),
                title = "Disease_Duration")

#pack legends
mm_pd = packLegend(mmlgd1, mmlgd2, mmlgd4, mmlgd7, mmlgd8, 
                   column_gap = unit(5, "mm"), 
                   max_height	 = unit(30, "mm"), 
                   max_width = unit(10, "mm"),
                   direction = "horizontal")

#concatenate heatmap with topannotation
ht_list_mm <- HA_top %v% heatmm



#Draw Heatmap with Legends
#Draw Heatmap with Legends
pdf(
  file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/08_09_2026_PUBLISH_MMDEGS_Heatmap.pdf",
  width = 7.27,  # Reduced width
  height = 5.845  # Half of A4 height
)
png(filename = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/08_09_2026_PUBLISH_MMDEGS_Heatmap.png", 
    height = 7.5, 
    width = 11, 
    units = "in",
    res = 800)

draw(ht_list_mm,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(4, 2, 3, 40), "mm"), 
     heatmap_legend_list = mm_pd,
     heatmap_legend_side = "right")
#column_title ="Myeloid DEGs SSc vs Controls", 
#column_title_gp = gpar(fontsize = 20))
draw(ht_list_mm,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(4, 2, 3, 4), "mm"))

group_block_anno(1:2, "empty", gp = gpar(fill = "#Baa9c9"), label = "CD14+ Mo")
group_block_anno(3:4, "empty", gp = gpar(fill = "#3c7942"), label = "DC")
group_block_anno(5:6, "empty", gp = gpar(fill = "#e2b7b3"), label = "Mf")
group_block_anno(7:8, "empty", gp = gpar(fill = "#3dbbc7"), label = "CD16+ Mo")

dev.off()



library(GetoptLong)  # for the function qq()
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



########### JUST GENERATE LEGEND

library(ComplexHeatmap)
library(grid)

pdf(
  "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/08_09_2026_mm_heatmap_legend_only.pdf",
  width = 3,
  height = 5
)

grid.newpage()

draw(
  mm_pd,
  x = unit(0.5, "npc"),
  y = unit(0.5, "npc"),
  just = c("center", "center")
)

dev.off()











































######## DEG MARKERS 8th March 2026 --> verify M2-mf cluster markers for staining antibody selection
##### DEG Markers
mmMyAnnot <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/mmMyAnnot.rds")
Idents(mmMyAnnot) <- "Annots"
unique(mmMyAnnot$Annots)
Idents(mmMyAnnot) #good so we're on the Annots ident
# Sanity check
table(mmMyAnnot$Disease_Status)

newname_mmMyAnnot.markers <- FindAllMarkers(mmMyAnnot, 
                                            only.pos = TRUE, 
                                            min.pct = 0.25, 
                                            logfc.threshold = 0.25,
                                            slot = "data")
newname_mmMyAnnot.markers$ratio <- newname_mmMyAnnot.markers$pct.1/newname_mmMyAnnot.markers$pct.2

View(newname_mmMyAnnot.markers)
unique(newname_mmMyAnnot.markers$cluster)
DimPlot(mmMyAnnot)

Mf_top10clustermarkers <- newname_mmMyAnnot.markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "Mf")
Mf_top20clustermarkers <- newname_mmMyAnnot.markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "Mf")
Mf_clustermarkers <- newname_mmMyAnnot.markers %>% group_by(cluster) %>% arrange(desc(avg_log2FC)) %>% filter(cluster %in% "Mf")

#test the cluster markers
View(Mf_top10clustermarkers)
View(Mf_top20clustermarkers)
View(Mf_clustermarkers)

#save them
#write.csv(Mf_top10clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT/Mf_top10clustermarkers_res0.2.csv')
#write.csv(Mf_top20clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT/Mf_top20clustermarkers_res0.2.csv')
#write.csv(Mf_clustermarkers, '/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT/Mf_clustermarkers_res0.2.csv')


FeaturePlot(mmMyAnnot, features = c("MSR1", "MRC1", "CD209", # literature M2 markers
                                    "LGMN", "CD163", "FOLR2", "LILRB5", "IFI27", "IFITM3", "CD86", "CD68", "SPP1")) # Non-classical Mo




unique(mmMyAnnot$Annots)
Idents(mmMyAnnot) <- "Annots"
Mf <- subset(mmMyAnnot, idents = c("Mf")) #subset Mf cell
# Subset to SSc cells only — adjust the column name and label to match yours
Mf <- subset(Mf, subset = Disease_Status == "SSc")

# Sanity check
table(Mf$Disease_Status)


#1.- Spearman correlation --> find correlated marker genes to IFI27
expr_matrix <- GetAssayData(Mf, slot = "data")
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





expr_matrix <- GetAssayData(Mf, slot = "data")  # log-normalized

ifi27_expr <- expr_matrix["IFI27", ]

correlations <- apply(expr_matrix, 1, function(gene_expr) {
  cor(ifi27_expr, gene_expr, method = "spearman")
})

sort(correlations, decreasing = TRUE) |> head(50)






#2. IFI27-high vs IFI27-low DEG within the cluster
ifi27_counts <- as.numeric(GetAssayData(Mf, slot = "data")["IFI27", ])
Mf$IFI27_group <- ifelse(ifi27_counts > 0, "IFI27_pos", "IFI27_neg")

# Step 2: run FindMarkers
Idents(Mf) <- "IFI27_group"
ifi27_markers <- FindMarkers(
  Mf,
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
isg_genes[[1]] <- isg_genes[[1]][isg_genes[[1]] %in% rownames(Mf)]

Mf <- AddModuleScore(Mf,
                     features = isg_genes,
                     name = "ISG_score"
)
# Note: Seurat appends "1" → stored as Mf$ISG_score1

# Visualization option A: UMAP colored by ISG score
FeaturePlot(Mf, features = "ISG_score1", 
            cols = c("lightgrey", "firebrick")) +
  labs(title = "ISG module score on Mf cells")

# Visualization option B: correlate ISG score with all genes
isg_score <- Mf$ISG_score1
expr_matrix <- GetAssayData(Mf, slot = "data")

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
head(Mf_clustermarkers)
candidate_markers <- unique(Mf_clustermarkers$gene) %>% head(60)

expr <- GetAssayData(Mf, slot = "data")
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

ggsave("AMIT_M2MF_CoExpression.png",
       width = 14,      # wider for the x-axis labels
       height = 20,     # much taller to space out the y-axis genes
       dpi = 300,
       units = "in",
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT")





###########################################################################################


unique(mmMyAnnot$Annots)
Idents(mmMyAnnot) <- "Annots"
unique(mmMyAnnot$Annots)
Mf <- subset(mmMyAnnot, idents = c("Mf")) #subset Mf cell


# Get the log-normalized expression matrix for your Mf object
expr <- GetAssayData(Mf, slot = "data")  # log-normalized counts

candidates <- c("CD68", "MS4A4A", "IFI27", "LGMN", 
                "RNASE1", "C1QA", "CD163", "MRC1", 
                "FOLR2", "SELENOP", "DAB2", "F13A1")

# Filter to candidates present in the object
candidates <- candidates[candidates %in% rownames(expr)]

# Compute mean expression per gene, split by condition
library(dplyr)

meta <- Mf@meta.data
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
write.csv(results, "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT/M2_Mf_mean_expression_by_condition.csv", row.names = FALSE)


# visualize

library(ggplot2)

results %>%
  ggplot(aes(x = reorder(gene, mean_expr), y = mean_expr, fill = condition)) +
  geom_col(position = "dodge") +
  coord_flip() +
  scale_fill_manual(values = c("Control" = "steelblue", "SSc" = "firebrick")) +
  labs(title = "AMIT - Candidate Marker Mean-normalized expression in M2_Mf cluster",
       x = NULL, y = "Mean log-normalized expression",
       fill = "Condition") +
  theme_classic()

ggsave("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/AMIT/M2_Mf_mean_expression_barplot.pdf", width = 10, height = 6, dpi = 300)














































##################### GRAVEYARD ###############################
rownames(metadataDE_mm[col_orderDE_mm,])
DE_mm_df <- metadataDE_mm[col_orderDE_mm,] %>%
  mutate(Group =
           case_when(Clusters == "CD14+ Monocyte" & Disease_Subtype == "dcSSc" ~ "g1", 
                     Clusters == "CD14+ Monocyte" & Disease_Subtype == "lcSSc" ~ "g2",
                     Clusters == "CD14+ Monocyte" & Disease_Subtype == "Control" ~ "g3",
                     
                     Clusters == "DC" & Disease_Subtype == "dcSSc" ~ "g4", 
                     Clusters == "DC" & Disease_Subtype == "lcSSc" ~ "g5",
                     Clusters == "DC" & Disease_Subtype == "Control" ~ "g6",
                     
                     Clusters == "Mf" & Disease_Subtype == "dcSSc" ~ "g7", 
                     Clusters == "Mf" & Disease_Subtype == "lcSSc" ~ "g8",
                     Clusters == "Mf" & Disease_Subtype == "Control" ~ "g9",
                     
                     Clusters == "CD16+ Monocyte" & Disease_Subtype == "dcSSc" ~ "g10", 
                     Clusters == "CD16+ Monocyte" & Disease_Subtype == "lcSSc" ~ "g11",
                     Clusters == "CD16+ Monocyte" & Disease_Subtype == "Control" ~ "g12",
                     
                     Clusters == "DC_XCR1" & Disease_Subtype == "dcSSc" ~ "g13", 
                     Clusters == "DC_XCR1" & Disease_Subtype == "lcSSc" ~ "g14",
                     Clusters == "DC_XCR1" & Disease_Subtype == "Control" ~ "g15",
                     
                     Clusters == "Mf_TREM2" & Disease_Subtype == "dcSSc" ~ "g16", 
                     Clusters == "Mf_TREM2" & Disease_Subtype == "lcSSc" ~ "g17",
                     Clusters == "Mf_TREM2" & Disease_Subtype == "Control" ~ "g18",
                     
                     Clusters == "FB-like" & Disease_Subtype == "dcSSc" ~ "g19", 
                     Clusters == "FB-like" & Disease_Subtype == "lcSSc" ~ "g20",
                     Clusters == "FB-like" & Disease_Subtype == "Control" ~ "g21",
                     
                     Clusters == "LC" & Disease_Subtype == "dcSSc" ~ "g22", 
                     Clusters == "LC" & Disease_Subtype == "lcSSc" ~ "g23",
                     Clusters == "LC" & Disease_Subtype == "Control" ~ "g24"),
         Group = factor(Group, levels = unique(DE_mm_df$Group)))

MMmat[,rownames(DE_mm_df)[grep("g1", DE_mm_df$Group)]] #take cells that are in gX from the matrix


#grep("g1", DE_mm_df$Group)


subgroup = sample(c("a", "b"), 10, replace = TRUE)

g1 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g1", DE_mm_df$Group)]])))
od1 = g1$order
cellod1 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g1", DE_mm_df$Group)]])[od1]
length(unique(cellod1))


g2 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g2", DE_mm_df$Group)]])))
od2 = g2$order
cellod2 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g2", DE_mm_df$Group)]])[od2]



g3 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g3", DE_mm_df$Group)]])))
od3 = g3$order
cellod3 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g3", DE_mm_df$Group)]])[od3]



g4 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g4", DE_mm_df$Group)]])))
od4 = g4$order
cellod4 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g4", DE_mm_df$Group)]])[od4]



g5 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g5", DE_mm_df$Group)]])))
od5 = g5$order
cellod5 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g5", DE_mm_df$Group)]])[od5]



g6 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g6", DE_mm_df$Group)]])))
od6 = g6$order
cellod6 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g6", DE_mm_df$Group)]])[od6]



g7 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g7", DE_mm_df$Group)]])))
od7 = g7$order
cellod7 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g7", DE_mm_df$Group)]])[od7]



g8 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g8", DE_mm_df$Group)]])))
od8 = g8$order
cellod8 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g8", DE_mm_df$Group)]])[od8]



g9 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g9", DE_mm_df$Group)]])))
od9 = g9$order
cellod9 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g9", DE_mm_df$Group)]])[od9]



g10 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g10", DE_mm_df$Group)]])))
od10 = g10$order
cellod10 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g10", DE_mm_df$Group)]])[od10]



g11 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g11", DE_mm_df$Group)]])))
od11 = g11$order
cellod11 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g11", DE_mm_df$Group)]])[od11]



g12 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g12", DE_mm_df$Group)]])))
od12 = g12$order
cellod12 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g12", DE_mm_df$Group)]])[od12]



g13 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g13", DE_mm_df$Group)]])))
od13 = g13$order
cellod13 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g13", DE_mm_df$Group)]])[od13]



g14 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g14", DE_mm_df$Group)]])))
od14 = g14$order
cellod14 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g14", DE_mm_df$Group)]])[od14]



g15 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g15", DE_mm_df$Group)]])))
od15 = g15$order
cellod15 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g15", DE_mm_df$Group)]])[od15]



g16 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g16", DE_mm_df$Group)]])))
od16 = g16$order
cellod16 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g16", DE_mm_df$Group)]])[od16]



g17 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g17", DE_mm_df$Group)]])))
od17 = g17$order
cellod17 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g17", DE_mm_df$Group)]])[od17]



g18 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g18", DE_mm_df$Group)]])))
od18 = g18$order
cellod18 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g18", DE_mm_df$Group)]])[od18]



g19 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g19", DE_mm_df$Group)]])))
od19 = g19$order
cellod19 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g19", DE_mm_df$Group)]])[od19]



g20 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g20", DE_mm_df$Group)]])))
od20 = g20$order
cellod20 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g20", DE_mm_df$Group)]])[od20]



g21 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g21", DE_mm_df$Group)]])))
od21 = g21$order
cellod21 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g21", DE_mm_df$Group)]])[od21]

g1$labels

g22 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g22", DE_mm_df$Group)]])))
od22 = g22$order
cellod22 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g22", DE_mm_df$Group)]])[od22]



g23 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g23", DE_mm_df$Group)]])))
od23 = g23$order
cellod23 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g23", DE_mm_df$Group)]])[od23]



g24 = hclust(dist(t(MMmat[,rownames(DE_mm_df)[grep("g24", DE_mm_df$Group)]])))
od24 = g24$order
cellod24 <- colnames(MMmat[,rownames(DE_mm_df)[grep("g24", DE_mm_df$Group)]])[od24]

# Create a character vector of the names
vector_names <- paste0("cellod", 1:24)

# Use mget() to retrieve the values of the character vectors
combined_vector <- unlist(mget(vector_names), use.names=FALSE)
combined_vector

#find out # of cells in each group
DE_mm_df %>% group_by(Clusters, Disease_Subtype) %>% mutate(Count = n()) %>% distinct(Group, Count)
length(cellod1)
length(od1)
odfinal <- combined_vector
length(odfinal)
dim(MMmat)
#1st: GSM5836985_AB10134_WMC2590768, 2nd: "GSM5837611_AB8773_WMC2068196", last: "GSM5837350_AB7453_WMC1561567"


###########################
data.frame(Clusters = mmMyAnnot$Annots, Patient = mmMyAnnot$Patient_ID) %>% 
  filter(Clusters %in% "Mf") %>% 
  summarize(Counts = n(), .by = Patient) %>%
  arrange(desc(Counts))

png("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/Control_vs_SSc_newbcell/NEW_GE-Heatmaps_NEW/B cells/DEG_SSc_vs_Control.png",
    width=11,
    height=8.5,
    units="in",
    res=1500)

dev.off()
Idents(mmMyAnnot) <- "Annots"


cd14_DE_SSc_vs_Ctrl$gene[1:10]

VlnPlot(subset(mmMyAnnot, idents = "CD14+ Monocyte"), 
        features = cd14_DE_SSc_vs_Ctrl$gene[c(1,6,10:20)], 
        group.by = "Disease_Subtype")

VlnPlot(mmMyAnnot, features = c("KLF10"), group.by = "Disease_Status", rast = FALSE)

CD14 <- subset(mmMyAnnot, idents = "CD14+ Monocyte")
vln_df <- data.frame(IFITM3 = mmMyAnnot[["RNA"]]@data["IFITM3",], 
                     IFIT3 = mmMyAnnot[["RNA"]]@data["IFIT3",], 
                     IFI44L = mmMyAnnot[["RNA"]]@data["IFI44L",], 
                     IFI6 = mmMyAnnot[["RNA"]]@data["IFI6",], 
                     OAS2 = mmMyAnnot[["RNA"]]@data["OAS2",], 
                     MX1 = mmMyAnnot[["RNA"]]@data["MX1",],
                     "HLA-B" = mmMyAnnot[["RNA"]]@data["HLA-B",], 
                     "HLA-H" = mmMyAnnot[["RNA"]]@data["HLA-H",],
                     FOS = mmMyAnnot[["RNA"]]@data["FOS",], 
                     LY6E = mmMyAnnot[["RNA"]]@data["LY6E",], 
                     PLSCR1 = mmMyAnnot[["RNA"]]@data["PLSCR1",], 
                     XAF1 = mmMyAnnot[["RNA"]]@data["XAF1",],
                     S100A8 = mmMyAnnot[["RNA"]]@data["S100A8",], 
                     MSR1 = mmMyAnnot[["RNA"]]@data["MSR1",], 
                     FN1 = mmMyAnnot[["RNA"]]@data["FN1",], 
                     KLF10 = mmMyAnnot[["RNA"]]@data["KLF10",], 
                     PLAUR = mmMyAnnot[["RNA"]]@data["PLAUR",], 
                     JUNB = mmMyAnnot[["RNA"]]@data["JUNB",], 
                     JUND = mmMyAnnot[["RNA"]]@data["JUND",], 
                     Cluster = mmMyAnnot$Annots,
                     Disease_Subtype = factor(mmMyAnnot$Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc")))
class(vln_df$Disease_Subtype)
View(vln_df)
vln_df_blood <- data.frame(
  FN1 = bloodImm[["RNA"]]@data["FN1",], 
  Cluster = bloodImm$RNA_snn_res.0.8,
  Disease_Subtype = bloodImm$Disease_Subtype)
head(vln_df)
PBMC

ggplot(vln_df, aes(x = Cluster, y = JUND)) + 
  geom_violin(aes(fill = Disease_Subtype), trim=TRUE, scale = "width")  

DimPlot(mmMyAnnot, label = TRUE, group.by = "Disease_Status", raster = FALSE)
DimPlot(bloodImm, label = TRUE, group.by = "Disease_Status", raster = FALSE)

justcd14 <- filter(vln_df, Cluster %in% "CD14+ Monocyte")


ggplot(justcd14, aes(x = Disease_Subtype, y = value)) + 
  facet_wrap(~value,
             scales = "free") +
  geom_violin(aes(y = IFITM3, fill = Disease_Subtype), trim=TRUE, scale = "width")  









#cd14
ggplot(myeloidExpression, aes(x = Cluster, y = MIF)) + 
  geom_point(aes(color = Subtype), position = position_jitterdodge()) +
  geom_violin(aes(fill = Subtype), trim=TRUE, scale = "width")

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~
