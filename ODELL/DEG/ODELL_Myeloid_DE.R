#Load in libraries and object
library(circlize)
library(GetoptLong)
library(ComplexHeatmap)
library(tidyverse)
library(Seurat)

myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/newnames_ODELL_myeloidcell.rds")

############################# Run Myeloid Degs ####################################

#create identical object for myeloidcell_DEGobj
Idents(myeloidcell) <- "Myeloidcell_labs"
myeloidcell_DEGobj <- myeloidcell

unique(myeloidcell_DEGobj$Myeloidcell_labs)


myeloidcell_DEGobj <- ScaleData(myeloidcell_DEGobj, features = rownames(myeloidcell_DEGobj))


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#




#±#±#±#±#±#±#±#±#±#±#± cDC2_Lang #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just cDC2_Lang
tzsubfincDC2_Lang <- subset(myeloidcell_DEGobj, idents = "cDC2_Lang")
table(tzsubfincDC2_Lang$Myeloidcell_labs)

#scale data
tzsubfincDC2_Lang <- ScaleData(tzsubfincDC2_Lang, features = rownames(tzsubfincDC2_Lang))

#Set idents
Idents(tzsubfincDC2_Lang) <- tzsubfincDC2_Lang$Disease_Status

#DE Testing
tzsubfincDC2_Lang_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfincDC2_Lang,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = FALSE, #TRUE
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfincDC2_Lang_DE_SSc_vs_Ctrl$ratio <- tzsubfincDC2_Lang_DE_SSc_vs_Ctrl$pct.1/tzsubfincDC2_Lang_DE_SSc_vs_Ctrl$pct.2

tzsubfincDC2_Lang_DE_SSc_vs_Ctrl <- tzsubfincDC2_Lang_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "cDC2_Lang") %>%
  arrange(desc(avg_log2FC))

tzsubfincDC2_Lang_DE_SSc_vs_Ctrl <- subset(tzsubfincDC2_Lang_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfincDC2_Lang_DE_SSc_vs_Ctrl)


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#






#±#±#±#±#±#±#±#±#±#±#± Inflam_MoDC/Mf #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just Inflam_MoDC/Mf
tzsubfinInflam_MoDCMF <- subset(myeloidcell_DEGobj, idents = "Inflam_MoDC/Mf")
table(tzsubfinInflam_MoDCMF$Myeloidcell_labs)

#scale data
tzsubfinInflam_MoDCMF <- ScaleData(tzsubfinInflam_MoDCMF, features = rownames(tzsubfinInflam_MoDCMF))

#Set idents
Idents(tzsubfinInflam_MoDCMF) <- tzsubfinInflam_MoDCMF$Disease_Status

#DE Testing
tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfinInflam_MoDCMF,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = FALSE,
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl$ratio <- tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl$pct.1/tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl$pct.2

tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl <- tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "Inflam_MoDC/Mf") %>%
  arrange(desc(avg_log2FC))

tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl <- subset(tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl)



#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#






#±#±#±#±#±#±#±#±#±#±#± M2_Mf #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just Anti-inflamm_Mf
tzsubfinM2 <- subset(myeloidcell_DEGobj, idents = "M2_Mf")
table(tzsubfinM2$Myeloidcell_labs)

#scale data
tzsubfinM2 <- ScaleData(tzsubfinM2, features = rownames(tzsubfinM2))

#Set idents
Idents(tzsubfinM2) <- tzsubfinM2$Disease_Status

#DE Testing
tzsubfinM2_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfinM2,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = FALSE,
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfinM2_DE_SSc_vs_Ctrl$ratio <- tzsubfinM2_DE_SSc_vs_Ctrl$pct.1/tzsubfinM2_DE_SSc_vs_Ctrl$pct.2

tzsubfinM2_DE_SSc_vs_Ctrl <- tzsubfinM2_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "M2_Mf") %>%
  arrange(desc(avg_log2FC))

tzsubfinM2_DE_SSc_vs_Ctrl <- subset(tzsubfinM2_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfinM2_DE_SSc_vs_Ctrl)


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#



#±#±#±#±#±#±#±#±#±#±#± cDC1 #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just cDC1
tzsubfincDC1 <- subset(myeloidcell_DEGobj, idents = "cDC1")
table(tzsubfincDC1$Myeloidcell_labs)

#scale data
tzsubfincDC1 <- ScaleData(tzsubfincDC1, features = rownames(tzsubfincDC1))

#Set idents
Idents(tzsubfincDC1) <- tzsubfincDC1$Disease_Status

#DE Testing
tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfincDC1,
                                            slot = "data",
                                            test.use = "wilcox",
                                            only.pos = FALSE,
                                            min.pct = 0.05, 
                                            logfc.threshold = .25)

tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl$ratio <- tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl$pct.1/tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl$pct.2

tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl <- tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "cDC1") %>%
  arrange(desc(avg_log2FC))

tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl <- subset(tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl)


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#




#±#±#±#±#±#±#±#±#±#±#± Mature_DC #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just Mature_DC
tzsubfinMature_DC <- subset(myeloidcell_DEGobj, idents = "Mature_DC")
table(tzsubfinMature_DC$Myeloidcell_labs)

#scale data
tzsubfinMature_DC <- ScaleData(tzsubfinMature_DC, features = rownames(tzsubfinMature_DC))

#Set idents
Idents(tzsubfinMature_DC) <- tzsubfinMature_DC$Disease_Status

#DE Testing
tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfinMature_DC,
                                                      slot = "data",
                                                      test.use = "wilcox",
                                                      only.pos = FALSE,
                                                      min.pct = 0.05, 
                                                      logfc.threshold = .25)

tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl$ratio <- tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl$pct.1/tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl$pct.2

tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl <- tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "Mature_DC") %>%
  arrange(desc(avg_log2FC))

tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl <- subset(tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl)


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#



#----------------------------Combine all dataframes into one df------------------------#
ODELL_submyeloid_MMDegs <- tzsubfincDC2_Lang_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, tzsubfinM2_DE_SSc_vs_Ctrl, tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl, tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames()
head(ODELL_submyeloid_MMDegs)
dim(ODELL_submyeloid_MMDegs) #291 genes total = unfiltered
View(ODELL_submyeloid_MMDegs)

#saveRDS(ODELL_submyeloid_MMDegs, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs/newnames_ODELL_submyeloid_MMDegs.rds")
ODELL_submyeloid_MMDegs <- readRDS(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs/newnames_ODELL_submyeloid_MMDegs.rds")
ODELL_submyeloid_MMDegs






length(ODELL_submyeloid_MMDegs$gene) #291 DEGs total unfiltered
length(grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",ODELL_submyeloid_MMDegs$gene)) #66 DEGs to filter out because unwanted

#clean it
ODELL_submyeloid_MMDegsfilt1 <- ODELL_submyeloid_MMDegs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",ODELL_submyeloid_MMDegs$gene),] %>%
  filter(p_val_adj < 0.05) %>%
  filter(avg_log2FC > 0.5) %>%
  group_by(CellType) %>%
  top_n(20, avg_log2FC) %>%
  ungroup()

length(ODELL_submyeloid_MMDegs$gene) #unfiltered length = 291 DEGs
length(ODELL_submyeloid_MMDegsfilt1$gene) #filtered length = 76 DEGs
View(ODELL_submyeloid_MMDegsfilt1)
dim(ODELL_submyeloid_MMDegsfilt1)
ODELL_submyeloid_MMDegsfilt1

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#Volcano Plot = one sided
library(EnhancedVolcano)
ODELLMMDEGsVolPlot <- tzsubfincDC2_Lang_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, tzsubfinM2_DE_SSc_vs_Ctrl, tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl, tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames() %>%
  filter(Disease_Status %in% "SSc")

ODELL_ColMMDEGs_volplot <- c("M2_Mf" = "#38D3A1", "cDC2_Lang" = "#FEB57C","cDC1" = "#0DC8CE", "Inflam_MoDC/Mf" = "#F88379", "Mature_DC" = "#b8a9e6")

ODELLMMDEGsVolPlot <- ODELLMMDEGsVolPlot[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",ODELLMMDEGsVolPlot$gene),]
View(ODELLMMDEGsVolPlot)

ODELLvolplot <- EnhancedVolcano(ODELLMMDEGsVolPlot,
                              title = NULL, subtitle = NULL, 
                              drawConnectors = TRUE,
                              x = "avg_log2FC", 
                              y = "p_val_adj", 
                              lab = ODELLMMDEGsVolPlot$gene,
                              labSize = 3, 
                              FCcutoff = 0.5, 
                              pCutoff = 0.05,
                              xlim = c(-5.5, 5.5),
                              colCustom = ODELL_ColMMDEGs_volplot[ODELLMMDEGsVolPlot$CellType],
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

ODELLvolplot

library(cowplot)
# Combine the volcano plot and caption
final_plot <- ggdraw(ODELLvolplot) +
  draw_label(
    "Total = 2701 variables", 
    x = 0.95, y = 0.025,  # Adjust x and y to position caption at bottom-right
    hjust = 1, vjust = 0,  # Align caption to the bottom-right
    size = 6  # Match text size to axis label size
  )

# Display the final plot
final_plot


ggsave(
  filename = "newnames_FINAL_ODELLVolPlot.pdf",
  plot = final_plot,
  dpi = 300,
  device = "pdf",
  path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs",
  width = 8.27,   # Individual plot width
  height = 3.9, # Individual plot height
  units = "in")




write.csv(ODELLMMDEGsVolPlot, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs/Tables/ODELLMMDEGsVolPlot")
View(ODELLMMDEGsVolPlot)












MMDEGsVolPlot <- tzsubfincDC2_Lang_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, tzsubfinM2_DE_SSc_vs_Ctrl, tzsubfintzsubfincDC1_DE_SSc_vs_Ctrl, tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames()


MMDEGsVolPlot <- ODELL_submyeloid_MMDegs

MMDEGsVolPlot <- MMDEGsVolPlot[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",MMDEGsVolPlot$gene),]



png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs/semiFINAL_VOLPLOT_Ctrl_vs_SSc_MM_DEG.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

EnhancedVolcano(MMDEGsVolPlot, x = "avg_log2FC", y = "p_val_adj", lab = MMDEGsVolPlot$gene,
                FCcutoff = 0.5, pCutoff = 0.05,
                title = "Volcano Plot of SSc-upregulated Myeloid DEGs Odell", subtitle = NULL, 
                drawConnectors = TRUE,
                colCustom = ColMMDEGs_subtype_fin[MMDEGsVolPlot$CellType],
                colAlpha = 0.9) +
  theme(plot.title = element_text(hjust = 0.5),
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
require("viridis")

#Load in color palettes:
z_score_MMDEG <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
z_score_cols <- colorRamp2(c(-2, 0, 2, 4), viridis(20)[c(1,3,5,20)]) #17

GSEAzscore <- colorRamp2(c(-4, -2, 0, 2, 4), viridis(20)[c(1, 3, 5, 15, 20)])
pozscore <- colorRamp2(c(-4, -2, 0, 2, 4), viridis(5)[c(1, 2, 3, 4, 5)])
ColMMDEGs_subtype_fin <- c("cDC2_Lang" = "#FEB57C", "Inflam_MoDC/Mf" = "#EBE681", 
                           "M2_Mf" = "#38D3A1", "cDC1" = "#0DC8CE", "Mature_DC" = "#C57DE5")

Colorvector_Patient_ID = tibble(Patient_ID = unique(ODELL_myeloidcell_metadataDE_mm$Patient_ID), 
                                Colors = c("#9e0142", "#d53e4f", "#f46d43","#fdae61", "#fee08b", 
                                           "#ffffbf", "#e6f598", "#abdda4", "#66c2a5", "#3288bd", "#5e4fa2")) %>%
  deframe()

test <- tibble(GEO = unique(gsub("_.*", "", colnames(ODELL_submyeloid_MMmat))))
tibble(GEO = myeloidcell@meta.data$GEO, Patient_ID = myeloidcell$Patient_ID) %>% distinct(GEO, .keep_all = TRUE)
test


#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#
ODELL_submyeloid_MMmarkp <- ODELL_submyeloid_MMDegsfilt1 %>% 
  distinct(gene, .keep_all = TRUE) %>%
  mutate(CellType = factor(CellType, levels = unique(.$CellType)))

View(ODELL_submyeloid_MMmarkp)
dim(ODELL_submyeloid_MMDegsfilt1) #76 genes
dim(ODELL_submyeloid_MMmarkp) #67 genes total = 9 duplicates

# Create matrix for ComplexHeatMap input
ODELL_submyeloid_MMmat <- myeloidcell_DEGobj@assays$RNA@scale.data[ODELL_submyeloid_MMmarkp$gene,] #subset scale.data on sig monomacro SSC_vs_Control DEGS
View(myeloidcell_DEGobj@meta.data)

# Create a data frame with the metadata for each sample
ODELL_myeloidcell_metadataDE_mm = data.frame(#'Cell_Type' = myeloidcell_DEGobj$Myeloidcell_labs,
                                    'Disease_Status' = factor(myeloidcell_DEGobj$Disease_Status, levels = c("Ctrl", "SSc")),
                                    'Tissue' = myeloidcell_DEGobj$Tissue,
                                    'Patient_ID' = myeloidcell_DEGobj$Patient_ID,
                                    row.names = colnames(ODELL_submyeloid_MMmat)) 

# Set up the row and column annotations
ODELL_myeloidcell_ha_col_mm = HeatmapAnnotation(df = ODELL_myeloidcell_metadataDE_mm, which = "column", 
                                       col = list(#Cell_Type = ColMMDEGs_subtype_fin,
                                                  Disease_Status = c("Ctrl" = "#30E3DF", "SSc" = "#F94A29"),
                                                  Tissue = c("Skin" = "#FFDBAC"),
                                                  Patient_ID = Colorvector_Patient_ID),
                                       annotation_label = c(#Cell_Type = "Cell Type",
                                                            Disease_Status = "Disease Status",
                                                            Tissue = "Tissue",
                                                            Patient_ID = "Patient ID"),
                                       annotation_name_gp = gpar(fontface="bold"),
                                       show_legend = FALSE)

ODELL_myeloidcell_HA_top = HeatmapAnnotation(empty = anno_empty(border = FALSE, height = unit(5, "mm")),
                               show_legend = FALSE)


split_col_heatmm <- data.frame(Clusters = myeloidcell_DEGobj$Myeloidcell_labs, Subtype = factor(myeloidcell_DEGobj$Disease_Status, levels = c("Ctrl", "SSc")))

#Make heatmap
ODELL_myeloidcell_heatmm <- ComplexHeatmap::Heatmap(ODELL_submyeloid_MMmat, 
                                           col = z_score_MMDEG,
                                           cluster_rows = TRUE,
                                           cluster_row_slices = FALSE,
                                           row_order = rownames(ODELL_submyeloid_MMmat),
                                           row_split = ODELL_submyeloid_MMmarkp$CellType,
                                           row_gap = unit(c(2), "mm"),
                                           show_row_names = TRUE,
                                           row_names_gp = gpar(fontsize = 6),
                                           row_title_gp = gpar(fontsize = 9),
                                           
                                           #column_order = rownames(ODELL_myeloidcell_metadataDE_mm[tzsubfin_col_orderDE_mm,]), #extract cellnames ordered by annotation ordering
                                           column_split = split_col_heatmm, #data.frame(ODELL_myeloidcell_metadataDE_mm$Clusters, ODELL_myeloidcell_metadataDE_mm$Disease_Subtype),
                                           cluster_columns = FALSE,
                                           cluster_column_slices = FALSE,
                                           top_annotation = ODELL_myeloidcell_ha_col_mm,
                                           column_labels = colnames(ODELL_submyeloid_MMmat),
                                           column_title_gp = gpar(fontsize = 0),
                                           column_gap = unit(c(1, 4, 1, 4, 1, 4, 1, 4, 1), "mm"),
                                           show_column_dend = TRUE,
                                           show_column_names = FALSE,
                                           show_heatmap_legend = FALSE,
                                           #right_annotation = tzsubfin_haright,
                                           use_raster = FALSE)

#Create Legends
ODELL_myeloidcell_mmlgd1 = Legend(col_fun = z_score_MMDEG, 
                         title = "Z-Score")

#ODELL_myeloidcell_mmlgd2 = Legend(labels = names(ColMMDEGs_subtype_fin), 
 #                                 legend_gp = gpar(fill = ColMMDEGs_subtype_fin), 
  #                                title = "Cell Type")

ODELL_myeloidcell_mmlgd4 = Legend(labels = c("Ctrl", "SSc"), 
                         legend_gp = gpar(fill = c("#30E3DF", "#F94A29")), 
                         title = "Disease Status")

ODELL_myeloidcell_mmlgd6 = Legend(labels = c("Skin"), 
                         legend_gp = gpar(fill = c("#FFDBAC")), 
                         title = "Tissue")

ODELL_myeloidcell_mmlgd7 = Legend(labels = names(Colorvector_Patient_ID),
                                  legend_gp = gpar(fill = Colorvector_Patient_ID),
                                  title = "Patient ID")

#pack legends
ODELL_mm_pd = packLegend(ODELL_myeloidcell_mmlgd1, ODELL_myeloidcell_mmlgd4, ODELL_myeloidcell_mmlgd6, ODELL_myeloidcell_mmlgd7, column_gap = unit(5, "mm"))

#concatenate heatmap with topannotation
ht_list <- ODELL_myeloidcell_HA_top %v% ODELL_myeloidcell_heatmm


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
png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/MMDegs/Ctrl_vs_SSc_HEATMAP.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

draw(ht_list,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = ODELL_mm_pd, 
     heatmap_legend_side = "right",
     column_title ="Myeloid DEGs Controls vs SSc", 
     column_title_gp = gpar(fontsize = 20))

group_block_anno(1:2, "empty", gp = gpar(fill = "#FEB57C"), label = "cDC2_Langherans")
group_block_anno(3:4, "empty", gp = gpar(fill = "#EBE681"), label = "Inflam_MoDC/Mf")
group_block_anno(5:6, "empty", gp = gpar(fill = "#38D3A1"), label = "M2_Mf")
group_block_anno(7:8, "empty", gp = gpar(fill = "#0DC8CE"), label = "cDC1")
group_block_anno(9:10, "empty", gp = gpar(fill = "#C57DE5"), label = "Mature\nDC", label_gp = gpar(fontsize = 6))

dev.off()
