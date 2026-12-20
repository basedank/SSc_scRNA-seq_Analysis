## LAF_submyeloidDEGS
#Load in libraries and object
library(circlize)
library(GetoptLong)
library(ComplexHeatmap)
library(tidyverse)

#myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds")

############################# Run Myeloid Degs ####################################

#create identical object for myeloidcell_DEGobj
Idents(myeloidcell) <- "Myeloidcell_labs"
myeloidcell_DEGobj <- subset(myeloidcell, idents = c("M2_Mf", "cDC2", "Inflam_MoDC/Mf", "cDC1", "Mature_DC"))
unique(myeloidcell_DEGobj$Myeloidcell_labs)
myeloidcell_DEGobj$Myeloidcell_labs <- fct_drop(myeloidcell_DEGobj$Myeloidcell_labs)
unique(myeloidcell_DEGobj$Myeloidcell_labs)

myeloidcell_DEGobj <- ScaleData(myeloidcell_DEGobj, features = rownames(myeloidcell_DEGobj))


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
                                            only.pos = FALSE, #TRUE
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








#±#±#±#±#±#±#±#±#±#±#± cDC2 #±#±#±#±#±#±#±#±#±#±#±#±#±#
Idents(myeloidcell_DEGobj) <- "Myeloidcell_labs"
unique(myeloidcell_DEGobj$Myeloidcell_labs)

#Subset myeloidcell_DEGobj to just cDC2
tzsubfincDC2 <- subset(myeloidcell_DEGobj, idents = "cDC2")
table(tzsubfincDC2$Myeloidcell_labs)

#scale data
tzsubfincDC2 <- ScaleData(tzsubfincDC2, features = rownames(tzsubfincDC2))

#Set idents
Idents(tzsubfincDC2) <- tzsubfincDC2$Disease_Status

#DE Testing
tzsubfincDC2_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfincDC2,
                                                   slot = "data",
                                                   test.use = "wilcox",
                                                   only.pos = FALSE,
                                                   min.pct = 0.05, 
                                                   logfc.threshold = .25)

tzsubfincDC2_DE_SSc_vs_Ctrl$ratio <- tzsubfincDC2_DE_SSc_vs_Ctrl$pct.1/tzsubfincDC2_DE_SSc_vs_Ctrl$pct.2

tzsubfincDC2_DE_SSc_vs_Ctrl <- tzsubfincDC2_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "cDC2") %>%
  arrange(desc(avg_log2FC))

tzsubfincDC2_DE_SSc_vs_Ctrl <- subset(tzsubfincDC2_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfincDC2_DE_SSc_vs_Ctrl)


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
tzsubfinsubfincDC1_DE_SSc_vs_Ctrl <- FindAllMarkers(tzsubfincDC1,
                                                      slot = "data",
                                                      test.use = "wilcox",
                                                      only.pos = FALSE,
                                                      min.pct = 0.05, 
                                                      logfc.threshold = .25)

tzsubfinsubfincDC1_DE_SSc_vs_Ctrl$ratio <- tzsubfinsubfincDC1_DE_SSc_vs_Ctrl$pct.1/tzsubfinsubfincDC1_DE_SSc_vs_Ctrl$pct.2

tzsubfinsubfincDC1_DE_SSc_vs_Ctrl <- tzsubfinsubfincDC1_DE_SSc_vs_Ctrl %>%
  mutate(CellType = "cDC1") %>%
  arrange(desc(avg_log2FC))

tzsubfinsubfincDC1_DE_SSc_vs_Ctrl <- subset(tzsubfinsubfincDC1_DE_SSc_vs_Ctrl, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))


View(tzsubfinsubfincDC1_DE_SSc_vs_Ctrl)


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


View(tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) # ==> no sig DEGs


#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#±#



#----------------------------Combine all dataframes into one df------------------------#
LAF_submyeloid_MMDegs <- tzsubfinM2_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfincDC2_DE_SSc_vs_Ctrl, tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, tzsubfinsubfincDC1_DE_SSc_vs_Ctrl, tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames()
head(LAF_submyeloid_MMDegs)
dim(LAF_submyeloid_MMDegs) #664 genes total = unfiltered
View(LAF_submyeloid_MMDegs)

#saveRDS(LAF_submyeloid_MMDegs, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/newnames_LAF_submyeloid_MMDegs.rds")
LAF_submyeloid_MMDegs <- readRDS(file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/newnames_LAF_submyeloid_MMDegs.rds")







length(LAF_submyeloid_MMDegs$gene) #664 DEGs total unfiltered
length(grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",LAF_submyeloid_MMDegs$gene)) #96 DEGs to filter out because unwanted

#clean it
LAF_submyeloid_MMDegsfilt1 <- LAF_submyeloid_MMDegs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",LAF_submyeloid_MMDegs$gene),] %>%
  filter(p_val_adj < 0.05) %>%
  filter(avg_log2FC > 0.5) %>%
  group_by(CellType) %>%
  #top_n(20, avg_log2FC) %>%
  ungroup()

length(LAF_submyeloid_MMDegs$gene) #unfiltered length = 664 DEGs
length(LAF_submyeloid_MMDegsfilt1$gene) #filtered length = 62 DEGs because two extra filters (in addition to pval filter): avg_log2FC > 0.5 AND top20 per celltype
View(LAF_submyeloid_MMDegsfilt1)
dim(LAF_submyeloid_MMDegsfilt1)


#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#Volcano Plot = one sided
library(EnhancedVolcano)

MMDEGsVolPlot <- tzsubfinM2_DE_SSc_vs_Ctrl %>%
  bind_rows(tzsubfincDC2_DE_SSc_vs_Ctrl, tzsubfinInflam_MoDCMF_DE_SSc_vs_Ctrl, tzsubfinsubfincDC1_DE_SSc_vs_Ctrl, tzsubfintzsubfinMature_DC_DE_SSc_vs_Ctrl) %>%
  dplyr::rename(Disease_Status = cluster) %>%
  select(gene, p_val_adj, avg_log2FC, pct.1, pct.2, Disease_Status, ratio, CellType) %>%
  remove_rownames() %>%
  filter(Disease_Status %in% "SSc") %>%
  filter(CellType %in% c("M2_Mf", "cDC2", "cDC1", "Inflam_MoDC/Mf"))

MMDEGsVolPlot <- MMDEGsVolPlot[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",MMDEGsVolPlot$gene),]
View(MMDEGsVolPlot)
laf_ColMMDEGs_volplot <- c("M2_Mf" = "#38D3A1", "cDC2" = "#FEB57C","cDC1" = "#0DC8CE", "Inflam_MoDC/Mf" = "#F88379")


lafvolplot <- EnhancedVolcano(MMDEGsVolPlot,
                               title = NULL, subtitle = NULL, 
                               drawConnectors = TRUE,
                               x = "avg_log2FC", 
                               y = "p_val_adj", 
                               lab = MMDEGsVolPlot$gene,
                               labSize = 3,
                               FCcutoff = 0.5, 
                               pCutoff = 0.05,
                               xlim = c(-3, 3),
                               colCustom = laf_ColMMDEGs_volplot[MMDEGsVolPlot$CellType],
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

lafvolplot

library(cowplot)
# Combine the volcano plot and caption
final_plot <- ggdraw(lafvolplot) +
  draw_label(
    "Total = 1336 variables", 
    x = 0.95, y = 0.025,  # Adjust x and y to position caption at bottom-right
    hjust = 1, vjust = 0,  # Align caption to the bottom-right
    size = 6  # Match text size to axis label size
  )

# Display the final plot
final_plot


ggsave(
  filename = "newnames_FINAL_LAFVolPlot.pdf",
  plot = final_plot,
  dpi = 300,
  device = "pdf",
  path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs",
  width = 8.27,   # Individual plot width
  height = 3.9, # Individual plot height
  units = "in")







png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/Ctrl_vs_SSc_MM_DEG_VolPlot.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

EnhancedVolcano(MMDEGsVolPlot, x = "avg_log2FC", y = "p_val_adj", lab = MMDEGsVolPlot$gene,
                FCcutoff = 0.5, pCutoff = 0.05,
                title = "Volcano Plot of SSc-upregulated Myeloid DEGs Lafyatis", subtitle = NULL, 
                drawConnectors = TRUE) +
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
ColMMDEGs_subtype_fin <- c("M2_Mf" = "#38D3A1", "cDC2" = "#FEB57C", 
                           "cDC1" = "#0DC8CE")




#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#

#delete Mature_DC because they have no statistically significant DEGS and are a small group
#also delete Inflam_MoDC/Mf since it's only present in diseased individuals
myeloidcell_DEGobj1 <- subset(myeloidcell_DEGobj, idents = c("M2_Mf", "cDC2", "cDC1"))
unique(myeloidcell_DEGobj1$Myeloidcell_labs)
myeloidcell_DEGobj1$Myeloidcell_labs <- fct_drop(myeloidcell_DEGobj1$Myeloidcell_labs)
unique(myeloidcell_DEGobj1$Myeloidcell_labs)

myeloidcell_DEGobj1 <- ScaleData(myeloidcell_DEGobj1, features = rownames(myeloidcell_DEGobj1))




#filter out unique genes and discard DEGs coming from Inflam_MoDC/Mf
LAF_submyeloid_MMmarkp <- LAF_submyeloid_MMDegsfilt1 %>% 
  filter(CellType != "Inflam_MoDC/Mf") %>%
  distinct(gene, .keep_all = TRUE) %>%
  mutate(CellType = factor(CellType, levels = unique(.$CellType)))

View(LAF_submyeloid_MMmarkp)
dim(LAF_submyeloid_MMDegsfilt1) #62 genes
dim(LAF_submyeloid_MMmarkp) #56 genes total = 6 duplicates

# Create matrix for ComplexHeatMap input
LAF_submyeloid_MMmat <- myeloidcell_DEGobj1@assays$RNA@scale.data[LAF_submyeloid_MMmarkp$gene,] #subset scale.data on sig monomacro SSC_vs_Control DEGS
#View(myeloidcell_DEGobj1@meta.data)

# Create a data frame with the metadata for each sample
LAF_myeloidcell_metadataDE_mm = data.frame(#'Cell_Type' = myeloidcell_DEGobj1$Myeloidcell_labs,
  'Disease_Status' = factor(myeloidcell_DEGobj1$Disease_Status, levels = c("Control", "SSc")),
  'Tissue' = myeloidcell_DEGobj1$Tissue,
  'Patient_ID' = factor(myeloidcell_DEGobj1$SimpName, levels = c("Ctrl_1", "Ctrl_2", "Ctrl_3", "Ctrl_4", "Ctrl_5", "Ctrl_6", "Ctrl_7", "Ctrl_8", "Ctrl_9", "Ctrl_10",
                                                                "SSc_1", "SSc_2", "SSc_3", "SSc_4", "SSc_5", "SSc_6", "SSc_7", "SSc_8", "SSc_9", "SSc_10", "SSc_11", "SSc_12")),
  row.names = colnames(LAF_submyeloid_MMmat)) 



unique(LAF_myeloidcell_metadataDE_mm$Patient_ID) # 22 individuals in this dataset
cols <- kelly.colors(n = 22) %>% unname() #create color pallette
cols

Colorvector_Patient_ID = tibble(Patient_ID = unique(LAF_myeloidcell_metadataDE_mm$Patient_ID), 
                                Colors = cols) %>%
  deframe()
Colorvector_Patient_ID

# Set up the row and column annotations
LAF_myeloidcell_ha_col_mm = HeatmapAnnotation(df = LAF_myeloidcell_metadataDE_mm, which = "column", 
                                                col = list(#Cell_Type = ColMMDEGs_subtype_fin,
                                                  Disease_Status = c("Control" = "#30E3DF", "SSc" = "#F94A29"),
                                                  Tissue = c("Skin" = "#FFDBAC"),
                                                  Patient_ID = Colorvector_Patient_ID),
                                                annotation_label = c(#Cell_Type = "Cell Type",
                                                  Disease_Status = "Disease Status",
                                                  Tissue = "Tissue",
                                                  Patient_ID = "Patient ID"),
                                                annotation_name_gp = gpar(fontface="bold"),
                                                show_legend = FALSE)

LAF_myeloidcell_HA_top = HeatmapAnnotation(empty = anno_empty(border = FALSE, height = unit(5, "mm")),
                                             show_legend = FALSE)


split_col_heatmm <- data.frame(Clusters = myeloidcell_DEGobj1$Myeloidcell_labs, Subtype = factor(myeloidcell_DEGobj1$Disease_Status, levels = c("Control", "SSc")))

#Make heatmap
LAF_myeloidcell_heatmm <- ComplexHeatmap::Heatmap(LAF_submyeloid_MMmat, 
                                                    col = z_score_MMDEG,
                                                    cluster_rows = TRUE,
                                                    cluster_row_slices = FALSE,
                                                    row_order = rownames(LAF_submyeloid_MMmat),
                                                    row_split = LAF_submyeloid_MMmarkp$CellType,
                                                    row_gap = unit(c(2), "mm"),
                                                    show_row_names = TRUE,
                                                    row_names_gp = gpar(fontsize = 6),
                                                    row_title_gp = gpar(fontsize = 9),
                                                    
                                                    #column_order = rownames(LAF_myeloidcell_metadataDE_mm[tzsubfin_col_orderDE_mm,]), #extract cellnames ordered by annotation ordering
                                                    column_split = split_col_heatmm, #data.frame(LAF_myeloidcell_metadataDE_mm$Clusters, LAF_myeloidcell_metadataDE_mm$Disease_Subtype),
                                                    cluster_columns = FALSE,
                                                    cluster_column_slices = FALSE,
                                                    top_annotation = LAF_myeloidcell_ha_col_mm,
                                                    column_labels = colnames(LAF_submyeloid_MMmat),
                                                    column_title_gp = gpar(fontsize = 0),
                                                    column_gap = unit(c(1, 4, 1, 4, 1), "mm"),
                                                    show_column_dend = FALSE,
                                                    show_column_names = FALSE,
                                                    show_heatmap_legend = FALSE,
                                                    #right_annotation = tzsubfin_haright,
                                                    use_raster = FALSE)

#Create Legends
LAF_myeloidcell_mmlgd1 = Legend(col_fun = z_score_MMDEG, 
                                  title = "Z-Score")

LAF_myeloidcell_mmlgd2 = Legend(labels = names(ColMMDEGs_subtype_fin), 
                                 legend_gp = gpar(fill = ColMMDEGs_subtype_fin), 
                                title = "Cell Type")

LAF_myeloidcell_mmlgd4 = Legend(labels = c("Control", "SSc"), 
                                  legend_gp = gpar(fill = c("#30E3DF", "#F94A29")), 
                                  title = "Disease Status")

LAF_myeloidcell_mmlgd6 = Legend(labels = c("Skin"), 
                                  legend_gp = gpar(fill = c("#FFDBAC")), 
                                  title = "Tissue")

LAF_myeloidcell_mmlgd7 = Legend(labels = names(Colorvector_Patient_ID),
                                  legend_gp = gpar(fill = Colorvector_Patient_ID),
                                  title = "Patient ID")

#pack legends
LAF_mm_pd = packLegend(LAF_myeloidcell_mmlgd1, LAF_myeloidcell_mmlgd2, LAF_myeloidcell_mmlgd4, LAF_myeloidcell_mmlgd6, LAF_myeloidcell_mmlgd7, 
                       column_gap = unit(5, "mm"),max_height = unit(9, "cm"))

#concatenate heatmap with topannotation
ht_list <- LAF_myeloidcell_HA_top %v% LAF_myeloidcell_heatmm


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
png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/MMDegs/UnClustered_LAF_Ctrl_vs_SSc_HEATMAP.png", 
    height = 1080, 
    width = 1920, 
    units = "px",
    res = 150)

draw(ht_list,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = LAF_mm_pd, 
     heatmap_legend_side = "right",
     column_title ="Lafyatis Myeloid DEGs Controls vs SSc", 
     column_title_gp = gpar(fontsize = 20))

group_block_anno(1:2, "empty", gp = gpar(fill = "#38D3A1"), label = "M2_Mf")
group_block_anno(3:4, "empty", gp = gpar(fill = "#FEB57C"), label = "cDC2")
group_block_anno(5:6, "empty", gp = gpar(fill = "#0DC8CE"), label = "cDC1", label_gp = gpar(fontsize = 10))

dev.off()
