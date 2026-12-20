########################## GSEA MonoMacro #########################
library(escape)
library(gtools)
mmMyAnnot <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/mmMyAnnot.rds")
ES.mmMyAnnot.UCELL <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.mmMyAnnot.UCELL.rds")
ES.mmMyAnnot.ssGSEA <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.mmMyAnnot.ssGSEA.rds")
ES.testzonesubtypefinal.UCELL <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.testzonesubtypefinal.UCELL.rds")

Idents(mmMyAnnot) <- "Annots"
testzonesubtypefinal <- subset(mmMyAnnot, idents = c("CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf"))
unique(testzonesubtypefinal$Annots)
testzonesubtypefinal$Annots <- fct_drop(testzonesubtypefinal$Annots)
unique(testzonesubtypefinal$Annots)

testzonesubtypefinal <- ScaleData(testzonesubtypefinal, features = rownames(testzonesubtypefinal))

#Sanity check for testzonesubtypefinal (presence/absence of NAs)
sum(is.na(testzonesubtypefinal$Disease_Status)) # 0 NA's
names(testzonesubtypefinal@meta.data)

#casewhen the metadata
testzonesubtypefinal@meta.data <- testzonesubtypefinal@meta.data %>%
  dplyr::rename("Disease_Duration" = "Duration") %>%
  mutate(Skin_Score = dplyr::case_when(
    Skin_Score <= 10   ~ "LowSS",
    Skin_Score > 10 & Skin_Score < 20 ~ "InterSS",
    Skin_Score >= 20  ~ "HighSS",),
    Skin_Score = factor(Skin_Score, levels = c("HighSS", "InterSS", "LowSS")),
    
    Autoantibody_Cat = recode(Autoantibody_Cat, 
                              "Neg" = "Negative",
                              "ANA" = "ANA",
                              "ACA" = "ACA",
                              "ACA/Urnp" = "ACA/Urnp",
                              "scl70" = "Scl-70",
                              "RNAPIII" = "RNAPIII"),
    Autoantibody_Cat = factor(Autoantibody_Cat, levels = c("Negative",
                                                           "ANA",
                                                           "ACA",
                                                           "ACA/Urnp",
                                                           "Scl-70",
                                                           "RNAPIII")),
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
    Disease_Subtype = factor(Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc")))

unique(testzonesubtypefinal$Skin_Score)
unique(testzonesubtypefinal$Autoantibody_Cat)
unique(testzonesubtypefinal$Disease_Duration)
unique(testzonesubtypefinal$Disease_Status)
unique(testzonesubtypefinal$Disease_Subtype)



############################################## ESCAPE = GSEA analysis ############################
GS.H <- getGeneSets(species = "Homo sapiens",
                    library = "H")

#UCELL
ES.mmMyAnnot.UCELL <- enrichIt(obj = mmMyAnnot, 
                                   gene.sets = GS.H,
                                   method = "UCell",
                                   groups = 1000, cores = 6,
                                   min.size = 5)
View(ES.mmMyAnnot.UCELL)
mmMyAnnot <- Seurat::AddMetaData(mmMyAnnot, ES.mmMyAnnot.UCELL)
#saveRDS(ES.mmMyAnnot.UCELL, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.mmMyAnnot.UCELL.rds")

#ssGSEA
ES.mmMyAnnot.ssGSEA <- enrichIt(obj = mmMyAnnot, 
                                    gene.sets = GS.H,
                                    method = "ssGSEA",
                                    groups = 1000, cores = 6,
                                    min.size = 5)

View(ES.mmMyAnnot.ssGSEA)
mmMyAnnot <- Seurat::AddMetaData(mmMyAnnot, ES.mmMyAnnot.ssGSEA)
#saveRDS(ES.mmMyAnnot.ssGSEA, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.mmMyAnnot.ssGSEA.rds")


#View mmMyAnnot metadata to check if the appending worked
names(mmMyAnnot@meta.data)

#~#~#~#~#~#~#~#~#~#~#~#~#~ NOW WITHOUT EXTRA CLUSTERS = testzonesubtypefinal #~#~#~#~#~#~#~#~#~#~#~#~#~
library(escape)
GS.H <- getGeneSets(species = "Homo sapiens",
                    library = "H")

#UCELL
ES.testzonesubtypefinal.UCELL <- enrichIt(obj = testzonesubtypefinal, 
                               gene.sets = GS.H,
                               method = "UCell",
                               groups = 1000, cores = 1,
                               min.size = 5)

View(ES.testzonesubtypefinal.UCELL)
#saveRDS(ES.testzonesubtypefinal.UCELL, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/ES.testzonesubtypefinal.UCELL.rds")

#Add in ES.testzonesubtypefinal.UCELL to seurat object metadata
testzonesubtypefinal <- Seurat::AddMetaData(testzonesubtypefinal, ES.testzonesubtypefinal.UCELL)
View(ES.testzonesubtypefinal.UCELL)

#View testzonesubtypefinal metadata to check if the appending worked
names(testzonesubtypefinal@meta.data)












myownStars.pval <- function(p.value) 
{
  unclass(symnum(p.value, corr = FALSE, na = FALSE, cutpoints = c(0, 
                                                                  0.001, 0.01, 0.05, 0.1, 1), symbols = c("***", "**", 
                                                                                                          "*", ".", "n.s ")))
}






all <- ES.testzonesubtypefinal.UCELL
View(all)
#Create list of overall GO terms I think are relevant to SSc
POI <- ES.testzonesubtypefinal.UCELL[c(10,11,14,23,24,25,26,27,44,45,42,35,49)]
#POI <- ES.testzonesubtypefinal.ssGSEA[c(4,5,6,10,12,13,17,19,21,22,36,41,46,7,11,14,23,24,25,26,27,35,42,44,45,49)]
View(POI)
colnames(POI)


# Create GSEA-Cell matrix for GSEAheatmap input
gseamatMM <- testzonesubtypefinal@meta.data[,colnames(POI)] %>% t() #subset testzonesubtypefinal on inflammPath GO terms and transpose
#gseamatMM <- testzonesubtypefinal@meta.data[,colnames(all)] %>% t() #subset testzonesubtypefinal on inflammPath GO terms and transpose

gseamatMM.scaled <- t(apply(gseamatMM, 1, scale))
colnames(gseamatMM.scaled) <- colnames(gseamatMM)
View(gseamatMM.scaled)

#set object for downstream analyses
ES1mm <- t(gseamatMM.scaled) %>% data.frame %>% cbind(Disease_Subtype = testzonesubtypefinal$Disease_Subtype,
                                                      Disease_Status = testzonesubtypefinal$Disease_Status,
                                                      Clusters = testzonesubtypefinal$Annots)
View(ES1mm)


#######################################################################################
#######################################################################################
############## Make Control vs SSc sig comparisons within each cell type ##############
#######################################################################################
#######################################################################################

# #create metadata linking cell barcodes to respective cell type
# sig_metadata <- data.frame(Annots = testzonesubtypefinal$Annots, ES1mm)
# View(sig_metadata)
# dim(sig_metadata)
# dim(ES1mm)

########################################################
##################### CD14+ Mo #########################
########################################################

cd14sig <- ES1mm %>%
  filter(Clusters %in% "CD14+ Monocyte")

View(cd14sig)
dim(ES1mm) #full length
dim(cd14sig) #less cells
unique(cd14sig$Clusters) #only cd14+ Mo's

library(gtools)
cd14sigval <- getSignificance(cd14sig,
                           group = c("Disease_Status"), 
                           gene.sets = names(POI), #POI
                           fit = "Wilcoxon") %>%
  mutate(cd14stars = myownStars.pval(FDR))

View(cd14sigval)
#write.csv(cd14sigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/cd14sig.csv")

#prepare rownames with sig stars
cd14sigstar <- cd14sigval %>%
  select(FDR, cd14stars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, cd14stars))%>%
  column_to_rownames("rn")
View(cd14sigstar)

########################################################
######################### DC ###########################
########################################################

DCsig <- ES1mm %>%
  filter(Clusters %in% "DC")

View(DCsig)
dim(ES1mm) #full length
dim(DCsig) #less cells
unique(DCsig$Clusters) #only DCs

library(gtools)
DCsigval <- getSignificance(DCsig,
                              group = c("Disease_Status"), 
                              gene.sets = names(POI), #POI
                              fit = "Wilcoxon") %>%
  mutate(DCstars = myownStars.pval(FDR))

View(DCsigval)
#write.csv(DCsigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/DCsig.csv")

#prepare rownames with sig stars
DCsigstar <- DCsigval %>%
  select(FDR, DCstars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, DCstars))%>%
  column_to_rownames("rn")
View(DCsigstar)


########################################################
##################### Mf #########################
########################################################

Mfsig <- ES1mm %>%
  filter(Clusters %in% "Mf")

View(Mfsig)
dim(ES1mm) #full length
dim(Mfsig) #less cells
unique(Mfsig$Clusters) #only Mfs

library(gtools)
Mfsigval <- getSignificance(Mfsig,
                              group = c("Disease_Status"), 
                              gene.sets = names(POI), #POI
                              fit = "Wilcoxon") %>%
  mutate(Mfstars = myownStars.pval(FDR))

View(Mfsigval)
#write.csv(Mfsigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/Mfsig.csv")

#prepare rownames with sig stars
Mfsigstar <- Mfsigval %>%
  select(FDR, Mfstars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, Mfstars))%>%
  column_to_rownames("rn")
View(Mfsigstar)



########################################################
##################### CD16+ Mo #########################
########################################################

cd16sig <- ES1mm %>%
  filter(Clusters %in% "CD16+ Monocyte")

View(cd16sig)
dim(ES1mm) #full length
dim(cd16sig) #less cells
unique(cd16sig$Clusters) #only cd16+ Mo's

library(gtools)
cd16sigval <- getSignificance(cd16sig,
                              group = c("Disease_Status"), 
                              gene.sets = names(POI), #POI
                              fit = "Wilcoxon") %>%
  mutate(cd16stars = myownStars.pval(FDR))

View(cd16sigval)
#write.csv(cd16sigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/cd16sig.csv")

#prepare rownames with sig stars
cd16sigstar <- cd16sigval %>%
  select(FDR, cd16stars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, cd16stars))%>%
  column_to_rownames("rn")
View(cd16sigstar)


######################################################################


#Make mega sig value df for supplementary figures
megadf <- cd14sigval %>%
  bind_cols(DCsigval, Mfsigval, cd16sigval)

#write.csv(megadf, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/megadf_significance.csv")
View(megadf)


###############################
######### PREPARE ROW LABS ####
###############################
rowlabs <- rownames(cd16sigval) %>%
  data.frame() %>%
  mutate(correctnames = sub("^HALLMARK_", "", .),
         correctnames = recode(correctnames, 
                               "EPITHELIAL_MESENCHYMAL_TRANSITION" = "EMT",
                               "IL2_STAT5_SIGNALING" = "IL2_STAT5\nSIGNALING",
                               "IL6_JAK_STAT3_SIGNALING" = "IL6_JAK_STAT3\nSIGNALING",
                               "INFLAMMATORY_RESPONSE" = "INFLAMMATORY\nRESPONSE",
                               "INTERFERON_ALPHA_RESPONSE" = "INTERFERON_ALPHA\nRESPONSE",
                               "INTERFERON_GAMMA_RESPONSE" = "INTERFERON_GAMMA\nRESPONSE",
                               "TNFA_SIGNALING_VIA_NFKB" = "TNFA_SIGNALING\nVIA_NFKB",
                               "REACTIVE_OXYGEN_SPECIES_PATHWAY" = "ROS_PATHWAY",
                               "WNT_BETA_CATENIN_SIGNALING" = "WNT_BETA\nCATENIN_SIGNALING"))
  

rowlabs
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# START BUILDING HEATMAP #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 
library(ComplexHeatmap)
library(circlize)
library(viridis)
#Load in color palettes:
z_score_MMDEG <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)


# Create a data frame with the metadata for each sample
metadataMM_GSEA <- data.frame('Disease_Status' = testzonesubtypefinal$Disease_Status,
                       'Disease_Subtype' = factor(testzonesubtypefinal$Disease_Subtype, levels = c("Control", "lcSSc", "dcSSc")),
                       #'Disease_Activity' = testzonesubtypefinal$Skin_Score,
                       'Disease_Duration' = testzonesubtypefinal$Disease_Duration,
                       'Auto_Antibody' = testzonesubtypefinal$Autoantibody_Cat,
                       'Patient_ID' = testzonesubtypefinal$Patient_ID,
                        row.names = rownames(testzonesubtypefinal@meta.data)) #%>%
  # dplyr::mutate(Disease_Activity = dplyr::case_when(
  #                                     Disease_Activity <= 10   ~ "LowSS",
  #                                     Disease_Activity > 10 & Disease_Activity < 20 ~ "InterSS",
  #                                     Disease_Activity >= 20  ~ "HighSS"),
  #               Disease_Activity = factor(Disease_Activity, levels = c("LowSS", "InterSS", "HighSS")))


#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~ PLOTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~
#col_orderMM_GSEA <- with(metadataMM_GSEA, order(Clusters, fct_rev(Disease_Subtype), Disease_Activity))

# Set up the row and column annotations
GSEA_MM_annot_col = HeatmapAnnotation(df = metadataMM_GSEA, which = "column", 
                                   col = list(#Clusters = ColMMDEGs, 
                                              Disease_Status = c("Control" = "#30E3DF", "SSc" = "#f98110"),
                                              Disease_Subtype = c("Control" = "#30E3DF", "lcSSc" = "#FCE22A", "dcSSc" = "#F94A29"),
                                              Disease_Duration = c("NA" = "#001B79", "Early" = "#1640D6", "Intermediate" = "#ED5AB3", "Late" = "#FF90C2"),
                                              Auto_Antibody = c("Negative" = "#423f3f", "ANA" = "#F16745", "ACA" = "#FFC65D", "ACA/Urnp" = "#7BC8A4", "Scl-70" = "#4CC3D9", "RNAPIII" = "#93648D")
                                              ),
                                              #Disease_Activity = c("LowSS" = "#2B3467", "InterSS" = "#BAD7E9", "HighSS" = "#EB455F")
                                   annotation_label = c(Disease_Status = "Group", 
                                                        Disease_Subtype = "SubG",
                                                        Disease_Duration = "DDur",
                                                        Auto_Antibody = "AA",
                                                        Patient_ID = "PtID"),
                                   annotation_name_gp = gpar(fontface="bold", fontsize = 9),
                                   annotation_name_side = "right",
                                   show_legend = FALSE)

HA_top_GSEA = HeatmapAnnotation(empty = anno_empty(border = TRUE, height = unit(5, "mm")),
                           show_legend = FALSE)

split_col_heatmm_GSEA <- data.frame(Clusters = testzonesubtypefinal$Annots, Group = factor(testzonesubtypefinal$Disease_Status, levels = c("Control", "SSc")))

GSEAhtMM <- ComplexHeatmap::Heatmap(gseamatMM.scaled, 
                                  col = colorRamp2(myBreaks, myCol),
                                  cluster_rows = FALSE,
                                  #column_order = rownames(metadataMM[col_orderMM_GSEA,]), #extract cellnames ordered by annotation ordering
                                  cluster_columns = TRUE,
                                  cluster_column_slices = FALSE,
                                  column_split = split_col_heatmm_GSEA,
                                  column_title_rot = 0,
                                  column_title_gp = gpar(fontsize = 0),
                                  column_gap = unit(c(4, 6, 4, 6, 4, 6, 4), "mm"), #for disease status
                                  top_annotation = GSEA_MM_annot_col,
                                  column_labels = rownames(gseamatMM.scaled), #gt_render(rownames(mmMyAnnot@meta.data), padding = unit(c(, 10, 2, 10), "pt")),
                                  show_column_dend = FALSE,
                                  show_column_names = FALSE,
                                  show_heatmap_legend = FALSE,
                                  row_names_gp = gpar(fontsize = 5), #6.5 , fontface = "bold"
                                  row_names_max_width = unit(5, "cm"),
                                  row_labels = rowlabs$correctnames,
                                  use_raster = TRUE)#,
                                  raster_device = "CairoJPEG",
                                  raster_by_magick = TRUE,
                                  raster_magick_filter = "Lanczos")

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

mmlgd7 = Legend(labels = c("Negative", "ANA", "ACA", "ACA/Urnp", "Scl-70", "RNAPIII"),
                legend_gp = gpar(fill = c("#423f3f", "#F16745", "#FFC65D", "#7BC8A4", "#4CC3D9", "#93648D")),
                title = "Auto-Antibody")

mmlgd8 = Legend(labels = c("NA", "Early", "Intermediate", "Late"),
                legend_gp = gpar(fill = c("#001B79", "#1640D6", "#ED5AB3", "#FF90C2")),
                title = "Disease_Duration")
#pack legends
GSEApdMM = packLegend(mmlgd1, mmlgd2, mmlgd4, mmlgd7, mmlgd8, column_gap = unit(5, "mm")) #lgd2 and lgd3 are above in first heatmap

#concatenate heatmap with topannotation
ht_list_GSEA <- HA_top_GSEA %v% GSEAhtMM

#Draw Heatmap with Legends
# ht_opt$ANNOTATION_LEGEND_PADDING = unit(c(-90,-90,-90,-90), "mm")
# ht_opt$HEATMAP_LEGEND_PADDING = unit(c(-140), "mm")
# #ht_opt$COLUMN_ANNO_PADDING = unit(-90, "mm")

png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GSEA/PUBLISH_GSEA_heatmap.png", 
    height = 7.5, #try 7.5
    width = 11, #try 11
    units = "in",
    res = 800)

pdf(
  file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/FINAL_MyeloidDEGs/PUBLISH_GSEA_Heatmap.pdf",
  width = 7.27,  # Reduced width
  height = 5.845  # Half of A4 height
)

draw(ht_list_GSEA,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = TRUE,
     padding = unit(c(2, 2, 2, 10), "mm"), 
     heatmap_legend_list = GSEApdMM, 
     heatmap_legend_side = "right",
     column_title ="Myeloid GSEA SSc vs Controls", 
     column_title_gp = gpar(fontsize = 20))

draw(ht_list_GSEA,
     gap = unit(0, "mm"),
     ht_gap = unit(0, "mm"),
     adjust_annotation_extension = FALSE,
     padding = unit(c(4, 2, 3, 4), "mm"))

group_block_anno(1:2, "empty", gp = gpar(fill = "#Baa9c9"), label = "CD14+ Mo")
group_block_anno(3:4, "empty", gp = gpar(fill = "#3c7942"), label = "DC") 
group_block_anno(5:6, "empty", gp = gpar(fill = "#e2b7b3"), label = "Mf") 
group_block_anno(7:8, "empty", gp = gpar(fill = "#3dbbc7"), label = "CD16+ Mo") #label_gp = gpar(fontsize = 10)

dev.off()

ht_opt(RESET = TRUE)

#########################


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

seekViewport("annotation_empty_1")
loc1 = deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
seekViewport("annotation_empty_3")
loc2 = deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))

seekViewport("annotation_empty_4")
loc3 = deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
seekViewport("annotation_empty_6")
loc4 = deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))

seekViewport("annotation_empty_7")
loc5 = deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
seekViewport("annotation_empty_9")
loc6 = deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))

seekViewport("annotation_empty_10")
loc7 = deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
seekViewport("annotation_empty_12")
loc8 = deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))

seekViewport("global")
grid.rect(loc1$x, (loc1$y), width = loc2$x - loc1$x, height = (loc2$y - loc1$y), 
          just = c("left", "bottom"), gp = gpar(fill = "#FB625C"))
grid.text("CD14+ Mo", x = (loc1$x + loc2$x)*0.5, y = (loc1$y + loc2$y)*0.5)


grid.rect(loc3$x, (loc3$y), width = loc4$x - loc3$x, height = (loc4$y - loc3$y), 
          just = c("left", "bottom"), gp = gpar(fill = "#EBE681"))
grid.text("DC", x = (loc3$x + loc4$x)*0.5, y = (loc3$y + loc4$y)*0.5)


grid.rect(loc5$x, (loc5$y), width = loc6$x - loc5$x, height = (loc6$y - loc5$y), 
          just = c("left", "bottom"), gp = gpar(fill = "#0DC8CE"))
grid.text("Mf", x = (loc5$x + loc6$x)*0.5, y = (loc5$y + loc6$y)*0.5)


grid.rect(loc7$x, (loc7$y), width = loc8$x - loc7$x, height = (loc8$y - loc7$y), 
          just = c("left", "bottom"), gp = gpar(fill = "#9B90F9"))
grid.text("CD16+ Mo", x = (loc7$x + loc8$x)*0.5, y = (loc7$y + loc8$y)*0.5, gp = gpar(fontsize = 10))

dev.off()
