########################## GSEA MonoMacro #########################
library(Seurat)
library(escape)
library(gtools)
library(forcats)
library(tidyr)
library(dplyr)
library(tibble)

LAFmyeloid <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds")
ES.LAFtestzonesubtypefinal.UCELL <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/ES.LAFtestzonesubtypefinal.UCELL.rds")
ES.LAFtestzonesubtypefinal.ssGSEA <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/ES.LAFtestzonesubtypefinal.ssGSEA.rds")
mega_sig_df <- read.csv("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/LAF_megadf_significance_october2026.csv")

unique(LAFmyeloid$Myeloidcell_labs)

# testzonesubtypefinal is the correct object because we take out
# the small cell populations like cycling cells
Idents(LAFmyeloid) <- "Myeloidcell_labs"
testzonesubtypefinal <- subset(
  LAFmyeloid,
  idents = c("M2_Mf", "cDC2", "Inflam_MoDC/Mf", "cDC1", "Mature_DC")
)

unique(testzonesubtypefinal$Myeloidcell_labs)
testzonesubtypefinal$Myeloidcell_labs <- fct_drop(
  testzonesubtypefinal$Myeloidcell_labs
)
unique(testzonesubtypefinal$Myeloidcell_labs)

testzonesubtypefinal <- ScaleData(
  testzonesubtypefinal,
  features = rownames(testzonesubtypefinal)
)

# Sanity check for testzonesubtypefinal (presence/absence of NAs)
sum(is.na(testzonesubtypefinal$Disease_Status))
names(testzonesubtypefinal@meta.data)

table(
  testzonesubtypefinal$Myeloidcell_labs,
  testzonesubtypefinal$Disease_Status
)

##############################################
######## ESCAPE = GSEA analysis ###############
##############################################

GS.H <- getGeneSets(
  species = "Homo sapiens",
  library = "H"
)

# UCELL
ES.LAFtestzonesubtypefinal.UCELL <- enrichIt(
  obj = testzonesubtypefinal,
  gene.sets = GS.H,
  method = "UCell",
  groups = 1000,
  cores = 6,
  min.size = 5
)

View(ES.LAFtestzonesubtypefinal.UCELL)

testzonesubtypefinal <- Seurat::AddMetaData(
  testzonesubtypefinal,
  ES.LAFtestzonesubtypefinal.UCELL
)

# saveRDS(ES.LAFtestzonesubtypefinal.UCELL, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/ES.LAFtestzonesubtypefinal.UCELL.rds")

# ssGSEA
ES.LAFtestzonesubtypefinal.ssGSEA <- enrichIt(
  obj = testzonesubtypefinal,
  gene.sets = GS.H,
  method = "ssGSEA",
  groups = 1000,
  cores = 6,
  min.size = 5
)

View(ES.LAFtestzonesubtypefinal.ssGSEA)

# testzonesubtypefinal <- Seurat::AddMetaData(testzonesubtypefinal, ES.LAFtestzonesubtypefinal.ssGSEA)
# saveRDS(ES.LAFtestzonesubtypefinal.ssGSEA, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/ES.LAFtestzonesubtypefinal.ssGSEA.rds")

# View metadata to check if the appending worked
names(testzonesubtypefinal@meta.data)

# Function for p valuing
myownStars.pval <- function(p.value) {
  dplyr::case_when(
    is.na(p.value)   ~ NA_character_,
    p.value <= 0.001 ~ "***",
    p.value <= 0.01  ~ "**",
    p.value <= 0.05  ~ "*",
    TRUE            ~ "ns"
  )
}

all <- ES.LAFtestzonesubtypefinal.UCELL
View(all)

# Create list of overall GO terms I think are relevant to SSc
POI <- ES.LAFtestzonesubtypefinal.UCELL[
  c(10, 11, 14, 23, 24, 25, 26, 27, 44, 45, 42, 35, 49)
]

# POI <- ES.testzonesubtypefinal.ssGSEA[c(4,5,6,10,12,13,17,19,21,22,36,41,46,7,11,14,23,24,25,26,27,35,42,44,45,49)]

View(POI)
names(POI)

# Create GSEA-Cell matrix for GSEAheatmap input
# Check and align cells to the Seurat metadata
cell_order <- rownames(testzonesubtypefinal@meta.data)

stopifnot(
  !anyDuplicated(rownames(POI)),
  all(cell_order %in% rownames(POI))
)

# Pathways as rows; cells as columns
gseamatMM <- t(as.matrix(POI[cell_order, , drop = FALSE]))

gseamatMM.scaled <- t(apply(gseamatMM, 1, scale))
colnames(gseamatMM.scaled) <- colnames(gseamatMM)

View(gseamatMM.scaled)

# Set object for downstream analyses
ES1mm <- t(gseamatMM.scaled) %>%
  data.frame() %>%
  cbind(
    Disease_Status = testzonesubtypefinal$Disease_Status,
    Clusters = testzonesubtypefinal$Myeloidcell_labs
  )

View(ES1mm)

#######################################################################################
############## Make Control vs SSc sig comparisons within each cell type ##############
#######################################################################################

########################################################
##################### M2_Mf ############################
########################################################

M2_Mf <- ES1mm %>%
  filter(Clusters %in% "M2_Mf")

View(M2_Mf)
dim(ES1mm)
dim(M2_Mf)
unique(M2_Mf$Clusters)

library(gtools)

getSignificance_Wilcoxon <- function(enriched, group, gene.sets) {
  
  group_var <- group[1]
  
  results <- lapply(
    gene.sets,
    function(gs) {
      
      dat <- enriched[, c(group_var, gs), drop = FALSE]
      colnames(dat) <- c("Group", "Score")
      
      dat <- dat[
        !is.na(dat$Group) & !is.na(dat$Score),
        ,
        drop = FALSE
      ]
      
      dat$Group <- droplevels(factor(dat$Group))
      
      if (nlevels(dat$Group) != 2) {
        return(
          data.frame(
            GeneSet = gs,
            Statistic = NA_real_,
            P.value = NA_real_
          )
        )
      }
      
      test <- wilcox.test(
        Score ~ Group,
        data = dat,
        exact = FALSE
      )
      
      data.frame(
        GeneSet = gs,
        Statistic = unname(test$statistic),
        P.value = test$p.value
      )
    }
  )
  
  results <- dplyr::bind_rows(results)
  
  results$FDR <- p.adjust(
    results$P.value,
    method = "BH"
  )
  
  results
}

M2_Mf_sigval <- getSignificance_Wilcoxon(
  enriched = M2_Mf,
  group = c("Disease_Status"),
  gene.sets = colnames(POI)
) %>%
  mutate(M2_Mfstars = myownStars.pval(FDR))

View(M2_Mf_sigval)

# write.csv(M2_Mf_sigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/M2_Mfsigval.csv")

# Prepare rownames with sig stars
M2_Mf_sigstar <- M2_Mf_sigval %>%
  select(FDR, M2_Mfstars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, M2_Mfstars)) %>%
  column_to_rownames("rn")

View(M2_Mf_sigstar)

########################################################
######################### cDC2 #########################
########################################################

cDC2sig <- ES1mm %>%
  filter(Clusters %in% "cDC2")

View(cDC2sig)
dim(ES1mm)
dim(cDC2sig)
unique(cDC2sig$Clusters)

library(gtools)

cDC2sigval <- getSignificance_Wilcoxon(
  enriched = cDC2sig,
  group = c("Disease_Status"),
  gene.sets = names(POI)
) %>%
  mutate(cDC2stars = myownStars.pval(FDR))

View(cDC2sigval)

# write.csv(cDC2sigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/cDC2sigval.csv")

# Prepare rownames with sig stars
cDC2sigstar <- cDC2sigval %>%
  select(FDR, cDC2stars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, cDC2stars)) %>%
  column_to_rownames("rn")

View(cDC2sigstar)

########################################################
######################### cDC1 #########################
########################################################

cDC1sig <- ES1mm %>%
  filter(Clusters %in% "cDC1")

View(cDC1sig)
dim(ES1mm)
dim(cDC1sig)
unique(cDC1sig$Clusters)

library(gtools)

cDC1sigval <- getSignificance_Wilcoxon(
  enriched = cDC1sig,
  group = c("Disease_Status"),
  gene.sets = names(POI)
) %>%
  mutate(cDC1stars = myownStars.pval(FDR))

View(cDC1sigval)

# write.csv(cDC1sigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/cDC1sigval.csv")

# Prepare rownames with sig stars
cDC1sigstar <- cDC1sigval %>%
  select(FDR, cDC1stars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, cDC1stars)) %>%
  column_to_rownames("rn")

View(cDC1sigstar)

########################################################
####################### matureDC #######################
########################################################

matureDCsig <- ES1mm %>%
  filter(Clusters %in% "Mature_DC")

View(matureDCsig)
dim(ES1mm)
dim(matureDCsig)
unique(matureDCsig$Clusters)

library(gtools)

matureDCsigval <- getSignificance_Wilcoxon(
  enriched = matureDCsig,
  group = c("Disease_Status"),
  gene.sets = names(POI)
) %>%
  mutate(matureDCstars = myownStars.pval(FDR))

View(matureDCsigval)

# write.csv(matureDCsigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/matureDCsigval.csv")

# Prepare rownames with sig stars
matureDCsigstar <- matureDCsigval %>%
  select(FDR, matureDCstars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, matureDCstars)) %>%
  column_to_rownames("rn")

View(matureDCsigstar)

########################################################
################### Inflam_MoDC/Mf #####################
########################################################

Inflam_Mfsig <- ES1mm %>%
  filter(Clusters %in% "Inflam_MoDC/Mf")

View(Inflam_Mfsig)
dim(ES1mm)
dim(Inflam_Mfsig)
unique(Inflam_Mfsig$Clusters)

library(gtools)

Inflam_Mfsigval <- getSignificance_Wilcoxon(
  enriched = Inflam_Mfsig,
  group = c("Disease_Status"),
  gene.sets = names(POI)
) %>%
  mutate(Inflam_Mfstars = myownStars.pval(FDR))

View(Inflam_Mfsigval)

# write.csv(Inflam_Mfsigval, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/GSEA/Inflam_Mfsigval.csv")

# Prepare rownames with sig stars
Inflam_Mfsigstar <- Inflam_Mfsigval %>%
  select(FDR, Inflam_Mfstars) %>%
  rownames_to_column(var = "rn") %>%
  mutate(labs = paste(rn, Inflam_Mfstars)) %>%
  column_to_rownames("rn")

View(Inflam_Mfsigstar)

######################################################################

# Add a new column to each dataframe before stacking
M2_Mf_sigval$Cluster <- "M2_Mf"
cDC2sigval$Cluster <- "cDC2"
Inflam_Mfsigval$Cluster <- "Inflam_Mf"
cDC1sigval$Cluster <- "cDC1"
matureDCsigval$Cluster <- "Mature_DC"

# Make mega sig value df for supplementary figures
mega_sig_df <- M2_Mf_sigval %>%
  bind_cols(cDC2sigval, Inflam_Mfsigval, cDC1sigval, matureDCsigval)

#write.csv(mega_sig_df, file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/LAF_megadf_significance_october2026.csv")

View(mega_sig_df)
colnames(mega_sig_df)

# Cluster names in the order they appear in the significance table
cluster_names <- c("M2_Mf", "cDC2", "Inflam_Mf", "cDC1", "matureDC")

extract_significance <- function(df, cluster, stars_column) {
  
  # Support pathway names stored either in GeneSet or row names
  pathway <- if ("GeneSet" %in% names(df)) {
    df$GeneSet
  } else {
    rownames(df)
  }
  
  result <- data.frame(
    Pathway = pathway,
    FDR = df$FDR,
    Stars = df[[stars_column]],
    check.names = FALSE
  )
  
  names(result)[2:3] <- c(
    paste0("FDR_", cluster),
    stars_column
  )
  
  result
}

filt_mega_sig_df <- list(
  extract_significance(M2_Mf_sigval, "M2_Mf", "M2_Mfstars"),
  extract_significance(cDC2sigval, "cDC2", "cDC2stars"),
  extract_significance(Inflam_Mfsigval, "Inflam_Mf", "Inflam_Mfstars"),
  extract_significance(cDC1sigval, "cDC1", "cDC1stars"),
  extract_significance(matureDCsigval, "matureDC", "matureDCstars")
) %>%
  Reduce(function(x, y) dplyr::full_join(x, y, by = "Pathway"), .) %>%
  mutate(
    Pathway = sub("^HALLMARK_", "", Pathway),
    Pathway = recode(
      Pathway,
      "EPITHELIAL_MESENCHYMAL_TRANSITION" = "EMT",
      "IL2_STAT5_SIGNALING" = "IL2_STAT5\nSIGNALING",
      "IL6_JAK_STAT3_SIGNALING" = "IL6_JAK_STAT3\nSIGNALING",
      "INFLAMMATORY_RESPONSE" = "INFLAMMATORY\nRESPONSE",
      "INTERFERON_ALPHA_RESPONSE" = "INTERFERON_ALPHA\nRESPONSE",
      "INTERFERON_GAMMA_RESPONSE" = "INTERFERON_GAMMA\nRESPONSE",
      "TNFA_SIGNALING_VIA_NFKB" = "TNFA_SIGNALING\nVIA_NFKB",
      "REACTIVE_OXYGEN_SPECIES_PATHWAY" = "ROS_PATHWAY",
      "WNT_BETA_CATENIN_SIGNALING" = "WNT_BETA\nCATENIN_SIGNALING"
    )
  ) %>%
  column_to_rownames("Pathway")

View(filt_mega_sig_df)

#write.csv(filt_mega_sig_df, file = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/LAF_filt_megadf_significance_october2026.csv")

###############################
######## PREPARE ROW LABS ######
###############################

rowlabs <- rownames(filt_mega_sig_df)
rowlabs

######################################################################
###################### START BUILDING HEATMAP ########################
######################################################################

library(ComplexHeatmap)
library(GetoptLong)
library(grid)

# Define the grouped-header helper before plotting
group_block_anno <- function(
    group,
    empty_anno,
    gp = gpar(),
    label = NULL,
    label_gp = gpar()
) {
  
  seekViewport(qq("annotation_@{empty_anno}_@{min(group)}"))
  loc1 <- deviceLoc(x = unit(0, "npc"), y = unit(0, "npc"))
  
  seekViewport(qq("annotation_@{empty_anno}_@{max(group)}"))
  loc2 <- deviceLoc(x = unit(1, "npc"), y = unit(1, "npc"))
  
  seekViewport("global")
  
  grid.rect(
    loc1$x,
    loc1$y,
    width = loc2$x - loc1$x,
    height = loc2$y - loc1$y,
    just = c("left", "bottom"),
    gp = gp
  )
  
  if (!is.null(label)) {
    grid.text(
      label,
      x = (loc1$x + loc2$x) * 0.5,
      y = (loc1$y + loc2$y) * 0.5,
      gp = label_gp
    )
  }
}

# Significance labels between Control and SSc within each cell type
add_gsea_significance <- function(
    drawn_heatmap,
    heatmap_name,
    score_matrix,
    column_groups,
    significance_df,
    gap_mm = 4,
    fontsize = 8
) {
  
  star_columns <- c(
    "M2_Mf"          = "M2_Mfstars",
    "cDC2"           = "cDC2stars",
    "Inflam_MoDC/Mf" = "Inflam_Mfstars",
    "cDC1"           = "cDC1stars",
    "Mature_DC"      = "matureDCstars"
  )
  
  pathway_ids <- significance_df[["GeneSet...1"]]
  
  ii <- match(rownames(score_matrix), pathway_ids)
  
  stopifnot(
    !anyNA(ii),
    !anyDuplicated(pathway_ids),
    all(star_columns %in% names(significance_df))
  )
  
  labels <- as.matrix(
    significance_df[ii, unname(star_columns), drop = FALSE]
  )
  
  labels[] <- trimws(labels)
  colnames(labels) <- names(star_columns)
  
  labels[labels %in% c("n.s", "n.s.", "ns", ".")] <- "ns"
  
  stopifnot(
    !anyNA(labels),
    all(labels %in% c("*", "**", "***", "ns"))
  )
  
  # Measure text on the current output device.
  # Leave 0.4 mm clearance on each side.
  grid::pushViewport(
    grid::viewport(gp = grid::gpar(fontsize = fontsize))
  )
  
  label_width <- max(
    grid::convertWidth(
      grid::stringWidth(c("***", "ns")),
      "mm",
      valueOnly = TRUE
    )
  )
  
  grid::popViewport()
  
  fitted_fontsize <- fontsize * min(
    1,
    (gap_mm - 0.8) / label_width
  )
  
  orders <- ComplexHeatmap::column_order(
    drawn_heatmap,
    name = heatmap_name
  )
  
  rows <- unlist(
    ComplexHeatmap::row_order(
      drawn_heatmap,
      name = heatmap_name
    ),
    use.names = FALSE
  )
  
  for (s in seq_along(orders)) {
    
    jj <- orders[[s]]
    ct <- as.character(column_groups$Clusters[jj[1]])
    status <- as.character(column_groups$Group[jj[1]])
    
    stopifnot(
      length(unique(column_groups$Clusters[jj])) == 1,
      length(unique(column_groups$Group[jj])) == 1
    )
    
    if (status == "Control" && ct %in% colnames(labels)) {
      
      stopifnot(s < length(orders))
      next_j <- orders[[s + 1]][1]
      
      stopifnot(
        as.character(column_groups$Clusters[next_j]) == ct,
        as.character(column_groups$Group[next_j]) == "SSc"
      )
      
      ComplexHeatmap::decorate_heatmap_body(
        heatmap_name,
        {
          grid::pushViewport(grid::viewport(clip = "off"))
          
          grid::grid.text(
            labels[rows, ct],
            x = grid::unit(1, "npc") +
              grid::unit(gap_mm / 2, "mm"),
            y = grid::unit(
              (length(rows) - seq_along(rows) + 0.5) /
                length(rows),
              "npc"
            ),
            gp = grid::gpar(
              col = "black",
              fontsize = fitted_fontsize
            )
          )
          
          grid::popViewport()
        },
        column_slice = s
      )
    }
  }
  
  invisible(NULL)
}

library(ComplexHeatmap)
library(circlize)
library(viridis)

# Load in color palettes
z_score_MMDEG <- colorRamp2(
  c(-2, -1, 0, 1, 2),
  viridis(20)[c(1, 3, 5, 13, 20)]
)

myCol <- colorRampPalette(c("dodgerblue", "black", "yellow"))(50)
myBreaks <- seq(-2, 2, length.out = 50)

LAF_ColMMDEGs <- c(
  "M2_Mf" = "#38D3A1",
  "cDC2" = "#FEB57C",
  "Inflam_MoDC/Mf" = "#F88379",
  "cDC1" = "#0DC8CE",
  "Mature_DC" = "#b8a9e6"
)

ptcol <- c(
  "#fdfdfd", "#1d1d1d", "#ebce2b", "#702c8c", "#db6917", "#96cde6",
  "#ba1c30", "#c0bd7f", "#7f7e80", "#5fa641", "#d485b2", "#4277b6",
  "#df8461", "#463397", "#e1a11a", "#91218c", "#e8e948", "#7e1510",
  "#92ae31", "#6f340d", "#d32b1e", "#2b3514"
)

patient_colors <- setNames(
  ptcol,
  unique(testzonesubtypefinal$SimpName)
)

# Check colors against cell number per disease status
table(
  testzonesubtypefinal$Myeloidcell_labs,
  testzonesubtypefinal$Disease_Status
)

# Create a data frame with the metadata for each sample
metadataMM_GSEA <- data.frame(
  # 'Clusters' = testzonesubtypefinal$Myeloidcell_labs,
  "Disease_Status" = testzonesubtypefinal$Disease_Status,
  "Patient_ID" = testzonesubtypefinal$SimpName,
  row.names = rownames(testzonesubtypefinal@meta.data)
)

################################ PLOTS ################################

# Set up the row and column annotations
GSEA_MM_annot_col <- HeatmapAnnotation(
  df = metadataMM_GSEA,
  which = "column",
  col = list(
    # Clusters = LAF_ColMMDEGs,
    Disease_Status = c(
      "Control" = "#30E3DF",
      "SSc" = "#f98110"
    ),
    Patient_ID = patient_colors
  ),
  annotation_label = c(
    # Clusters = "Clusters",
    Disease_Status = "Group",
    Patient_ID = "PtID"
  ),
  annotation_name_gp = gpar(fontface = "bold", fontsize = 9),
  annotation_name_side = "right",
  show_legend = FALSE
)

HA_top_GSEA <- HeatmapAnnotation(
  empty = anno_empty(
    border = TRUE,
    height = unit(5, "mm")
  ),
  show_legend = FALSE
)

split_col_heatmm_GSEA <- data.frame(
  Clusters = testzonesubtypefinal$Myeloidcell_labs,
  Group = factor(
    testzonesubtypefinal$Disease_Status,
    levels = c("Control", "SSc")
  )
)

GSEAhtMM <- ComplexHeatmap::Heatmap(
  gseamatMM.scaled,
  col = colorRamp2(myBreaks, myCol),
  cluster_rows = FALSE,
  # column_order = rownames(metadataMM[col_orderMM_GSEA,]),
  cluster_columns = TRUE,
  cluster_column_slices = FALSE,
  column_split = split_col_heatmm_GSEA,
  column_title_rot = 0,
  column_title_gp = gpar(fontsize = 0),
  column_gap = unit(c(4, 7, 4, 7, 4, 7, 4, 7, 4), "mm"),
  top_annotation = GSEA_MM_annot_col,
  column_labels = colnames(gseamatMM.scaled),
  show_column_dend = FALSE,
  show_column_names = FALSE,
  show_heatmap_legend = FALSE,
  row_names_gp = gpar(fontsize = 6.5),
  row_names_max_width = unit(5, "cm"),
  row_labels = rowlabs,
  use_raster = FALSE
)

# Create Legends
mmlgd1 <- Legend(
  col_fun = colorRamp2(myBreaks, myCol),
  title = "Z-Score"
)

mmlgd2 <- Legend(
  labels = levels(split_col_heatmm_GSEA$Clusters),
  legend_gp = gpar(fill = LAF_ColMMDEGs),
  title = "Clusters"
)

mmlgd3 <- Legend(
  legend_gp = gpar(fill = c("#30E3DF", "#f98110")),
  labels = c("Control", "SSc"),
  at = c("Control", "SSc"),
  title = "Disease Status"
)

# Pack legends
GSEApdMM <- packLegend(
  mmlgd1,
  mmlgd2,
  mmlgd3,
  column_gap = unit(5, "mm")
)

# Concatenate heatmap with top annotation
ht_list_GSEA <- HA_top_GSEA %v% GSEAhtMM

# Check colors against cell number per disease status
table(
  testzonesubtypefinal$Myeloidcell_labs,
  testzonesubtypefinal$Disease_Status
)

# Draw heatmap, grouped headers, and significance labels together
render_laf_gsea <- function() {
  
  ht_drawn <- draw(
    ht_list_GSEA,
    gap = unit(0, "mm"),
    ht_gap = unit(0, "mm"),
    adjust_annotation_extension = FALSE,
    padding = unit(c(4, 2, 3, 4), "mm"),
    heatmap_legend_list = GSEApdMM,
    heatmap_legend_side = "right",
    column_title = NULL
  )
  
  group_block_anno(1:2, "empty",gp = gpar(fill = "#38D3A1"),label = "M2_Mf")
  group_block_anno(3:4, "empty",gp = gpar(fill = "#FEB57C"),label = "cDC2")
  group_block_anno(5:6, "empty",gp = gpar(fill = "#F88379"),label = "Inflam\nMoDC/Mf",label_gp = gpar(fontsize = 6.5))
  group_block_anno(7:8, "empty",gp = gpar(fill = "#0DC8CE"),label = "cDC1",label_gp = gpar(fontsize = 7.5))
  group_block_anno(9:10, "empty",gp = gpar(fill = "#b8a9e6"),label = "mDC",label_gp = gpar(fontsize = 7))
  add_gsea_significance(
    drawn_heatmap = ht_drawn,
    heatmap_name = GSEAhtMM@name,
    score_matrix = gseamatMM.scaled,
    column_groups = split_col_heatmm_GSEA,
    significance_df = mega_sig_df,
    gap_mm = 4,
    fontsize = 8
  )
  
  invisible(ht_drawn)
}

# Export each format separately, including headers and significance labels
laf_gsea_output <- "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/LAFYATIS/November_2024/GSEA/Final_LAF_GSEA_with_stars_ns"

pdf(
  file = paste0(laf_gsea_output, ".pdf"),
  width = 11,
  height = 7.5
)

tryCatch(
  render_laf_gsea(),
  finally = dev.off()
)

png(
  filename = paste0(laf_gsea_output, ".png"),
  height = 7.5,
  width = 11,
  units = "in",
  res = 800
)

tryCatch(
  render_laf_gsea(),
  finally = dev.off()
)

