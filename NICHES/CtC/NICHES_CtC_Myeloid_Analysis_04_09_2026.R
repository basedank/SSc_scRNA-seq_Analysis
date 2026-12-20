#Libraries
library(dplyr)
library(tidyr)
library(tibble)
library(Seurat)
library(ComplexHeatmap)
library(NICHES)
library(ggpattern)
library(ggplot2)
library(dplyr)
library(ggh4x)
library(grid)
library(ggfittext)

#Set directory
setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS")

#Load in files
cell.to.cell <- readRDS("SSH_old_R_cell.to.cell_PatientImputed_PatientSplit_03_09_2026.rds")
temp <- readRDS("SSH_old_R_temp_CellToCell_MyeloidAnalysis_03_09_2026.rds")
CtC.markers <- readRDS(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_LIST_CtC.markers_DiseaseStatus_PatientImputed_tempSplit_ReceivingCell_03_09_2026.rds")
CtC.mark.df <- read.csv(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_NICHES_CtC.mark.df_SSc_vs_Ctrl_DEGs_Sending&Receiving_Cell_03_09_2026.csv")
CtC.perturb <- read.csv(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_PUBLISH_CtC.perturb_03_09_2026.csv")




####################################################################
##                       1st time pipeline:                       ##
##         Run this to generate required files for plotting       ##
####################################################################

temp <- cell.to.cell
##this is the cell to cell assay
View(temp@meta.data)

#Prepare the object for the DE testing of L-R signaling. Here, since we're doing cell to cell, we want to look at the 
#DE L-R between SSc and Control WITHIN EACH UNIQUE CELL-TO-CELL combination (ex: macrophage-dendritic cell)
temp
#So, first step is we gotta split celltocell object (temp) into a list of seurat objects containing each a unique cell-cell combination
Idents(temp) <- "Clustlabs"

#check and join layers if many because of Seurat v5
#Layers(temp[["CellToCell"]])
#temp <- JoinLayers(temp, assay = "CellToCell")
#Layers(temp[["CellToCell"]])

CtClist <- SplitObject(temp, split.by = "SendingType")

CtClist2 <- list()

#nested for loop for further splitting by receiving type
for(i in 1:length(CtClist)) {
  print(names(CtClist[i]))
  CtClisttemp <- SplitObject(CtClist[[i]], split.by = "ReceivingType")
  
  for(j in 1:length(CtClisttemp)) {
    CtClist2[[paste0(names(CtClist[i]), "—", names(CtClisttemp[j]))]] <- CtClisttemp[[j]]
  }
  
}
length(CtClist2) #max should be 729 objects (27 cell types x 27 cell types). # (imputed patient split object) it's 696 (perhaps some cell types didn't get crossed with others)
#new = here it is 729, perhaps imputing the global object saves this...



#lets find the Differentially-expressed L-R between SSc and Control for each unique cell-cell combination
#don't forget to note the cell class of each one!!

CtC.markers <- list()

set.seed(1234)
for(i in 1:length(CtClist2)) {
  Idents(CtClist2[[i]]) <- "Disease_Status.Sending"
  print(names(CtClist2[i]))
  
  type_names <- strsplit(names(CtClist2[i]), "—")[[1]]
  sending_type <- type_names[1]
  receiving_type <- type_names[2]
  
  tempmarker <- FindAllMarkers(CtClist2[[i]], #FindAllMarkers
                               only.pos = TRUE, #TRUE 
                               min.pct = 0.1,  #tune it down to 0.1 on StC or CtC
                               logfc.threshold = 0.1, #tune it down to 0.01 on StC or CtC
                               slot = "data",
  )
  if(nrow(tempmarker) > 0) {
    tempmarker$ratio <- tempmarker$pct.1/tempmarker$pct.2
    tempmarker["CellType.joint"] <- names(CtClist2[i])
    tempmarker["SendingType"] <- sending_type
    tempmarker["ReceivingType"] <- receiving_type
    
    CtC.markers[[i]] <- tempmarker
  } else {
    print("No DE genes identified")
  }
}

CtC.markers[[1]]
saveRDS(CtC.markers, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_LIST_CtC.markers_DiseaseStatus_PatientImputed_tempSplit_ReceivingCell_03_09_2026.rds")

View(CtC.markers[[1]])

#prep cell class dataframe
cellclasslkupSending <- data.frame("SendingType" = temp$SendingType, "CellClassSending" = temp$CellClass.Sending) %>%
  rownames_to_column("rn") %>%
  dplyr::select(SendingType, CellClassSending) %>%
  distinct(SendingType, .keep_all = TRUE) %>%
  group_by(CellClassSending) %>%
  arrange(.by_group = TRUE) %>%
  ungroup()
View(cellclasslkupSending)


cellclasslkupReceiving <- data.frame("ReceivingType" = temp$ReceivingType, "CellClassReceiving" = temp$CellClass.Receiving) %>%
  rownames_to_column("rn") %>%
  dplyr::select(ReceivingType, CellClassReceiving) %>%
  distinct(ReceivingType, .keep_all = TRUE) %>%
  group_by(CellClassReceiving) %>%
  arrange(.by_group = TRUE) %>%
  ungroup()
View(cellclasslkupReceiving)




#combine CtC.markers into single data frame
CtC.mark.df <- bind_rows(CtC.markers, .id = "OriginalListElement") %>%
  mutate(LigRecept = gene) %>%
  tibble::rownames_to_column("RowName") %>%
  dplyr::select(-RowName) %>%
  #dplyr::distinct(gene, .keep_all = TRUE) %>%
  #column_to_rownames("gene") %>%
  inner_join(cellclasslkupSending) %>%
  inner_join(cellclasslkupReceiving) %>%
  select(p_val, avg_log2FC, pct.1, pct.2, ratio, p_val_adj, LigRecept, 
         Disease_Status = cluster, CellType.joint, SendingType, ReceivingType, CellClassSending, CellClassReceiving, OriginalListElement) %>%
  filter(p_val_adj < 0.05) %>%
  group_by(CellType.joint) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  ungroup()
dim(CtC.mark.df)
View(CtC.mark.df)


write.csv(CtC.mark.df, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_NICHES_CtC.mark.df_SSc_vs_Ctrl_DEGs_Sending&Receiving_Cell_03_09_2026.csv")

saveRDS(temp, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_temp_CellToCell_MyeloidAnalysis_03_09_2026.rds")


#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#         Step 2: Create final dataframes for plotting              #@#@#@#@#@##@#@#@#@#
#@#@#@#@#@#         Global L-R myeloid cell to cell perturbation              #@#@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                        #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 

#First create sending CtC dataframe
CtC.perturb.sending <- CtC.mark.df %>%
  group_by(SendingType, CellClassReceiving, Disease_Status) %>%
  summarize(Number_of_LR = n()) %>%
  filter(SendingType %in% c("CD14+ Mo", "DC", "Mf", "CD16+ Mo")) %>%
  mutate(SendingType = factor(SendingType, levels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo")),
         Myeloid_Status = "Sending") %>%
  arrange(,.by_group = TRUE) %>%
  ungroup() %>%
  mutate(Number_of_LR = ifelse(Disease_Status == "Control", -Number_of_LR, Number_of_LR)) %>%
  rename("CellType" = SendingType,
         "CellClass" = CellClassReceiving)
CtC.perturb.sending
View(CtC.perturb.sending)

#Now create receiving CtC dataframe
CtC.perturb.receiving <- CtC.mark.df %>%
  group_by(ReceivingType, CellClassSending, Disease_Status) %>%
  summarize(Number_of_LR = n()) %>%
  mutate(ReceivingType = factor(ReceivingType, levels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo")),
         Myeloid_Status = "Receiving") %>%
  filter(ReceivingType %in% c("CD14+ Mo", "DC", "Mf", "CD16+ Mo")) %>%
  arrange(,.by_group = TRUE) %>%
  ungroup() %>%
  mutate(Number_of_LR = ifelse(Disease_Status == "Control", -Number_of_LR, Number_of_LR)) %>%
  rename("CellType" = ReceivingType,
         "CellClass" = CellClassSending)
CtC.perturb.receiving
View(CtC.perturb.receiving)

#combine the two dataframes
CtC.perturb <- CtC.perturb.sending %>%
  rbind(CtC.perturb.receiving) %>%
  group_by(CellType, CellClass, Myeloid_Status, Disease_Status) %>%
  arrange(,.by_group = TRUE) %>%
  ungroup() %>%
  select(CellType, CellClass, Myeloid_Status, Disease_Status, Number_of_LR)
CtC.perturb
View(CtC.perturb)


####################################################################
##                       Plotting time                            ##
##                                                                ##
####################################################################


# ============================================================
# 1. FINALIZE PLOTTING VARIABLES
# ============================================================

CtC.perturb <- CtC.perturb.sending %>%
  rbind(CtC.perturb.receiving) %>%
  mutate(
    CellType = factor(
      CellType,
      levels = c(
        "CD14+ Mo",
        "DC",
        "Mf",
        "CD16+ Mo"
      ),
      labels = c(
        "CD14+ Monocyte",
        "Dendritic Cell",
        "Macrophage",
        "CD16+ Monocyte"
      )
    ),
    
    CellClass = factor(
      CellClass,
      levels = c(
        "Epithelium",
        "Endothelium",
        "Mesenchyme",
        "Immune"
      )
    ),
    
    # Sending FIRST, Receiving SECOND
    Myeloid_Status = factor(
      Myeloid_Status,
      levels = c(
        "Sending",
        "Receiving"
      )
    ),
    
    SSc_direction = factor(
      ifelse(
        Disease_Status == "SSc",
        "Increased in SSc",
        "Decreased in SSc"
      ),
      levels = c(
        "Increased in SSc",
        "Decreased in SSc"
      )
    )
  )

CtC.perturb
# ============================================================
# 2. DEFINE BAR/DODGE GEOMETRY
#
# ============================================================

CtC_dodge_width <- 0.9

CtC_pd <- position_dodge(
  width = CtC_dodge_width,
  preserve = "single"
)

# Brackets span the same width occupied by the four
# CellClass bars within Sending or Receiving.
CtC_bracket_halfwidth <- CtC_dodge_width / 2


# ============================================================
# 3. DYNAMIC ANNOTATION SPACING
# ============================================================

CtC_max_abs_LR <- max(
  abs(CtC.perturb$Number_of_LR),
  na.rm = TRUE
)

# Base spacing unit scales with the CtC dataset.
CtC_annotation_unit <- max(
  10,
  0.03 * CtC_max_abs_LR
)

CtC_bracket_gap <- CtC_annotation_unit

CtC_bracket_tick <- CtC_annotation_unit * 0.45

CtC_subtotal_label_gap <- CtC_annotation_unit * 0.70

# Larger gap separating the overall totals
# from the Sending/Receiving subtotal annotations.
CtC_overall_total_gap <- CtC_annotation_unit * 2.0

# Space outside the overall totals before the plot border.
CtC_outer_plot_pad <- CtC_annotation_unit * 1.3


# ============================================================
# 4. FIND EXTREME BARS WITHIN EACH CELL-TYPE FACET
# ============================================================

CtC_facet_edges <- CtC.perturb %>%
  group_by(CellType) %>%
  summarise(
    
    pos_edge = max(
      c(
        0,
        Number_of_LR[
          Number_of_LR > 0
        ]
      ),
      na.rm = TRUE
    ),
    
    neg_edge = min(
      c(
        0,
        Number_of_LR[
          Number_of_LR < 0
        ]
      ),
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# ============================================================
# 5. SENDING / RECEIVING SUBTOTALS
#
# Sum across the four CellClass bars separately for
# Sending and Receiving.
# ============================================================

CtC_SR_totals <- CtC.perturb %>%
  group_by(
    CellType,
    Myeloid_Status,
    SSc_direction
  ) %>%
  
  summarise(
    total = sum(
      abs(Number_of_LR),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  
  left_join(
    CtC_facet_edges,
    by = "CellType"
  ) %>%
  
  mutate(
    
    # --------------------------------------------------------
    # Explicit x coordinates
    #
    # Sending   = 1
    # Receiving = 2
    # --------------------------------------------------------
    
    x_center = case_when(
      Myeloid_Status == "Sending" ~ 1,
      Myeloid_Status == "Receiving" ~ 2
    ),
    
    x_left =
      x_center -
      CtC_bracket_halfwidth,
    
    x_right =
      x_center +
      CtC_bracket_halfwidth,
    
    # --------------------------------------------------------
    # Brackets sit just beyond the most extreme bar
    # within each facet.
    # --------------------------------------------------------
    
    y_bracket = ifelse(
      SSc_direction == "Increased in SSc",
      pos_edge + CtC_bracket_gap,
      neg_edge - CtC_bracket_gap
    ),
    
    # Bracket tips point inward toward the bars.
    y_tick = ifelse(
      SSc_direction == "Increased in SSc",
      y_bracket - CtC_bracket_tick,
      y_bracket + CtC_bracket_tick
    ),
    
    # n= subtotal label just outside each bracket.
    y_label = ifelse(
      SSc_direction == "Increased in SSc",
      y_bracket + CtC_subtotal_label_gap,
      y_bracket - CtC_subtotal_label_gap
    ),
    
    label = paste0(
      "n=",
      total
    )
  )


# ============================================================
# 6. OVERALL CELL-TYPE TOTALS
#
# Sending + Receiving combined.
#
# The overall totals share a common vertical position
# across all four CellType facets.
# ============================================================

CtC_overall_top_y <- max(
  CtC_SR_totals$y_label[
    CtC_SR_totals$SSc_direction ==
      "Increased in SSc"
  ],
  na.rm = TRUE
) + CtC_overall_total_gap


CtC_overall_bottom_y <- min(
  CtC_SR_totals$y_label[
    CtC_SR_totals$SSc_direction ==
      "Decreased in SSc"
  ],
  na.rm = TRUE
) - CtC_overall_total_gap


CtC_facet_totals <- CtC.perturb %>%
  group_by(
    CellType,
    SSc_direction
  ) %>%
  
  summarise(
    total = sum(
      abs(Number_of_LR),
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  
  mutate(
    
    # Center of Sending = 1 and Receiving = 2.
    x = 1.5,
    
    y = ifelse(
      SSc_direction == "Increased in SSc",
      CtC_overall_top_y,
      CtC_overall_bottom_y
    ),
    
    label = ifelse(
      SSc_direction == "Increased in SSc",
      paste0(
        "Total increased: n=",
        total
      ),
      paste0(
        "Total decreased: n=",
        total
      )
    )
  )


# ============================================================
# 6A. PRINT CtC TOTALS FOR VERIFICATION
#
# These are the exact totals that will be displayed.
# ============================================================

cat(
  "\n============================================\n",
  "CtC OVERALL TOTALS USED IN FIGURE\n",
  "============================================\n"
)

print(
  CtC_facet_totals %>%
    select(
      CellType,
      SSc_direction,
      total
    ) %>%
    arrange(
      CellType,
      SSc_direction
    ) %>%
    as_tibble(),
  n = Inf
)


# ============================================================
# 7. DYNAMIC CtC PLOT LIMITS
#
# IMPORTANT:
# These are now explicitly CtC-specific and cannot be
# overwritten by the CtS/StC script.
# ============================================================

CtC_plot_y_top <- max(
  CtC.perturb$Number_of_LR,
  CtC_SR_totals$y_label,
  CtC_facet_totals$y,
  na.rm = TRUE
) + CtC_outer_plot_pad


CtC_plot_y_bottom <- min(
  CtC.perturb$Number_of_LR,
  CtC_SR_totals$y_label,
  CtC_facet_totals$y,
  na.rm = TRUE
) - CtC_outer_plot_pad


cat(
  "\nCtC y-axis limits:\n",
  "Bottom = ",
  CtC_plot_y_bottom,
  "\nTop = ",
  CtC_plot_y_top,
  "\n"
)


# ============================================================
# 8. COLORED FACET STRIPS
#
# Use named colors so that strip colors remain tied to
# the biological CellType rather than only to position.
# ============================================================

CtC_facet_colors <- c(
  "CD14+ Monocyte" = "#Baa9c9",
  "Dendritic Cell" = "#48b852",
  "Macrophage" = "#e2b7b3",
  "CD16+ Monocyte" = "#3dbbc7"
)

# Make sure all current CtC factor levels have a defined color.
if(
  any(
    !levels(CtC.perturb$CellType) %in%
    names(CtC_facet_colors)
  )
) {
  
  stop(
    "One or more CtC CellType factor levels lack a facet color."
  )
}

CtC_strip <- strip_themed(
  background_x = elem_list_rect(
    fill = unname(
      CtC_facet_colors[
        levels(CtC.perturb$CellType)
      ]
    )
  )
)


# ============================================================
# 9. FINAL CELL-TO-CELL PLOT
# ============================================================

p <- ggplot(
  CtC.perturb,
  aes(
    x = Myeloid_Status,
    y = Number_of_LR,
    fill = CellClass,
    group = CellClass,
    pattern = SSc_direction
  )
) +
  
  # ----------------------------------------------------------
# MAIN CELL-CLASS BARS
# ----------------------------------------------------------

geom_bar_pattern(
  stat = "identity",
  position = CtC_pd,
  width = CtC_dodge_width,
  
  pattern_spacing = 0.02,
  pattern_alpha = 0.5,
  pattern_frequency = 5,
  pattern_fill = NA,
  pattern_angle = 45,
  
  color = "white",
  linewidth = 0
) +
  
  # ----------------------------------------------------------
# DIRECTION IN SSc
# ----------------------------------------------------------

scale_pattern_manual(
  name = "Direction in SSc",
  values = c(
    "Increased in SSc" = "none",
    "Decreased in SSc" = "stripe"
  )
) +
  
  # ----------------------------------------------------------
# CELL-CLASS COLORS
# ----------------------------------------------------------

scale_fill_manual(
  name = "Cell class",
  values = c(
    "Epithelium" = "#7CAE00",
    "Endothelium" = "#F8766D",
    "Mesenchyme" = "#00BFC4",
    "Immune" = "#C77CFF"
  )
) +
  
  # ----------------------------------------------------------
# LEGEND FORMATTING
# ----------------------------------------------------------

guides(
  
  pattern = guide_legend(
    order = 1,
    override.aes = list(
      fill = "grey70"
    )
  ),
  
  fill = guide_legend(
    order = 2,
    override.aes = list(
      pattern = "none"
    )
  )
) +
  
  # ----------------------------------------------------------
# ZERO REFERENCE
# ----------------------------------------------------------

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.4
) +
  
  # ==========================================================
# OVERALL CELL-TYPE TOTALS
#
# Dynamic one-line fitting across nearly the full facet width
# ==========================================================

ggfittext::geom_fit_text(
  data = CtC_facet_totals %>%
    mutate(
      # Pull labels slightly inward from top/bottom borders
      y_plot = ifelse(
        SSc_direction == "Increased in SSc",
        y - CtC_annotation_unit * 0.30,
        y + CtC_annotation_unit * 0.30
      )
    ),
  
  aes(
    x = 1.5,
    y = y_plot,
    label = label
  ),
  
  inherit.aes = FALSE,
  
  # Nearly the full width of each facet
  width = grid::unit(
    0.96,
    "npc"
  ),
  
  # One-line text does not need a tall box
  height = grid::unit(
    5.5,
    "mm"
  ),
  
  # Small padding from facet boundaries
  padding.x = grid::unit(
    0.35,
    "mm"
  ),
  
  padding.y = grid::unit(
    0.15,
    "mm"
  ),
  
  # Slightly smaller than before
  size = 8,
  
  # Allow modest shrinking, but not microscopic text
  min.size = 6,
  
  grow = FALSE,
  
  # KEEP ON ONE LINE
  reflow = FALSE,
  
  fontface = "bold",
  colour = "black",
  show.legend = FALSE
) +
  # ==========================================================
# SENDING / RECEIVING SUBTOTAL BRACKETS
# ==========================================================

# ----------------------------------------------------------
# Horizontal bracket
# ----------------------------------------------------------

geom_segment(
  data = CtC_SR_totals,
  aes(
    x = x_left,
    xend = x_right,
    y = y_bracket,
    yend = y_bracket
  ),
  inherit.aes = FALSE,
  
  linewidth = 0.3,
  colour = "grey35",
  alpha = 0.6,
  show.legend = FALSE
) +
  
  # ----------------------------------------------------------
# Left bracket end
# ----------------------------------------------------------

geom_segment(
  data = CtC_SR_totals,
  aes(
    x = x_left,
    xend = x_left,
    y = y_bracket,
    yend = y_tick
  ),
  inherit.aes = FALSE,
  
  linewidth = 0.3,
  colour = "grey35",
  alpha = 0.6,
  show.legend = FALSE
) +
  
  # ----------------------------------------------------------
# Right bracket end
# ----------------------------------------------------------

geom_segment(
  data = CtC_SR_totals,
  aes(
    x = x_right,
    xend = x_right,
    y = y_bracket,
    yend = y_tick
  ),
  inherit.aes = FALSE,
  
  linewidth = 0.3,
  colour = "grey35",
  alpha = 0.6,
  show.legend = FALSE
) +
  
  # ----------------------------------------------------------
# Sending / Receiving n= subtotal
# ----------------------------------------------------------

geom_text(
  data = CtC_SR_totals,
  aes(
    x = x_center,
    y = y_label,
    label = label
  ),
  inherit.aes = FALSE,
  
  size = 2.6,
  colour = "grey25",
  alpha = 0.75,
  show.legend = FALSE
) +
  
  # ==========================================================
# FACETS
# ==========================================================

facet_wrap2(
  vars(CellType),
  strip = CtC_strip,
  nrow = 1
) +
  
  # ==========================================================
# Y AXIS
#
# Negative numbers are only a plotting convention.
# Tick labels therefore show absolute interaction counts.
# ==========================================================

scale_y_continuous(
  breaks = scales::breaks_pretty(
    n = 14
  ),
  
  minor_breaks = NULL,
  
  labels = function(x) {
    abs(x)
  },
  
  expand = c(
    0,
    0
  )
) +
  
  # ==========================================================
# CtC-SPECIFIC PLOT LIMITS
#
# These cannot accidentally become the CtS/StC limits.
# ==========================================================

coord_cartesian(
  ylim = c(
    CtC_plot_y_bottom,
    CtC_plot_y_top
  )
) +
  
  # ==========================================================
# LABELS
# ==========================================================

labs(
  title = NULL,
  x = NULL,
  y = "Number of significant L–R interactions"
) +
  
  # ==========================================================
# THEME
# ==========================================================

theme_bw() +
  
  theme(
    
    # Horizontal grid only
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(),
    panel.grid.minor.y = element_blank(),
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    axis.text.x = element_text(
      size = 8,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title.y = element_text(
      size = 11
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.background = element_blank(),
    
    legend.box.background = element_rect(
      colour = "black"
    ),
    
    panel.border = element_rect(
      color = "black",
      linetype = "solid",
      linewidth = 0.25
    ),
    
    panel.spacing = unit(
      0,
      "pt"
    ),
    
    strip.text = element_text(
      size = 11,
      face = "plain",
      color = "black"
    ),
    
    strip.placement = "outside"
  )


# ============================================================
# 10. DRAW CtC PLOT
# ============================================================

p


# ============================================================
# 11. Save Images
# ============================================================
setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC")

ggsave(
  "CtC_plot.pdf",
  p,
  width = 11,
  height = 7,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  "CtC_plot.png",
  p,
  width = 11,
  height = 7,
  units = "in",
  dpi = 600,
  bg = "white"
)





































































































































#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                       #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                       #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@#@##@#@        HEATMAP        #@##@#@#@#@##@#@#@#@#@#@#@#@#@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                       #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#
#@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@#                       #@#@#@#@#@#@#@#@#@##@#@#@#@##@#@#@#@# 

View(CtC.mark.df)
CtC.mark.df

#Downsamp
temp #279457 cell to cell crosses
downsamp_CtC <- subset(temp, cells = WhichCells(temp, downsample = 10000))
downsamp_CtC #10000 cell to cell crosses

#Recode Autoantibody and Disease Duration
names(downsamp_CtC@meta.data)
testdf <- downsamp_CtC@meta.data %>% dplyr::rename("Disease_Duration.Sending" = "Duration.Sending") %>%
  mutate(Autoantibody_Cat.Sending = recode(Autoantibody_Cat.Sending, 
                                           "Neg" = "Negative",
                                           "ANA" = "ANA",
                                           "ACA" = "ACA",
                                           "ACA/Urnp" = "ACA/Urnp",
                                           "scl70" = "Scl-70",
                                           "RNAPIII" = "RNAPIII"),
         Autoantibody_Cat.Sending = factor(Autoantibody_Cat.Sending, levels = c("Negative",
                                                                                "ANA",
                                                                                "ACA",
                                                                                "ACA/Urnp",
                                                                                "Scl-70",
                                                                                "RNAPIII")),
         Disease_Duration.Sending = case_when(Disease_Duration.Sending == "?" ~ "0", 
                                              TRUE ~ Disease_Duration.Sending),
         Disease_Duration.Sending = as.numeric(Disease_Duration.Sending),
         Disease_Duration.Sending = dplyr::case_when(
           Disease_Duration.Sending == "?" ~ "NA",
           Disease_Duration.Sending <= 3 & Disease_Duration.Sending > 0 ~ "Early",
           Disease_Duration.Sending > 3 & Disease_Duration.Sending < 10 ~ "Intermediate",
           Disease_Duration.Sending >= 10  ~ "Late",),
         Disease_Duration.Sending = factor(
           Disease_Duration.Sending,
           levels = c("NA", "Early", "Intermediate", "Late"))) %>%
  
  
  dplyr::rename("Disease_Duration.Receiving" = "Duration.Receiving") %>%
  mutate(Autoantibody_Cat.Receiving = recode(Autoantibody_Cat.Receiving, 
                                             "Neg" = "Negative",
                                             "ANA" = "ANA",
                                             "ACA" = "ACA",
                                             "ACA/Urnp" = "ACA/Urnp",
                                             "scl70" = "Scl-70",
                                             "RNAPIII" = "RNAPIII"),
         Autoantibody_Cat.Receiving = factor(Autoantibody_Cat.Receiving, levels = c("Negative",
                                                                                    "ANA",
                                                                                    "ACA",
                                                                                    "ACA/Urnp",
                                                                                    "Scl-70",
                                                                                    "RNAPIII")),
         Disease_Duration.Receiving = case_when(Disease_Duration.Receiving == "?" ~ "0", 
                                                TRUE ~ Disease_Duration.Receiving),
         Disease_Duration.Receiving = as.numeric(Disease_Duration.Receiving),
         Disease_Duration.Receiving = dplyr::case_when(
           Disease_Duration.Receiving == "?" ~ "NA",
           Disease_Duration.Receiving <= 3 & Disease_Duration.Receiving > 0 ~ "Early",
           Disease_Duration.Receiving > 3 & Disease_Duration.Receiving < 10 ~ "Intermediate",
           Disease_Duration.Receiving >= 10  ~ "Late",),
         Disease_Duration.Receiving = factor(
           Disease_Duration.Receiving,
           levels = c("NA", "Early", "Intermediate", "Late")))

unique(testdf$Autoantibody_Cat)
unique(testdf$Disease_Duration)
View(testdf)

#re-add it back to seurat metadata
downsamp_CtC@meta.data <- testdf
unique(downsamp_CtC$Autoantibody_Cat.Sending)
unique(downsamp_CtC$Disease_Duration.Sending)


#isolate sending cells
Idents(downsamp_CtC) <- "SendingType" #tempCtS_nooutlier
unique(downsamp_CtC$SendingType)
# downsamp_CtC <- subset(downsamp_CtC, cells = WhichCells(downsamp_CtC, idents = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo", 
#                                                                                  "Mast", "NK/gdT", "Naive T", "sT_eff", 
#                                                                                  "T", "B", "Plasma", "pDC", "IFN-I T")))
downsamp_CtC <- subset(downsamp_CtC, idents = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo"))
downsamp_CtC #potentially break obj into SSc vs Controls

###### Generate Expression Matrix
CtC_ht_matrix <- as.data.frame(as.matrix(GetAssayData(downsamp_CtC, assay = "CellToCell", layer = "data"))) #%>%

colnames(CtC_ht_matrix) #colnames of the dense matrix
colnames(downsamp_CtC@assays$CellToCell@data) #colnames of the sparse matrix

#scale the L-R expression matrix
CtC_ht_matrix.scaled <- t(apply(CtC_ht_matrix, 1, scale))
colnames(CtC_ht_matrix.scaled)
colnames(CtC_ht_matrix.scaled) <- colnames(CtC_ht_matrix) #add in correct column names
colnames(CtC_ht_matrix.scaled)
# View(CtC_ht_matrix.scaled)
# View(CtC_ht_matrix)
# View(top5.CtC.markers.filt.ord)

CtC.mark.df #CtC.mark.df is from NICHES_PtSplit_Imputed_CtC_htm...
#View(CtC.mark.df)

ht_genes_CtC <- CtC.mark.df %>%
  filter(CellClassSending %in% c("Immune")) %>%
  mutate(SendingType = factor(SendingType, levels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo")),#, 
         #"Mast", "NK/gdT", "Naive T", "sT_eff", "T", "B", "Plasma", "pDC", "IFN-I T")),
         Disease_Status = factor(Disease_Status, levels = c("Control", "SSc"))) %>%
  group_by(SendingType, ReceivingType, CellClassReceiving, Disease_Status) %>%
  arrange(desc(avg_log2FC), .by_group = TRUE) %>%
  ungroup() %>%
  distinct(LigRecept, .keep_all = TRUE)

unique(ht_genes_CtC$SendingType)
class(ht_genes_CtC$SendingType)

#sanity checks
dim(CtC_ht_matrix.scaled)#2373 rows
length(CtC.mark.df$LigRecept) #24486 rows
length(ht_genes_CtC$LigRecept) #1021 rows



View(ht_genes_CtC)

length(CtC.mark.df$LigRecept) #24486 total ligrecepts
length(ht_genes_CtC$LigRecept) #1021 ==> unique ligrecepts
length(unique(ht_genes_CtC$LigRecept)) #1021 unique ligrecepts


#subset expression matrix on filtered unique genes
CtC_ht_matrix.scaled.markers <- CtC_ht_matrix.scaled[ht_genes_CtC$LigRecept,]
dim(CtC_ht_matrix.scaled.markers) #that worked = 1021 rows = 1021 unique



#Load in color palettes:
library(circlize)
library(viridisLite)
z_score_CtC <- colorRamp2(c(-2, -1, 0, 1, 2), viridis(20)[c(1,3,5,13,20)])
myCol <- colorRampPalette(c('dodgerblue', 'black', 'yellow'))(50)
myBreaks <- seq(-2, 2, length.out = 50)
V2NewColnlmegaLabs <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/V2NewColnlmegaLabs.rds")
V2NewColnlmegaLabsNoCyc <- V2NewColnlmegaLabs[-24]


# Create a data frame with the metadata for each sample
metadataCtC <- data.frame('Sending_Cell' = downsamp_CtC$SendingType,
                          'Receiving_Cell' = downsamp_CtC$ReceivingType,
                          'Receiving_CellClass' = downsamp_CtC$CellClass.Receiving,
                          'Disease_Status' = downsamp_CtC$Disease_Status.Sending,
                          'Disease_Subtype' = factor(downsamp_CtC$Disease_Subtype.Sending, levels = c("Control", "lcSSc", "dcSSc")),
                          'Disease_Duration' = downsamp_CtC$Disease_Duration.Sending,
                          'Auto_Antibody' = downsamp_CtC$Autoantibody_Cat.Sending,
                          'Patient_ID' = downsamp_CtC$Patient_ID.Sending,
                          row.names = rownames(downsamp_CtC@meta.data))
#View(metadataCtC)
class(metadataCtC$Sending_Cell)
# newgenelist <- ht_genes_CtC %>% filter(avg_log2FC > 1.5 & ratio > 1.5)
# View(newgenelist)

dim(CtC_ht_matrix.scaled.markers)
length(newgenelist$LigRecept)

# newmatrix <- CtC_ht_matrix.scaled.markers[newgenelist$LigRecept, ]
# rownames(newmatrix)
# dim(newmatrix)

#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~ PLOTS #~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~#~
# Set up the row and column annotations
library(ComplexHeatmap)
library(GetoptLong)

CtC_heatmap_annot_col = HeatmapAnnotation(df = metadataCtC, which = "column", 
                                          col = list(Sending_Cell = c("CD14+ Mo" = "#Baa9c9", "DC" = "#48b852", "Mf" = "#e2b7b3", "CD16+ Mo" = "#3dbbc7",
                                                                      "Mast" = "#6ca163", "NK/gdT" = "#d5a646", "Naive T" = "#971e05",
                                                                      "sT_eff" = "#e06337", "T" = "#25469C", "B" = "#5ea6a2", "Plasma" = "#Ac7bd6", "pDC" = "#ffbfde", "IFN-I T" = "#E65dcc"),
                                                     Receiving_Cell = V2NewColnlmegaLabsNoCyc,
                                                     Receiving_CellClass = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
                                                     Disease_Status = c("Control" = "#30E3DF", "SSc" = "#f98110"),
                                                     Disease_Subtype = c("Control" = "#30E3DF", "lcSSc" = "#FCE22A", "dcSSc" = "#F94A29"),
                                                     Disease_Duration = c("NA" = "#001B79", "Early" = "#1640D6", "Intermediate" = "#ED5AB3", "Late" = "#FF90C2"),
                                                     Auto_Antibody = c("Negative" = "#423f3f", "ANA" = "#F16745", "ACA" = "#FFC65D", "ACA/Urnp" = "#7BC8A4", "Scl-70" = "#4CC3D9", "RNAPIII" = "#93648D")
                                          ),
                                          annotation_label = c(Sending_Cell = "Sending Cell",
                                                               Receiving_Cell = "Receiving Cell",
                                                               Receiving_CellClass = "Receiving Cell Class",
                                                               Disease_Status = "Disease Status", 
                                                               Disease_Subtype = "Disease Subtype",
                                                               Disease_Duration = "Disease Duration",
                                                               Auto_Antibody = "Auto-Antibody",
                                                               Patient_ID = "Patient ID"),
                                          annotation_name_gp = gpar(fontface="bold"),
                                          annotation_name_side = "right",
                                          show_legend = FALSE)

CtC_HA_top = HeatmapAnnotation(empty = anno_empty(border = FALSE, height = unit(5, "mm")),
                               show_legend = FALSE)

HAright_CtC <- rowAnnotation(foo = anno_mark(at = which(rownames(CtC_ht_matrix.scaled.markers) %in% showgenes_CtC$LigRecept), 
                                             labels = rownames(CtC_ht_matrix.scaled.markers)[rownames(CtC_ht_matrix.scaled.markers) %in% showgenes_CtC$LigRecept],
                                             labels_gp = gpar(fontsize=7),
                                             extend = unit(0, "mm"), #not sure if this is bringing anything to the table
                                             link_width = unit(5, "mm")))#, #this actually works and sets the width of the lines
#link_gp = gpar(lineheight = X))) #not sure if this works, but I tried to set line height like this.. X = multiple of labels font size??

split_col_heat_CtC <- data.frame(Sending_Cell = factor(downsamp_CtC$SendingType), Disease_Status = factor(downsamp_CtC$Disease_Status.Sending, levels = c("Control", "SSc")))

patientorder <- order(SendingType = factor(downsamp_CtC$SendingType, levels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo", 
                                                                                "Mast", "NK/gdT", "Naive T", "sT_eff", "T", "B", "Plasma", "pDC", "IFN-I T")),
                      Receiving_CellClass = factor(downsamp_CtC$CellClass.Receiving, levels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")),
                      Receiving_Cell = factor(downsamp_CtC$ReceivingType),
                      Disease_Status = factor(downsamp_CtC$Disease_Status.Sending, levels = c("Control", "SSc")), 
                      Patient_ID = downsamp_CtC$Patient_ID.Sending)

CtC_ht <- ComplexHeatmap::Heatmap(CtC_ht_matrix.scaled.markers, #CtC_ht_matrix.scaled, 
                                  col = colorRamp2(myBreaks, myCol),#z_score_CtC,
                                  cluster_rows = FALSE, #TRUE --> but actually keep this false because using row_order+++
                                  column_order = rownames(metadataCtC[patientorder,]), #extract cellnames ordered by annotation ordering
                                  cluster_columns = FALSE, #TRUE
                                  cluster_column_slices = FALSE,
                                  column_split = split_col_heat_CtC,#split_col_heat_CtC,
                                  #column_gap = unit(c(1, 4, 1, 4, 1, 4, 1), "mm"),
                                  column_title_rot = 0,
                                  column_title_gp = gpar(fontsize = 0),
                                  #column_gap = unit(c(1, 1, 4, 1, 1, 4, 1, 1, 4, 1, 1), "mm"), #for disease subtype
                                  column_labels = rownames(CtC_ht_matrix.scaled.markers), #CtC_ht_matrix.scaled #gt_render(rownames(mmMyAnnot@meta.data), padding = unit(c(, 10, 2, 10), "pt")),
                                  show_column_dend = FALSE,
                                  show_column_names = FALSE,
                                  row_order = ht_genes_CtC$LigRecept,# newgenelist$LigRecept,#ht_genes_CtC$LigRecept,
                                  row_split = ht_genes_CtC$CellType, #newgenelist$CellType,#ht_genes_CtC$CellType,
                                  #row_gap = unit(c(1,1,1), "mm"),
                                  #row_title = c("CD14+ \nMo", "Dendritic \nCell", "Macrophage", "CD16+\nMo"),
                                  row_title_gp = gpar(fontsize = 9),
                                  show_row_names = TRUE,
                                  row_names_gp = gpar(fontsize = 6.5),
                                  row_names_max_width = unit(6.5, "cm"),
                                  show_heatmap_legend = FALSE,
                                  top_annotation = CtC_heatmap_annot_col,
                                  #right_annotation = HAright_CtC,
                                  use_raster = TRUE)#,
# raster_device = "CairoJPEG",
# raster_by_magick = TRUE,
# raster_magick_filter = "Lanczos")
#Create Legends
CtC_lgd1 = Legend(col_fun = colorRamp2(myBreaks, myCol), 
                  title = "Z-Score")

CtC_lgd2 = Legend(labels = c("CD14+ Mo", "DC", "Mf", "CD16+ Mo"),
                  legend_gp = gpar(fill = c("#Baa9c9", "#48b852", "#e2b7b3", "#3dbbc7")),
                  title = "Sending Cell")


CtC_lgd3 = Legend(labels = names(V2NewColnlmegaLabsNoCyc),
                  legend_gp = gpar(fill = V2NewColnlmegaLabsNoCyc),
                  title = "Receiving Cell")

CtC_lgd4 = Legend(labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune"),
                  legend_gp = gpar(fill = c("#7CAE00", "#F8766D", "#C77CFF", "#00BFC4")),
                  title = "Receiving Cell Class")

CtC_lgd5 = Legend(legend_gp = gpar(fill = c("#30E3DF", "#f98110")), 
                  labels = c("Control", "SSc"),
                  at = c("Control", "SSc"),
                  title = "Disease Status")

CtC_lgd6 = Legend(labels = c("Control", "lcSSc", "dcSSc"), 
                  legend_gp = gpar(fill = c("#30E3DF", "#FCE22A", "#F94A29")), 
                  title = "Disease Subtype")

CtC_lgd7 = Legend(labels = c("Negative", "ANA", "ACA", "ACA/Urnp", "Scl-70", "RNAPIII"),
                  legend_gp = gpar(fill = c("#423f3f", "#F16745", "#FFC65D", "#7BC8A4", "#4CC3D9", "#93648D")),
                  title = "Auto-Antibody")

CtC_lgd8 = Legend(labels = c("NA", "Early", "Intermediate", "Late"),
                  legend_gp = gpar(fill = c("#001B79", "#1640D6", "#ED5AB3", "#FF90C2")),
                  title = "Disease_Duration")

#pack legends
pack_CtC = packLegend(CtC_lgd1, CtC_lgd2, CtC_lgd3, CtC_lgd4, CtC_lgd6, CtC_lgd7, CtC_lgd8, column_gap = unit(5, "mm"))

#concatenate heatmap with topannotation
#ht_list_CtC <- CtC_HA_top %v% CtC_ht

#Draw Heatmap with Legends
#library(GetoptLong)
png(filename = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/NICHES_PLOTS/CtC/TEST_3_CtC_htmap.png", 
    height = 8, 
    width = 11, 
    units = "in",
    res = 300) #10000 columns for most heatmaps = enough...

draw(CtC_ht, #ht_list_CtC
     #gap = unit(0, "mm"),
     #ht_gap = unit(0, "mm"),
     adjust_annotation_extension = TRUE,
     padding = unit(c(4, 2, 2, 10), "mm"), 
     heatmap_legend_list = pack_CtC, 
     heatmap_legend_side = "right",
     column_title ="Environment to Myeloid L-R Signaling SSc vs Controls", 
     column_title_gp = gpar(fontsize = 20))

# group_block_anno(1:2, "empty", gp = gpar(fill = "#Baa9c9"), label = "CD14+ Monocyte")
# group_block_anno(3:4, "empty", gp = gpar(fill = "#48b852"), label = "Dendritic cell")
# group_block_anno(5:6, "empty", gp = gpar(fill = "#e2b7b3"), label = "Macrophage")
# group_block_anno(7:8, "empty", gp = gpar(fill = "#3dbbc7"), label = "CD16+ Mo")

dev.off()

#Run function before generating heatmap for first time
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















############### GRAVEYARD ATTEMPTS FOR GGPLOT of PERTURBATION L-R SIGNALING
# 
# library(ggpp)#for the position_dodgenudge package
# # Create a ggplot2 plot. need to dodge by CellTypeStatus (Sending or Receiving)
# ggplot() +
#   scale_y_continuous(limits = c(-300, 352), 
#                      breaks = c(-350, -250, -150, -50, 0, 50, 150, 250, 352), #major ticks
#                      minor_breaks = seq(-350, 350, by = 50)) + #minor ticks
#   geom_hline(yintercept = 0, linetype = "dashed", size = 0.5) +
#   geom_bar(data = CtC.perturb.sending, aes(x = SendingType, y = Number_of_LR, fill = CellClassReceiving),
#            position = position_dodge(width = 0.4),
#            stat = "identity", color = "black", width = 0.3) +
#   scale_color_manual(values = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
#                      labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")
#   ) +
#   geom_bar(data = CtC.perturb.receiving, aes(x = ReceivingType, y = Number_of_LR, fill = CellClassSending),
#            position = position_dodgenudge(width = 0.3, x = 0.18),
#            stat = "identity", color = "black", width = 0.3) +
#   scale_fill_manual(values = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
#                     labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")
#   ) +
#   labs(title = "Perturbation of Myeloid Cell to Environment L-R Signaling in SSc", #Perturbation of System To Cell L-R Signaling in SSc
#        x = "Cell Type",
#        y = "Number of Differentially-Expressed L-R Pairs",
#        fill = "Expression of \nL-R Signaling") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.text.x = element_text(size = 12,face = "bold"),
#         axis.text.y = element_text(face = c("plain", "plain", "plain", "bold", "plain", "plain", "plain", "plain")))
# 
# 
# #attempt 2
# ggplot(CtC.perturb, aes(x = CellType, y = Number_of_LR, fill = CellClass, group = Status)) +
#   scale_y_continuous(limits = c(-300, 352), 
#                      breaks = c(-350, -250, -150, -50, 0, 50, 150, 250, 352), #major ticks
#                      minor_breaks = seq(-350, 350, by = 50)) + #minor ticks
#   geom_hline(yintercept = 0, linetype = "dashed", size = 0.5) +
#   geom_bar(position = position_dodge(width = 0.8), stat = "identity", color = "black", width = 0.8) +
#   scale_fill_manual(values = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
#                     labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")
#   ) +
#   labs(title = "Perturbation of Myeloid Cell to Environment L-R Signaling in SSc", #Perturbation of System To Cell L-R Signaling in SSc
#        x = "Cell Type",
#        y = "Number of Differentially-Expressed L-R Pairs",
#        fill = "Expression of \nL-R Signaling") +
#   theme_bw() +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.text.x = element_text(size = 12,face = "bold"),
#         axis.text.y = element_text(face = c("plain", "plain", "plain", "bold", "plain", "plain", "plain", "plain")))
# 
# 
# library(ggpattern)
# #attempt3
# ggplot(CtC.perturb, aes(x = Myeloid_Status, y = Number_of_LR, fill = CellClass, pattern = Disease_Status)) +
#   scale_y_continuous(limits = c(-400, 350), 
#                      breaks = c(-350, -250, -150, -50, 0, 50, 150, 250, 352), #major ticks
#                      minor_breaks = seq(-350, 350, by = 50)) + #minor ticks
#   geom_hline(yintercept = 0, linetype = "dashed", size = 0.5) +
#   
#   geom_col_pattern(
#     position = position_stack(reverse = TRUE),
#     pattern_spacing = 0.02,  # had to fiddle to look right
#     pattern_frequency = 5,
#     pattern_fill = NA,   # removes gray parts you see between pattern lines
#     pattern_angle = 45,
#     color='white', linewidth=0   # white lines between stacked bars
#   ) +
#   scale_pattern_manual(name = 'pattern',
#                        values = c("SSc" = 'none', 'Control' = "stripe")) +
#   theme_bw()+
#   
#   # add facets and push facet labels to the bottom
#   facet_grid(.~CellType, switch = "x") +
#   
#   scale_fill_manual(values = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
#                     labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")
#   ) +
#   labs(title = "Perturbation of Myeloid Cell to Environment L-R Signaling in SSc", #Perturbation of System To Cell L-R Signaling in SSc
#        x = "Cell Type",
#        y = "Number of Differentially-Expressed L-R Pairs",
#        fill = "Expression of \nL-R Signaling") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.text.x = element_text(size = 6.4,face = "bold"),
#         axis.text.y = element_text(face = c("plain", "plain", "plain", "bold", "plain", "plain", "plain", "plain")))
# 
# #attempt4
# ggplot(CtC.perturb, aes(x = Myeloid_Status, y = Number_of_LR, fill = CellClass)) +
#   scale_y_continuous(limits = c(-400, 350), 
#                      breaks = c(-350, -250, -150, -50, 0, 50, 150, 250, 350), #major ticks
#                      minor_breaks = seq(-350, 350, by = 50)) + #minor ticks
#   geom_hline(yintercept = 0, linetype = "dashed", size = 0.5) +
#   
#   geom_col(position="dodge") +
#   theme_bw()+
#   
#   # add facets and push facet labels to the bottom
#   facet_grid(.~CellType, switch = "x") +
#   
#   scale_fill_manual(values = c("Epithelium" = "#7CAE00", "Endothelium" = "#F8766D", "Mesenchyme" = "#C77CFF", "Immune" = "#00BFC4"),
#                     labels = c("Epithelium", "Endothelium", "Mesenchyme", "Immune")
#   ) +
#   labs(title = "Perturbation of Myeloid Cell to Environment L-R Signaling in SSc", #Perturbation of System To Cell L-R Signaling in SSc
#        x = "Cell Type",
#        y = "Number of Differentially-Expressed L-R Pairs",
#        fill = "Expression of \nL-R Signaling") +
#   theme(plot.title = element_text(hjust = 0.5, face = "bold"),
#         axis.text.x = element_text(size = 6.4,face = "bold"),
#         axis.text.y = element_text(face = c("plain", "plain", "plain", "bold", "plain", "plain", "plain", "plain")))










###OLD PLOT CODE


# Same dodge settings for all bars
pd <- position_dodge(
  width = 0.9,
  preserve = "single"
)

#Set colored strip for facet label colors
library(ggh4x)
strip <- strip_themed(
  background_x = elem_list_rect(
    fill = c(
      "#Baa9c9",  # CD14+ Monocyte
      "#48b852",  # Dendritic Cell
      "#e2b7b3",  # Macrophage
      "#3dbbc7"   # CD16+ Monocyte
    )
  )
)

p <- ggplot(
  CtC.perturb,
  aes(
    x = Myeloid_Status,
    y = Number_of_LR,
    fill = CellClass,
    group = CellClass,
    pattern = Disease_Status
  )
) +
  
  geom_bar_pattern(
    stat = "identity",
    position = pd,
    width = 0.9,
    
    # pattern settings
    pattern_spacing = 0.02,
    pattern_alpha = 0.5,
    pattern_frequency = 5,
    pattern_fill = NA,
    pattern_angle = 45,
    
    # borders between bars
    color = "white",
    linewidth = 0
  ) +
  
  # Solid = SSc-enriched
  # Striped = Control-enriched
  scale_pattern_manual(
    values = c(
      "SSc" = "none",
      "Control" = "stripe"
    ),
    labels = c(
      "SSc" = "SSc-enriched",
      "Control" = "Control-enriched"
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Epithelium" = "#7CAE00",
      "Endothelium" = "#F8766D",
      "Mesenchyme" = "#00BFC4",
      "Immune" = "#C77CFF"
    )
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  # Zoom without deleting values such as -550 or -577
  coord_cartesian(
    ylim = c(-600, 900)
  ) +
  
  facet_wrap2(
    vars(CellType),
    strip = strip,
    nrow = 1
  ) +
  
  labs(
    title = "Differential Myeloid Ligand–Receptor Interactions in SSc and Controls",
    y = "Number of significant differential L–R interactions",
    fill = "Interacting Cell Class",
    pattern = "Disease Enrichment"
  ) +
  
  scale_y_continuous(
    breaks = seq(-600, 900, by = 100),
    minor_breaks = NULL,
    labels = function(x) abs(x),
    expand = c(0, 0)
  ) +
  
  theme_bw() +
  
  theme(
    panel.grid.major.x = element_blank(),   # no vertical lines
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(),    # horizontal lines remain
    panel.grid.minor.y = element_blank()
  ) +
  
  #annotate enrichment directions
  annotate(
    "text",
    x = 0.58,
    y = -300,
    label = "Control-enriched",
    angle = 90,
    size = 3.5
  ) +
  
  annotate(
    "text",
    x = 0.58,
    y = 450,
    label = "SSc-enriched",
    angle = 90,
    size = 3.5
  )+
  
  theme(
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    plot.subtitle = element_text(
      hjust = 0.5,
      size = 10
    ),
    
    axis.text.x = element_text(
      size = 8,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title.y = element_text(
      size = 11
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.background = element_blank(),
    
    legend.box.background = element_rect(
      colour = "black"
    ),
    
    panel.grid.minor = element_blank(),
    
    panel.border = element_rect(
      color = "black",
      linetype = "solid",
      linewidth = 0.25
    ),
    
    panel.spacing = unit(0, "pt"),
    
    strip.text = element_text(
      size = 11,
      face = "plain",
      color = "black"
    ),
    
    strip.placement = "outside"
  )

p



# ggsave(filename = "SSH_old_R_CtC_Myeloid_LR_Perturbation.png",
#        plot = p,
#        device = "png",
#        path = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Plots/CtC/",
#        width = 7,
#        height = 5,
#        dpi = 300,
#        units = "in")




























CtC.perturb %>% filter(CellType %in% "CD14+ Monocyte") %>% filter(Disease_Status %in% "SSc")

# 1) Total per CellType x Disease_Status
facet.totals <- CtC.perturb %>%
  group_by(CellType, Disease_Status) %>%
  summarise(
    total = sum(abs(Number_of_LR), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    x = 1.5,
    y = ifelse(
      Disease_Status == "SSc",
      960,
      -660
    ),
    label = ifelse(
      Disease_Status == "SSc",
      paste0("SSc total: n=", total),
      paste0("Control total: n=", total)
    )
  )
facet.totals

# 2) Total per CellType x Sending/Receiving x Disease_Status
SR.totals <- CtC.perturb %>%
  group_by(CellType, Myeloid_Status, Disease_Status) %>%
  summarise(
    total = sum(abs(Number_of_LR), na.rm = TRUE),
    
    edge = ifelse(
      first(Disease_Status) == "SSc",
      max(Number_of_LR, na.rm = TRUE),
      min(Number_of_LR, na.rm = TRUE)
    ),
    
    .groups = "drop"
  ) %>%
  mutate(
    y_bracket = ifelse(
      Disease_Status == "SSc",
      edge + 30,
      edge - 30
    ),
    
    y_tick = ifelse(
      Disease_Status == "SSc",
      y_bracket - 15,
      y_bracket + 15
    ),
    
    y_label = ifelse(
      Disease_Status == "SSc",
      y_bracket + 20,
      y_bracket - 20
    ),
    
    label = paste0("n=", total)
  )


library(ggplot2)
library(dplyr)
library(ggh4x)
library(ggpattern)
library(grid)

# colored facet strips
strip <- strip_themed(
  background_x = elem_list_rect(
    fill = c("#Baa9c9", "#48b852", "#e2b7b3", "#3dbbc7")
  )
)

# same dodge for bars and per-bar labels
pd <- position_dodge(
  width = 0.9,
  preserve = "single"
)

p <- ggplot(
  CtC.perturb,
  aes(
    x = Myeloid_Status,
    y = Number_of_LR,
    fill = CellClass,
    group = CellClass,
    pattern = Disease_Status
  )
) +
  
  geom_bar_pattern(
    stat = "identity",
    position = pd,
    width = 0.9,
    pattern_spacing = 0.02,
    pattern_alpha = 0.5,
    pattern_frequency = 5,
    pattern_fill = NA,
    pattern_angle = 45,
    color = "white",
    linewidth = 0
  ) +
  
  scale_pattern_manual(
    values = c(
      "SSc" = "none",
      "Control" = "stripe"
    ),
    labels = c(
      "SSc" = "SSc-enriched",
      "Control" = "Control-enriched"
    )
  ) +
  
  scale_fill_manual(
    values = c(
      "Epithelium" = "#7CAE00",
      "Endothelium" = "#F8766D",
      "Mesenchyme" = "#00BFC4",
      "Immune" = "#C77CFF"
    )
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  # facet-level totals (#1)
  geom_text(
    data = facet.totals,
    aes(
      x = x,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    size = 3.1,
    fontface = "plain"
  ) +
  
  # Sending/Receiving totals (#2)
  # horizontal bracket spanning the four CellClass bars
  geom_segment(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status) - 0.45,
      xend = as.numeric(Myeloid_Status) + 0.45,
      y = y_bracket,
      yend = y_bracket
    ),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  
  # left end of bracket
  geom_segment(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status) - 0.45,
      xend = as.numeric(Myeloid_Status) - 0.45,
      y = y_bracket,
      yend = y_tick
    ),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  
  # right end of bracket
  geom_segment(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status) + 0.45,
      xend = as.numeric(Myeloid_Status) + 0.45,
      y = y_bracket,
      yend = y_tick
    ),
    inherit.aes = FALSE,
    linewidth = 0.35
  ) +
  
  # total
  geom_text(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status),
      y = y_label,
      label = label
    ),
    inherit.aes = FALSE,
    size = 2.8
  ) +
  
  coord_cartesian(
    ylim = c(-700, 1000)
  ) +
  
  facet_wrap2(
    vars(CellType),
    strip = strip,
    nrow = 1
  ) +
  
  labs(
    title = "Differential Myeloid Ligand–Receptor Interactions in SSc and Controls",
    y = "Number of significant differential L–R interactions across cell-type pairs",
    fill = "Interacting Cell Class",
    pattern = "Disease Enrichment"
  ) +
  
  scale_y_continuous(
    breaks = seq(-700, 1000, by = 100),
    minor_breaks = NULL,
    labels = function(x) abs(x),
    expand = c(0, 0)
  ) +
  
  theme_bw() +
  
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(),
    panel.grid.minor.y = element_blank(),
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    axis.text.x = element_text(
      size = 8,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title.y = element_text(
      size = 11
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.background = element_blank(),
    
    legend.box.background = element_rect(
      colour = "black"
    ),
    
    panel.border = element_rect(
      color = "black",
      linetype = "solid",
      linewidth = 0.25
    ),
    
    panel.spacing = unit(0, "pt"),
    
    strip.text = element_text(
      size = 11,
      face = "plain",
      color = "black"
    ),
    
    strip.placement = "outside"
  )

p



##################################################################################

library(ggplot2)
library(dplyr)
library(ggh4x)
library(ggpattern)
library(grid)

# ------------------------------------------------------------
# 1. Prepare plotting variables / factor order
# ------------------------------------------------------------
CtC.perturb <- CtC.perturb.sending %>%
  rbind(CtC.perturb.receiving) %>%
  mutate(
    CellType = factor(
      CellType,
      levels = c(
        "CD14+ Mo",
        "DC",
        "Mf",
        "CD16+ Mo"
      ),
      labels = c(
        "CD14+ Monocyte",
        "Dendritic Cell",
        "Macrophage",
        "CD16+ Monocyte"
      )
    ),
    CellClass = factor(
      CellClass,
      levels = c(
        "Epithelium",
        "Endothelium",
        "Mesenchyme",
        "Immune"
      )
    ),
    
    Myeloid_Status = factor(
      Myeloid_Status,
      levels = c("Sending", "Receiving")
    ),
    
    # Reframe the FindAllMarkers result in terms of SSc direction
    SSc_direction = ifelse(
      Disease_Status == "SSc",
      "Increased in SSc",
      "Decreased in SSc"
    ),
    
    SSc_direction = factor(
      SSc_direction,
      levels = c("Increased in SSc", "Decreased in SSc")
    )
  ) %>%
  group_by(CellType, CellClass, Myeloid_Status, Disease_Status) %>%
  arrange(,.by_group = TRUE) %>%
  ungroup() %>%
  select(CellType, CellClass, Myeloid_Status, Disease_Status, Number_of_LR, SSc_direction)

CtC.perturb
#Save table
write.csv(CtC.perturb, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_PUBLISH_CtC.perturb_03_09_2026.csv")

# ------------------------------------------------------------
# 2. Colored facet strips
# ------------------------------------------------------------

strip <- strip_themed(
  background_x = elem_list_rect(
    fill = c(
      "#Baa9c9",  # CD14+ Monocyte
      "#48b852",  # Dendritic Cell
      "#e2b7b3",  # Macrophage
      "#3dbbc7"   # CD16+ Monocyte
    )
  )
)


# ------------------------------------------------------------
# 3. Determine positive/negative extremes within each facet
# ------------------------------------------------------------

facet.edges <- CtC.perturb %>%
  group_by(CellType) %>%
  summarise(
    pos_edge = max(
      Number_of_LR[Number_of_LR > 0],
      na.rm = TRUE
    ),
    neg_edge = min(
      Number_of_LR[Number_of_LR < 0],
      na.rm = TRUE
    ),
    .groups = "drop"
  )


# ------------------------------------------------------------
# 4. Sending / Receiving subtotals
# ------------------------------------------------------------

SR.totals <- CtC.perturb %>%
  group_by(
    CellType,
    Myeloid_Status,
    SSc_direction
  ) %>%
  summarise(
    total = sum(abs(Number_of_LR), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    facet.edges,
    by = "CellType"
  ) %>%
  mutate(
    y_bracket = ifelse(
      SSc_direction == "Increased in SSc",
      pos_edge + 35,
      neg_edge - 35
    ),
    
    y_tick = ifelse(
      SSc_direction == "Increased in SSc",
      y_bracket - 12,
      y_bracket + 12
    ),
    
    y_label = ifelse(
      SSc_direction == "Increased in SSc",
      y_bracket + 18,
      y_bracket - 18
    ),
    
    label = paste0("n=", total)
  )


# ------------------------------------------------------------
# 5. Overall CellType totals
# ------------------------------------------------------------

facet.total.positions <- SR.totals %>%
  group_by(CellType) %>%
  summarise(
    max_sr = max(
      y_label[SSc_direction == "Increased in SSc"],
      na.rm = TRUE
    ),
    min_sr = min(
      y_label[SSc_direction == "Decreased in SSc"],
      na.rm = TRUE
    ),
    .groups = "drop"
  )


facet.totals <- CtC.perturb %>%
  group_by(
    CellType,
    SSc_direction
  ) %>%
  summarise(
    total = sum(abs(Number_of_LR), na.rm = TRUE),
    .groups = "drop"
  ) %>%
  left_join(
    facet.total.positions,
    by = "CellType"
  ) %>%
  mutate(
    x = 1.5,
    
    y = ifelse(
      SSc_direction == "Increased in SSc",
      pmin(max_sr + 45, 990),
      pmax(min_sr - 45, -680)
    ),
    
    label = ifelse(
      SSc_direction == "Increased in SSc",
      paste0("Total increased: n=", total),
      paste0("Total decreased: n=", total)
    )
  )


# ------------------------------------------------------------
# 6. Dodge position
# ------------------------------------------------------------

pd <- position_dodge(
  width = 0.9,
  preserve = "single"
)


# ------------------------------------------------------------
# 7. Plot
# ------------------------------------------------------------

p <- ggplot(
  CtC.perturb,
  aes(
    x = Myeloid_Status,
    y = Number_of_LR,
    fill = CellClass,
    group = CellClass,
    pattern = SSc_direction
  )
) +
  
  geom_bar_pattern(
    stat = "identity",
    position = pd,
    width = 0.9,
    
    pattern_spacing = 0.02,
    pattern_alpha = 0.5,
    pattern_frequency = 5,
    pattern_fill = NA,
    pattern_angle = 45,
    
    color = "white",
    linewidth = 0
  ) +
  
  # ----------------------------------------------------------
# Pattern = direction in SSc
# ----------------------------------------------------------

scale_pattern_manual(
  name = "Direction in SSc",
  values = c(
    "Increased in SSc" = "none",
    "Decreased in SSc" = "stripe"
  )
) +
  
  # ----------------------------------------------------------
# Fill = Cell class
# ----------------------------------------------------------

scale_fill_manual(
  name = "Cell class",
  values = c(
    "Epithelium" = "#7CAE00",
    "Endothelium" = "#F8766D",
    "Mesenchyme" = "#00BFC4",
    "Immune" = "#C77CFF"
  )
) +
  
  # ----------------------------------------------------------
# Make Cell class legend SOLID (no stripes)
# ----------------------------------------------------------

guides(
  pattern = guide_legend(
    order = 1,
    override.aes = list(
      fill = "grey70"
    )
  ),
  
  fill = guide_legend(
    order = 2,
    override.aes = list(
      pattern = "none"
    )
  )
) +
  
  # ----------------------------------------------------------
# Zero line
# ----------------------------------------------------------

geom_hline(
  yintercept = 0,
  linetype = "dashed",
  linewidth = 0.4
) +
  
  # ----------------------------------------------------------
# Overall CellType totals
# ----------------------------------------------------------

geom_text(
  data = facet.totals,
  aes(
    x = x,
    y = y,
    label = label
  ),
  inherit.aes = FALSE,
  size = 3.0,
  fontface = "bold",
  colour = "black",
  show.legend = FALSE
) +
  
  # ----------------------------------------------------------
# Sending / Receiving subtotal brackets
# ----------------------------------------------------------

# Horizontal bracket
geom_segment(
  data = SR.totals,
  aes(
    x = as.numeric(Myeloid_Status) - 0.43,
    xend = as.numeric(Myeloid_Status) + 0.43,
    y = y_bracket,
    yend = y_bracket
  ),
  inherit.aes = FALSE,
  linewidth = 0.3,
  colour = "grey35",
  alpha = 0.6,
  show.legend = FALSE
) +
  
  # Left bracket end
  geom_segment(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status) - 0.43,
      xend = as.numeric(Myeloid_Status) - 0.43,
      y = y_bracket,
      yend = y_tick
    ),
    inherit.aes = FALSE,
    linewidth = 0.3,
    colour = "grey35",
    alpha = 0.6,
    show.legend = FALSE
  ) +
  
  # Right bracket end
  geom_segment(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status) + 0.43,
      xend = as.numeric(Myeloid_Status) + 0.43,
      y = y_bracket,
      yend = y_tick
    ),
    inherit.aes = FALSE,
    linewidth = 0.3,
    colour = "grey35",
    alpha = 0.6,
    show.legend = FALSE
  ) +
  
  # Sending / Receiving subtotal labels
  geom_text(
    data = SR.totals,
    aes(
      x = as.numeric(Myeloid_Status),
      y = y_label,
      label = label
    ),
    inherit.aes = FALSE,
    size = 2.6,
    colour = "grey25",
    alpha = 0.75,
    show.legend = FALSE
  ) +
  
  # ----------------------------------------------------------
# Axes and facets
# ----------------------------------------------------------

coord_cartesian(
  ylim = c(-450, 1000)
) +
  
  facet_wrap2(
    vars(CellType),
    strip = strip,
    nrow = 1
  ) +
  
  scale_y_continuous(
    breaks = seq(-450, 1000, by = 100),
    minor_breaks = NULL,
    
    # Negative side is a graphical convention;
    # display the actual interaction count
    labels = function(x) abs(x),
    
    expand = c(0, 0)
  ) +
  
  labs(
    title = "Differential Myeloid Ligand–Receptor Interactions in SSc",
    y = "Number of significant L–R interactions",
    x = NULL
  ) +
  
  # ----------------------------------------------------------
# Theme
# ----------------------------------------------------------

theme_bw() +
  
  theme(
    # Horizontal grid lines only
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    panel.grid.major.y = element_line(),
    panel.grid.minor.y = element_blank(),
    
    plot.title = element_text(
      hjust = 0.5,
      face = "bold",
      size = 13
    ),
    
    axis.text.x = element_text(
      size = 8,
      face = "bold"
    ),
    
    axis.text.y = element_text(
      size = 8
    ),
    
    axis.title.y = element_text(
      size = 11
    ),
    
    legend.title = element_text(
      face = "bold"
    ),
    
    legend.background = element_blank(),
    
    legend.box.background = element_rect(
      colour = "black"
    ),
    
    panel.border = element_rect(
      color = "black",
      linetype = "solid",
      linewidth = 0.25
    ),
    
    panel.spacing = unit(
      0,
      "pt"
    ),
    
    strip.text = element_text(
      size = 11,
      face = "plain",
      color = "black"
    ),
    
    strip.placement = "outside"
  )

p





ggsave(filename = "SSH_old_R_CtC_Myeloid_LR_Perturbation_03_09_2026.png",
       plot = p,
       device = "png",
       path = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/",
       width = 7,
       height = 5,
       dpi = 300,
       units = "in")










