library(Seurat)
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


#Load in files
setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS")
cell.to.system <- readRDS("SSH_old_R_cell.to.system_PatientImputed_PatientSplit_03_09_2026.rds")
system.to.cell <- readRDS("SSH_old_R_system.to.cell.PatientImputed_PatientSplit_03_09_2026.rds")

CtS.mark.df <- read.csv(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/StC_and_CtS/SSH_old_R_CtS.mark.df_03_09_2026.csv")
StC.mark.df <- read.csv(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/StC_and_CtS/SSH_old_R_StC.mark.df_03_09_2026.csv")
Sys.perturb <- read.csv(file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/StC_and_CtS/SSH_Old_R_NICHES_Sys.perturb_03_09_2026.csv")


####################################################################
##                       1st time pipeline:                       ##
##         Run this to generate required files for plotting       ##
####################################################################

# ============================================================
# 1. Helper function to get marker table from a NICHES assay
# ============================================================
set.seed(1234)
make_niches_markdf <- function(
    obj,
    split.by,
    role.label,
    min.pct = 0.1,
    logfc.threshold = 0.01
) {
  
  Idents(obj) <- "Clustlabs"
  obj.list <- SplitObject(obj, split.by = split.by)
  
  markers <- list()
  
  for (i in seq_along(obj.list)) {
    message(role.label, " : ", names(obj.list)[i])
    
    Idents(obj.list[[i]]) <- "Disease_Status"
    
    tempmarker <- FindAllMarkers(
      obj.list[[i]],
      only.pos = TRUE,
      min.pct = min.pct,
      logfc.threshold = logfc.threshold,
      slot = "data"
    )
    
    if (nrow(tempmarker) > 0) {
      tempmarker <- tempmarker %>%
        mutate(
          CellType = names(obj.list)[i],
          LigRecept = gene,
          ratio = pct.1 / pct.2,
          InteractionRole = role.label
        )
      
      markers[[names(obj.list)[i]]] <- tempmarker
    } else {
      message("No DE L-R interactions identified for ", names(obj.list)[i])
    }
  }
  
  mark.df <- bind_rows(markers, .id = "OriginalListElement") %>%
    select(
      p_val,
      avg_log2FC,
      pct.1,
      pct.2,
      p_val_adj,
      LigRecept,
      Disease_Status = cluster,
      CellType,
      ratio,
      InteractionRole,
      OriginalListElement
    ) %>%
    filter(p_val_adj < 0.05)
  
  return(list(
    markers = markers,
    mark.df = mark.df
  ))
}

# ============================================================
# 2. Run separately for CtS and StC
# ============================================================

# Cell-to-System = myeloid cell is the sender
CtS.out <- make_niches_markdf(
  obj = cell.to.system,
  split.by = "SendingType",
  role.label = "Sending",
  min.pct = 0.1,
  logfc.threshold = 0.01
)

CtS.mark.df <- CtS.out$mark.df
write.csv(CtS.mark.df, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_CtS.mark.df_03_09_2026.csv")

# System-to-Cell = myeloid cell is the receiver
StC.out <- make_niches_markdf(
  obj = system.to.cell,
  split.by = "ReceivingType",
  role.label = "Receiving",
  min.pct = 0.1,
  logfc.threshold = 0.01
)

StC.mark.df <- StC.out$mark.df
write.csv(StC.mark.df, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS/SSH_old_R_StC.mark.df_03_09_2026.csv")

# ------------------------------------------------------------
# Explicitly identify what each NICHES assay represents
# ------------------------------------------------------------

CtS.forplot <- CtS.mark.df %>%
  ungroup() %>%
  mutate(
    InteractionRole = "Sending"
  )

StC.forplot <- StC.mark.df %>%
  ungroup() %>%
  mutate(
    InteractionRole = "Receiving"
  )

# ============================================================
# 3. Combine into one perturbation summary dataframe
# ============================================================

Sys.perturb <- bind_rows(
  CtS.forplot,
  StC.forplot
) %>%
  
  ungroup() %>%
  
  # Keep only your four myeloid populations
  filter(
    CellType %in% c(
      "CD14+ Mo",
      "DC",
      "Mf",
      "CD16+ Mo"
    )
  ) %>%
  
  # Count significant L-R interactions
  count(
    CellType,
    InteractionRole,
    Disease_Status,
    name = "Number_of_LR"
  ) %>%
  
  # Convert cell names
  mutate(
    CellType = recode(
      as.character(CellType),
      "CD14+ Mo" = "CD14+ Monocyte",
      "DC"       = "Dendritic Cell",
      "Mf"       = "Macrophage",
      "CD16+ Mo" = "CD16+ Monocyte"
    ),
    
    CellType = factor(
      CellType,
      levels = c(
        "CD14+ Monocyte",
        "Dendritic Cell",
        "Macrophage",
        "CD16+ Monocyte"
      )
    ),
    
    InteractionRole = factor(
      InteractionRole,
      levels = c("Sending", "Receiving")
    )
  ) %>%
  
  # Direction relative to SSc
  mutate(
    SSc_direction = ifelse(
      Disease_Status == "SSc",
      "Increased in SSc",
      "Decreased in SSc"
    ),
    
    SSc_direction = factor(
      SSc_direction,
      levels = c(
        "Increased in SSc",
        "Decreased in SSc"
      )
    ),
    
    # Negative ONLY so decreased-in-SSc bars plot below zero
    Number_of_LR = ifelse(
      Disease_Status == "Control",
      -Number_of_LR,
      Number_of_LR
    )
  )
Sys.perturb
write.csv(Sys.perturb, file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/StC_and_CtS/SSH_Old_R_NICHES_Sys.perturb_03_09_2026.csv")

####################################################################
##                   START HERE IF PIPELINE                       ##
##                         ALREADY DONE                           ##
####################################################################

# ============================================================
# 4. Dynamic labels, totals, and plot limits
# ============================================================

# Largest observed CtS / StC count
max_abs_LR <- max(
  abs(Sys.perturb$Number_of_LR),
  na.rm = TRUE
)

# Dynamic spacing unit based on current dataset
annotation_unit <- max(
  5,
  0.04 * max_abs_LR
)

bar_label_gap     <- annotation_unit * 0.8
overall_total_gap <- annotation_unit * 2.5
outer_plot_pad    <- annotation_unit * 1.5


# ------------------------------------------------------------
# Labels for each individual Sending / Receiving bar
# ------------------------------------------------------------

bar.labels <- Sys.perturb %>%
  mutate(
    label = paste0(
      "n=",
      abs(Number_of_LR)
    ),
    
    y_label = ifelse(
      Number_of_LR >= 0,
      Number_of_LR + bar_label_gap,
      Number_of_LR - bar_label_gap
    )
  )


# ------------------------------------------------------------
# Find the outermost bar-label position in each facet
# ------------------------------------------------------------

facet.edges <- bar.labels %>%
  group_by(CellType) %>%
  summarise(
    
    pos_label_edge = max(
      c(
        0,
        y_label[SSc_direction == "Increased in SSc"]
      ),
      na.rm = TRUE
    ),
    
    neg_label_edge = min(
      c(
        0,
        y_label[SSc_direction == "Decreased in SSc"]
      ),
      na.rm = TRUE
    ),
    
    .groups = "drop"
  )


# ------------------------------------------------------------
# Overall CellType totals:
# Sending + Receiving combined
# ------------------------------------------------------------

facet.totals <- Sys.perturb %>%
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
  
  left_join(
    facet.edges,
    by = "CellType"
  ) %>%
  
  mutate(
    
    # halfway between Sending = 1 and Receiving = 2
    x = 1.5,
    
    # preliminary dynamic position outside individual bar labels
    y_raw = ifelse(
      SSc_direction == "Increased in SSc",
      pos_label_edge + overall_total_gap,
      neg_label_edge - overall_total_gap
    ),
    
    label = ifelse(
      SSc_direction == "Increased in SSc",
      paste0("Total increased: n=", total),
      paste0("Total decreased: n=", total)
    )
  )


# ------------------------------------------------------------
# Align overall totals across all four facets
# ------------------------------------------------------------

overall_top_y <- max(
  facet.totals$y_raw[
    facet.totals$SSc_direction == "Increased in SSc"
  ],
  na.rm = TRUE
)

overall_bottom_y <- min(
  facet.totals$y_raw[
    facet.totals$SSc_direction == "Decreased in SSc"
  ],
  na.rm = TRUE
)

facet.totals <- facet.totals %>%
  mutate(
    y = ifelse(
      SSc_direction == "Increased in SSc",
      overall_top_y,
      overall_bottom_y
    )
  )


# ------------------------------------------------------------
# Dynamic y-axis limits
# ------------------------------------------------------------

plot_y_top <- max(
  Sys.perturb$Number_of_LR,
  bar.labels$y_label,
  facet.totals$y,
  na.rm = TRUE
) + outer_plot_pad

plot_y_bottom <- min(
  Sys.perturb$Number_of_LR,
  bar.labels$y_label,
  facet.totals$y,
  na.rm = TRUE
) - outer_plot_pad


# Round outward to nearest 50 
plot_y_top <- ceiling(plot_y_top / 50) * 50
plot_y_bottom <- floor(plot_y_bottom / 50) * 50

# ============================================================
# 5. Facet strip colors
# ============================================================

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

celltype.cols <- c(
  "CD14+ Monocyte" = "#Baa9c9",
  "Dendritic Cell" = "#48b852",
  "Macrophage" = "#e2b7b3",
  "CD16+ Monocyte" = "#3dbbc7"
)


# ============================================================
# 6. Plot
# ============================================================

p.sys <- ggplot(
  Sys.perturb,
  aes(
    x = InteractionRole,
    y = Number_of_LR,
    fill = CellType,
    pattern = SSc_direction
  )
) +
  
  geom_bar_pattern(
    stat = "identity",
    width = 0.72,
    color = "white",
    linewidth = 0,
    pattern_spacing = 0.02,
    pattern_alpha = 0.5,
    pattern_frequency = 5,
    pattern_fill = NA,
    pattern_angle = 45
  ) +
  
  # one label per bar
  geom_text(
    data = bar.labels %>% filter(Number_of_LR != 0),
    aes(
      x = InteractionRole,
      y = y_label,
      label = label
    ),
    inherit.aes = FALSE,
    size = 2.8,
    colour = "grey25"
  ) +
  #expand text drawing area for dynamic totals text labels
  scale_x_discrete(
    expand = expansion(add = 0.5)
  ) +
  
  # facet-level totals (ggfittext for dynamic resizing depending on output dimensions)
  ggfittext::geom_fit_text(
    data = facet.totals,
    aes(
      xmin = 0.52,
      xmax = 2.48,
      y = y,
      label = label
    ),
    inherit.aes = FALSE,
    
    # Give the text a real physical vertical space
    height = grid::unit(7, "mm"),
    
    # Almost no wasted space inside the fitting box
    padding.x = grid::unit(0.5, "mm"),
    padding.y = grid::unit(0.2, "mm"),
    
    # Publication-readable size
    size = 9,
    min.size = 7,
    
    grow = FALSE,
    reflow = FALSE,
    
    fontface = "bold",
    colour = "black",
    show.legend = FALSE
  ) +
  
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    linewidth = 0.4
  ) +
  
  scale_fill_manual(
    values = celltype.cols,
    guide = "none"
  ) +
  
  scale_pattern_manual(
    name = "Direction in SSc",
    values = c(
      "Increased in SSc" = "none",
      "Decreased in SSc" = "stripe"
    )
  ) +
  
  guides(
    pattern = guide_legend(
      override.aes = list(fill = "grey70")
    )
  ) +
  
  coord_cartesian(
    ylim = c(
      plot_y_bottom,
      plot_y_top
    )
  ) +
  
  facet_wrap2(
    vars(CellType),
    strip = strip,
    nrow = 1
  ) +
  
  scale_y_continuous(
    breaks = seq(
      from = plot_y_bottom,
      to = plot_y_top,
      by = 100
    ),
    minor_breaks = NULL,
    labels = function(x) abs(x),
    expand = c(0, 0)
  ) +
  
  labs(
    title = NULL, #"Global Myeloid Ligand–Receptor Perturbation in SSc"
    subtitle = NULL, #"Sending = Cell-to-System   |   Receiving = System-to-Cell"
    x = NULL,
    y = "Number of significant L–R interactions"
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

p.sys

# ============================================================
# 6. Save Images
# ============================================================
setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/StC_and_CtS")
# Cell-to-System / System-to-Cell
ggsave(
  filename = "CtS_StC_plot.pdf",
  plot = p.sys,
  width = 10,
  height = 6.5,
  units = "in",
  device = cairo_pdf,
  bg = "white"
)

ggsave(
  filename = "CtS_StC_plot.png",
  plot = p.sys,
  width = 10,
  height = 6.5,
  units = "in",
  dpi = 600,
  bg = "white"
)
