# ============================================================
# MACROPHAGE -> IMMUNE NICHES ANALYSIS
# Heatmap + dot plot
# Publication-figure ready
# ============================================================

# ============================================================
# LIBRARIES
# ============================================================

library(dplyr)
library(tidyr)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(grid)
library(ggplot2)
library(forcats)
library(scales)

# ============================================================
# LOAD DATA
# ============================================================

setwd("/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/RDS")

CtC.mark.df <- read.csv(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_NICHES_CtC.mark.df_SSc_vs_Ctrl_DEGs_Sending&Receiving_Cell_03_09_2026.csv"
)

# ============================================================
# 1. RECEIVING CELL TYPES TO EXCLUDE
# ============================================================

remove_receivers_Imm <- c(
  "S100B+/CD8+ T",
  "pDC",
  "Plasma",
  "IFN-I T"
)

# ============================================================
# 2. ALL SIGNIFICANT MACROPHAGE -> IMMUNE L-R INTERACTIONS
# ============================================================

Mf_Imm_all_plot <- CtC.mark.df %>%
  filter(
    SendingType == "Mf",
    CellClassReceiving == "Immune",
    !ReceivingType %in% remove_receivers_Imm,
    !is.na(ReceivingType),
    !is.na(LigRecept)
  ) %>%
  filter(
    p_val_adj < 0.05,
    avg_log2FC > 1,
    ratio > 1.5
  ) %>%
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
    signed_log2FC = ifelse(
      Disease_Status == "SSc",
      avg_log2FC,
      -avg_log2FC
    )
  )

# ============================================================
# SANITY CHECKS
# ============================================================

sort(unique(Mf_Imm_all_plot$ReceivingType))

intersect(
  unique(Mf_Imm_all_plot$ReceivingType),
  remove_receivers_Imm
)

# Should return character(0)

# ============================================================
# 3. NUMBER OF DIFFERENTIAL L-R PAIRS BEFORE TOP-5
# ============================================================

Mf_Imm_all_plot %>%
  count(
    ReceivingType,
    SSc_direction
  ) %>%
  arrange(
    ReceivingType,
    SSc_direction
  )

# ============================================================
# 4. SELECT TOP 5 PER RECEIVER PER DIRECTION
# ============================================================

Mf_Imm_top <- Mf_Imm_all_plot %>%
  group_by(
    ReceivingType,
    SSc_direction
  ) %>%
  slice_max(
    order_by = avg_log2FC,
    n = 5,
    with_ties = FALSE
  ) %>%
  ungroup() %>%
  arrange(
    ReceivingType,
    SSc_direction,
    desc(avg_log2FC)
  )

# Inspect selected interactions
Mf_Imm_top %>%
  select(
    ReceivingType,
    SSc_direction,
    LigRecept,
    avg_log2FC,
    signed_log2FC,
    p_val_adj,
    ratio
  ) %>%
  print(n = Inf)

# Check number selected per receiver/direction
Mf_Imm_top %>%
  count(
    ReceivingType,
    SSc_direction
  )

# ============================================================
# 5. SAVE TOP-5 FEATURE SELECTION
# ============================================================

write.csv(
  Mf_Imm_top,
  file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Imm/Mf_Imm_TOP5_per_receiver_per_direction_EXCLUDING_RARE.csv",
  row.names = FALSE
)

# ============================================================
# 6. UNION OF ALL L-R PAIRS SELECTED BY TOP-5 RULE
# ============================================================

selected_LR_Imm <- unique(
  Mf_Imm_top$LigRecept
)

length(selected_LR_Imm)

# ============================================================
# 7. RETRIEVE EFFECTS OF SELECTED L-R PAIRS ACROSS ALL
# INCLUDED IMMUNE RECEIVING CELL TYPES
# ============================================================

Mf_Imm_effect_long <- Mf_Imm_all_plot %>%
  filter(
    LigRecept %in% selected_LR_Imm
  ) %>%
  group_by(
    LigRecept,
    ReceivingType
  ) %>%
  slice_max(
    order_by = abs(signed_log2FC),
    n = 1,
    with_ties = FALSE
  ) %>%
  ungroup()

# ============================================================
# 8. SET BIOLOGICAL RECEIVING-CELL ORDER
# ============================================================

preferred_receiver_order_Imm <- c(
  "Mf",
  "CD14+ Mo",
  "CD16+ Mo",
  "DC",
  "B",
  "T",
  "Naive T",
  "sT_eff",
  "NK/gdT",
  "Mast"
)

receiver_order_Imm <- preferred_receiver_order_Imm[
  preferred_receiver_order_Imm %in%
    unique(Mf_Imm_effect_long$ReceivingType)
]

receiver_order_Imm

# Compatibility object for the combined publication script
receiver_order <- receiver_order_Imm

# ============================================================
# 9. CREATE SIGNED LOG2FC MATRIX
# ============================================================

Mf_Imm_effect_matrix <- Mf_Imm_effect_long %>%
  select(
    LigRecept,
    ReceivingType,
    signed_log2FC
  ) %>%
  pivot_wider(
    names_from = ReceivingType,
    values_from = signed_log2FC,
    values_fill = NA_real_
  ) %>%
  column_to_rownames("LigRecept") %>%
  as.matrix()

Mf_Imm_effect_matrix <- Mf_Imm_effect_matrix[
  ,
  receiver_order_Imm,
  drop = FALSE
]

# ============================================================
# 10. INITIAL ROW ORDER BY MAXIMUM ABSOLUTE EFFECT
# ============================================================

row_strength_Imm <- apply(
  abs(Mf_Imm_effect_matrix),
  1,
  function(x) {
    max(x, na.rm = TRUE)
  }
)

Mf_Imm_effect_matrix <- Mf_Imm_effect_matrix[
  order(
    row_strength_Imm,
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]

# ============================================================
# 11. CREATE SEPARATE MATRIX FOR ROW CLUSTERING
# ============================================================

Mf_Imm_cluster_matrix <- Mf_Imm_effect_matrix

Mf_Imm_cluster_matrix[
  !is.finite(Mf_Imm_cluster_matrix)
] <- NA

Mf_Imm_cluster_matrix[
  is.na(Mf_Imm_cluster_matrix)
] <- 0

Mf_Imm_row_hclust <- hclust(
  dist(Mf_Imm_cluster_matrix)
)

# IMPORTANT:
# Save actual clustered L-R order for the dot plot and
# combined publication figure
Mf_Imm_clustered_LR_order <- rownames(
  Mf_Imm_effect_matrix
)[
  Mf_Imm_row_hclust$order
]

Mf_Imm_clustered_LR_order

# ============================================================
# 12. ROBUST SYMMETRIC COLOR SCALE
# ============================================================

effect_limit_Imm <- as.numeric(
  quantile(
    abs(Mf_Imm_effect_matrix),
    probs = 0.95,
    na.rm = TRUE
  )
)

effect_col_Imm <- colorRamp2(
  c(
    -effect_limit_Imm,
    0,
    effect_limit_Imm
  ),
  c(
    "#2166AC",
    "white",
    "#B2182B"
  )
)

effect_limit_Imm

# ============================================================
# 13. CUSTOM HEATMAP LEGEND
# ============================================================

Mf_Imm_effect_lgd <- Legend(
  col_fun = effect_col_Imm,
  title = "SSc vs Control log2FC",
  title_gp = gpar(
    fontsize = 9,
    fontface = "bold"
  ),
  title_position = "topleft",
  title_gap = unit(
    6,
    "mm"
  ),
  at = c(
    -effect_limit_Imm,
    0,
    effect_limit_Imm
  ),
  labels = c(
    "Decreased\nin SSc",
    "0",
    "Increased\nin SSc"
  ),
  labels_gp = gpar(
    fontsize = 8
  )
)

# ============================================================
# 14. CREATE HEATMAP
# ============================================================

Mf_Imm_effect_ht <- Heatmap(
  Mf_Imm_effect_matrix,
  name = "SSc vs Control log2FC",
  col = effect_col_Imm,
  na_col = "grey97",
  
  cluster_rows = Mf_Imm_row_hclust,
  cluster_columns = FALSE,
  
  show_row_dend = FALSE,
  
  show_row_names = TRUE,
  row_names_side = "left",
  row_names_gp = gpar(
    fontsize = 7
  ),
  row_names_max_width = unit(
    5,
    "cm"
  ),
  
  row_title = "Ligand—Receptor Pair",
  row_title_side = "left",
  row_title_rot = 90,
  row_title_gp = gpar(
    fontsize = 10
  ),
  
  show_column_names = TRUE,
  column_names_gp = gpar(
    fontsize = 9
  ),
  column_names_rot = 45,
  
  show_heatmap_legend = FALSE,
  border = TRUE
)

# ============================================================
# 15. DRAW HEATMAP INTERACTIVELY
# ============================================================

draw(
  Mf_Imm_effect_ht,
  heatmap_legend_list = list(
    Mf_Imm_effect_lgd
  ),
  heatmap_legend_side = "right",
  padding = unit(
    c(5, 5, 5, 5),
    "mm"
  )
)

# ============================================================
# 16. DYNAMIC HEATMAP DIMENSIONS
# ============================================================

n_LR_Imm <- nrow(
  Mf_Imm_effect_matrix
)

n_receivers_Imm <- ncol(
  Mf_Imm_effect_matrix
)

heatmap_height_Imm <- max(
  7,
  2.5 + n_LR_Imm * 0.14
)

heatmap_width_Imm <- max(
  9,
  5 + n_receivers_Imm * 0.65
)

heatmap_height_Imm
heatmap_width_Imm

# ============================================================
# 17. SAVE HEATMAP PDF
# ============================================================

pdf(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Imm/Mf_Imm_TOP5_differential_effect_heatmap.pdf",
  width = heatmap_width_Imm,
  height = heatmap_height_Imm
)

draw(
  Mf_Imm_effect_ht,
  heatmap_legend_list = list(
    Mf_Imm_effect_lgd
  ),
  heatmap_legend_side = "right",
  padding = unit(
    c(5, 5, 5, 5),
    "mm"
  )
)

dev.off()

# ============================================================
# 18. SAVE HEATMAP PNG
# ============================================================

png(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Imm/Mf_Imm_TOP5_differential_effect_heatmap.png",
  width = heatmap_width_Imm,
  height = heatmap_height_Imm,
  units = "in",
  res = 600
)

draw(
  Mf_Imm_effect_ht,
  heatmap_legend_list = list(
    Mf_Imm_effect_lgd
  ),
  heatmap_legend_side = "right",
  padding = unit(
    c(5, 5, 5, 5),
    "mm"
  )
)

dev.off()

# ============================================================
# 19. CREATE DOT-PLOT DATA EXPLICITLY
# ============================================================

Mf_Imm_dot_full <- Mf_Imm_effect_long %>%
  mutate(
    neg_log10_p = -log10(
      pmax(
        p_val_adj,
        .Machine$double.xmin
      )
    ),
    
    # Cap visual dot size at adjusted P <= 0.0001
    # Values smaller than 0.0001 retain their original P values
    # in the data but share the maximum displayed dot size.
    neg_log10_p_plot = pmin(
      neg_log10_p,
      -log10(0.0001)
    )
  ) %>%
  filter(
    !is.na(neg_log10_p),
    is.finite(neg_log10_p),
    !is.na(neg_log10_p_plot),
    is.finite(neg_log10_p_plot),
    !is.na(signed_log2FC),
    !is.na(LigRecept),
    !is.na(ReceivingType)
  )

# ============================================================
# 20. CHECK P-VALUE RANGE
# ============================================================

Mf_Imm_dot_full %>%
  summarise(
    min_padj = min(
      p_val_adj,
      na.rm = TRUE
    ),
    max_padj = max(
      p_val_adj,
      na.rm = TRUE
    ),
    min_neglog10 = min(
      neg_log10_p,
      na.rm = TRUE
    ),
    max_neglog10 = max(
      neg_log10_p,
      na.rm = TRUE
    ),
    min_neglog10_plot = min(
      neg_log10_p_plot,
      na.rm = TRUE
    ),
    max_neglog10_plot = max(
      neg_log10_p_plot,
      na.rm = TRUE
    )
  )

# max_neglog10_plot should be <= 4

# ============================================================
# 21. USE SAME ROW ORDER AS HEATMAP
# ============================================================

Mf_Imm_dot_full <- Mf_Imm_dot_full %>%
  mutate(
    LigRecept = factor(
      LigRecept,
      levels = rev(
        Mf_Imm_clustered_LR_order
      )
    ),
    ReceivingType = factor(
      ReceivingType,
      levels = receiver_order_Imm
    )
  )

# ============================================================
# 22. USE SAME COLOR SCALE AS HEATMAP
# ============================================================

effect_limit_dot_Imm <- effect_limit_Imm

# ============================================================
# 23. CREATE DOT PLOT
# ============================================================

Mf_Imm_dotplot <- ggplot(
  Mf_Imm_dot_full,
  aes(
    x = ReceivingType,
    y = LigRecept
  )
) +
  geom_point(
    aes(
      size = neg_log10_p_plot,
      fill = signed_log2FC
    ),
    shape = 21,
    color = "grey30",
    stroke = 0.3
  ) +
  
  # ----------------------------------------------------------
# Effect size and direction
# ----------------------------------------------------------

scale_fill_gradient2(
  low = "#2166AC",
  mid = "white",
  high = "#B2182B",
  midpoint = 0,
  limits = c(
    -effect_limit_dot_Imm,
    effect_limit_dot_Imm
  ),
  oob = scales::squish,
  name = "SSc vs Control\nlog2FC",
  breaks = c(
    -effect_limit_dot_Imm,
    0,
    effect_limit_dot_Imm
  ),
  labels = c(
    "Decreased\nin SSc",
    "0",
    "Increased\nin SSc"
  )
) +
  
  # ----------------------------------------------------------
# Statistical significance
#
# Dot size is based on -log10(adjusted P), but the reader
# sees original adjusted P values in the legend.
#
# Values <= 0.0001 share the maximum displayed dot size.
# ----------------------------------------------------------

scale_size_continuous(
  name = "Adjusted P value",
  breaks = -log10(
    c(
      0.05,
      0.01,
      0.001,
      0.0001
    )
  ),
  labels = c(
    "0.05",
    "0.01",
    "0.001",
    "≤0.0001"
  ),
  limits = c(
    -log10(0.05),
    -log10(0.0001)
  ),
  range = c(
    1.2,
    6
  )
) +
  
  # ----------------------------------------------------------
# Guides
# ----------------------------------------------------------

guides(
  fill = guide_colorbar(
    title.position = "top",
    title.hjust = 0.5,
    barheight = unit(
      35,
      "mm"
    ),
    barwidth = unit(
      4,
      "mm"
    )
  ),
  size = guide_legend(
    title.position = "top",
    title.hjust = 0.5
  )
) +
  
  # ----------------------------------------------------------
# Labels
# ----------------------------------------------------------

labs(
  x = "Receiving Cell Type",
  y = "Ligand—Receptor Pair"
) +
  
  # ----------------------------------------------------------
# Theme
# ----------------------------------------------------------

theme_minimal(
  base_size = 11
) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      size = 9
    ),
    axis.text.y = element_text(
      size = 6.5
    ),
    panel.grid.major = element_line(
      color = "grey92",
      linewidth = 0.3
    ),
    panel.grid.minor = element_blank(),
    legend.title = element_text(
      size = 9,
      face = "bold",
      margin = margin(
        b = 12
      )
    ),
    legend.text = element_text(
      size = 8
    )
  )

Mf_Imm_dotplot

# ============================================================
# 24. DYNAMIC DOT-PLOT DIMENSIONS
# ============================================================

n_LR_dot_Imm <- length(
  levels(
    Mf_Imm_dot_full$LigRecept
  )
)

n_receivers_dot_Imm <- length(
  levels(
    Mf_Imm_dot_full$ReceivingType
  )
)

dot_height_Imm <- max(
  6,
  2 + n_LR_dot_Imm * 0.16
)

dot_width_Imm <- max(
  7,
  4 + n_receivers_dot_Imm * 0.9
)

dot_height_Imm
dot_width_Imm

# ============================================================
# 25. SAVE DOT PLOT PDF
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Imm/Mf_Imm_TOP5_dotplot.pdf",
  plot = Mf_Imm_dotplot,
  width = dot_width_Imm,
  height = dot_height_Imm,
  units = "in"
)

# ============================================================
# 26. SAVE DOT PLOT PNG
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Imm/Mf_Imm_TOP5_dotplot.png",
  plot = Mf_Imm_dotplot,
  width = dot_width_Imm,
  height = dot_height_Imm,
  units = "in",
  dpi = 600
)

# ============================================================
# 27. FINAL CHECK: OBJECTS REQUIRED FOR COMBINED A4 FIGURE
# ============================================================

required_Imm_objects <- c(
  "Mf_Imm_dot_full",
  "Mf_Imm_clustered_LR_order",
  "receiver_order_Imm",
  "receiver_order",
  "Mf_Imm_effect_matrix",
  "Mf_Imm_dotplot"
)

data.frame(
  object = required_Imm_objects,
  exists = sapply(
    required_Imm_objects,
    exists
  )
)
