# ============================================================
# MACROPHAGE -> MESENCHYME NICHES ANALYSIS
# Heatmap + dot plot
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
  file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/SSH_old_R_NICHES_CtC.mark.df_SSc_vs_Ctrl_DEGs_Sending&Receiving_Cell_03_09_2026.csv"
)

# ============================================================
# 1. DEFINE MESENCHYMAL RECEIVING CELL TYPES
# ============================================================

mesenchyme_receivers <- c(
  "Fibro_COCH",
  "Fibro_COMP/SFRP2/PTGDS",
  "Fibro_EGR1/EFEMP1",
  "Fibro_LGR5",
  "Fibro_POSTN",
  "Fibro_PTGDS",
  "Fibro_SFRP1",
  "Pericyte",
  "SMC"
)

# ============================================================
# 2. ALL SIGNIFICANT MACROPHAGE -> MESENCHYME L-R INTERACTIONS
# ============================================================

Mf_Mes_all_plot <- CtC.mark.df %>%
  filter(
    SendingType == "Mf",
    CellClassReceiving == "Mesenchyme",
    ReceivingType %in% mesenchyme_receivers,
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

sort(
  unique(
    Mf_Mes_all_plot$ReceivingType
  )
)

# Confirm all observed receiving types are in expected list
setdiff(
  unique(Mf_Mes_all_plot$ReceivingType),
  mesenchyme_receivers
)

# Confirm which expected populations are represented
setdiff(
  mesenchyme_receivers,
  unique(Mf_Mes_all_plot$ReceivingType)
)

# ============================================================
# 3. NUMBER OF DIFFERENTIAL L-R PAIRS BEFORE TOP-5 SELECTION
# ============================================================

Mf_Mes_all_plot %>%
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

Mf_Mes_top <- Mf_Mes_all_plot %>%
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

# ============================================================
# INSPECT TOP INTERACTIONS
# ============================================================

Mf_Mes_top %>%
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
Mf_Mes_top %>%
  count(
    ReceivingType,
    SSc_direction
  )

# ============================================================
# 5. SAVE TOP-5 FEATURE SELECTION
# ============================================================

write.csv(
  Mf_Mes_top,
  file = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Mes/Mf_Mes_TOP5_per_receiver_per_direction.csv",
  row.names = FALSE
)

# ============================================================
# 6. UNION OF ALL L-R PAIRS SELECTED BY TOP-5 RULE
# ============================================================

selected_LR_Mes <- unique(
  Mf_Mes_top$LigRecept
)

length(
  selected_LR_Mes
)

# ============================================================
# 7. RETRIEVE EFFECTS OF SELECTED L-R PAIRS ACROSS ALL
# MESENCHYMAL RECEIVING CELL TYPES
# ============================================================

Mf_Mes_effect_long <- Mf_Mes_all_plot %>%
  filter(
    LigRecept %in% selected_LR_Mes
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

preferred_receiver_order_Mes <- c(
  "Fibro_COCH",
  "Fibro_COMP/SFRP2/PTGDS",
  "Fibro_EGR1/EFEMP1",
  "Fibro_LGR5",
  "Fibro_POSTN",
  "Fibro_PTGDS",
  "Fibro_SFRP1",
  "Pericyte",
  "SMC"
)

receiver_order_Mes <- preferred_receiver_order_Mes[
  preferred_receiver_order_Mes %in%
    unique(Mf_Mes_effect_long$ReceivingType)
]

receiver_order_Mes

# ============================================================
# 9. CREATE SIGNED LOG2FC MATRIX
# ============================================================

Mf_Mes_effect_matrix <- Mf_Mes_effect_long %>%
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
  column_to_rownames(
    "LigRecept"
  ) %>%
  as.matrix()

Mf_Mes_effect_matrix <- Mf_Mes_effect_matrix[
  ,
  receiver_order_Mes,
  drop = FALSE
]

# ============================================================
# 10. ORDER ROWS INITIALLY BY MAXIMUM ABSOLUTE EFFECT
# ============================================================

row_strength_Mes <- apply(
  abs(Mf_Mes_effect_matrix),
  1,
  function(x) {
    max(
      x,
      na.rm = TRUE
    )
  }
)

Mf_Mes_effect_matrix <- Mf_Mes_effect_matrix[
  order(
    row_strength_Mes,
    decreasing = TRUE
  ),
  ,
  drop = FALSE
]

# ============================================================
# 11. CREATE SEPARATE MATRIX FOR ROW CLUSTERING
# ============================================================

Mf_Mes_cluster_matrix <- Mf_Mes_effect_matrix

Mf_Mes_cluster_matrix[
  !is.finite(Mf_Mes_cluster_matrix)
] <- NA

Mf_Mes_cluster_matrix[
  is.na(Mf_Mes_cluster_matrix)
] <- 0

Mf_Mes_row_hclust <- hclust(
  dist(
    Mf_Mes_cluster_matrix
  )
)

# Store clustered row order so dot plot can match heatmap
Mf_Mes_clustered_LR_order <- rownames(
  Mf_Mes_effect_matrix
)[
  Mf_Mes_row_hclust$order
]

# ============================================================
# 12. ROBUST SYMMETRIC COLOR SCALE
# 95th percentile improves contrast without changing data
# ============================================================

effect_limit_Mes <- as.numeric(
  quantile(
    abs(Mf_Mes_effect_matrix),
    probs = 0.95,
    na.rm = TRUE
  )
)

effect_col_Mes <- colorRamp2(
  c(
    -effect_limit_Mes,
    0,
    effect_limit_Mes
  ),
  c(
    "#2166AC",
    "white",
    "#B2182B"
  )
)

effect_limit_Mes

# ============================================================
# 13. CREATE CUSTOM HEATMAP LEGEND
# ============================================================

Mf_Mes_effect_lgd <- Legend(
  col_fun = effect_col_Mes,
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
    -effect_limit_Mes,
    0,
    effect_limit_Mes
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

Mf_Mes_effect_ht <- Heatmap(
  Mf_Mes_effect_matrix,
  name = "Signed log2FC",
  col = effect_col_Mes,
  na_col = "grey97",
  
  cluster_rows = Mf_Mes_row_hclust,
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
  Mf_Mes_effect_ht,
  heatmap_legend_list = list(
    Mf_Mes_effect_lgd
  ),
  heatmap_legend_side = "right",
  padding = unit(
    c(5, 5, 5, 5),
    "mm"
  )
)

# ============================================================
# 16. DYNAMIC HEATMAP OUTPUT DIMENSIONS
# ============================================================

n_LR_Mes <- nrow(
  Mf_Mes_effect_matrix
)

n_receivers_Mes <- ncol(
  Mf_Mes_effect_matrix
)

heatmap_height_Mes <- max(
  7,
  2.5 + n_LR_Mes * 0.14
)

heatmap_width_Mes <- max(
  9,
  5 + n_receivers_Mes * 0.65
)

heatmap_height_Mes
heatmap_width_Mes

# ============================================================
# 17. SAVE HEATMAP PDF
# ============================================================

pdf(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Mes/Mf_Mes_TOP5_differential_effect_heatmap.pdf",
  width = heatmap_width_Mes,
  height = heatmap_height_Mes
)

draw(
  Mf_Mes_effect_ht,
  heatmap_legend_list = list(
    Mf_Mes_effect_lgd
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
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Mes/Mf_Mes_TOP5_differential_effect_heatmap.png",
  width = heatmap_width_Mes,
  height = heatmap_height_Mes,
  units = "in",
  res = 600
)

draw(
  Mf_Mes_effect_ht,
  heatmap_legend_list = list(
    Mf_Mes_effect_lgd
  ),
  heatmap_legend_side = "right",
  padding = unit(
    c(5, 5, 5, 5),
    "mm"
  )
)

dev.off()

# ============================================================
# DOT PLOT
# Macrophage -> Mesenchyme L-R signaling
# Color = signed log2FC
# Size = adjusted P value
# ============================================================

# ============================================================
# 19. CREATE DOT-PLOT DATA
# ============================================================

Mf_Mes_dot_full <- Mf_Mes_effect_long %>%
  mutate(
    neg_log10_p = -log10(
      pmax(
        p_val_adj,
        .Machine$double.xmin
      )
    ),
    
    # Cap visual size at adjusted P <= 0.0001.
    # Smaller P values remain in the underlying data but
    # receive the same maximum dot size.
    neg_log10_p_plot = pmin(
      neg_log10_p,
      -log10(0.0001)
    )
  ) %>%
  filter(
    !is.na(neg_log10_p),
    is.finite(neg_log10_p),
    !is.na(signed_log2FC)
  )

# ============================================================
# 20. CHECK P-VALUE RANGE
# ============================================================

Mf_Mes_dot_full %>%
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
    )
  )

# ============================================================
# 21. DOT-PLOT ROW AND COLUMN ORDER
# Use same clustered L-R order as the heatmap
# ============================================================

Mf_Mes_dot_full <- Mf_Mes_dot_full %>%
  mutate(
    LigRecept = factor(
      LigRecept,
      levels = rev(
        Mf_Mes_clustered_LR_order
      )
    ),
    
    ReceivingType = factor(
      ReceivingType,
      levels = receiver_order_Mes
    )
  )

# ============================================================
# 22. USE SAME COLOR LIMIT AS HEATMAP
# ============================================================

effect_limit_dot_Mes <- effect_limit_Mes

# ============================================================
# 23. CREATE DOT PLOT
# ============================================================

Mf_Mes_dotplot <- ggplot(
  Mf_Mes_dot_full,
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
    -effect_limit_dot_Mes,
    effect_limit_dot_Mes
  ),
  
  oob = scales::squish,
  
  name = "SSc vs Control log2FC",
  
  breaks = c(
    -effect_limit_dot_Mes,
    0,
    effect_limit_dot_Mes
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
# Dot size is calculated using -log10(adjusted P),
# but the legend displays the original adjusted P values.
#
# P values <= 0.0001 share the maximum dot size.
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
    "\u22640.0001"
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
# Axis labels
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

Mf_Mes_dotplot

# ============================================================
# 24. DYNAMIC DOT-PLOT DIMENSIONS
# ============================================================

n_LR_dot_Mes <- length(
  levels(
    Mf_Mes_dot_full$LigRecept
  )
)

n_receivers_dot_Mes <- length(
  levels(
    Mf_Mes_dot_full$ReceivingType
  )
)

dot_height_Mes <- max(
  6,
  2 + n_LR_dot_Mes * 0.16
)

dot_width_Mes <- max(
  7,
  4 + n_receivers_dot_Mes * 0.9
)

dot_height_Mes
dot_width_Mes

# ============================================================
# 25. SAVE DOT PLOT PDF
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Mes/Mf_Mes_TOP5_dotplot.pdf",
  plot = Mf_Mes_dotplot,
  width = dot_width_Mes,
  height = dot_height_Mes,
  units = "in"
)

# ============================================================
# 26. SAVE DOT PLOT PNG
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/Mf_Mes/Mf_Mes_TOP5_dotplot.png",
  plot = Mf_Mes_dotplot,
  width = dot_width_Mes,
  height = dot_height_Mes,
  units = "in",
  dpi = 600
)
