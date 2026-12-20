#Mf_Imm and Mf_Mes dotplot figure generation
#Must run:
#SSH_OLD_R_NICHES_CtC_Mf_to_Immune_Heatmap_Dotplot_Analysis_04_09_2026.R
#and
#SSH_OLD_R_NICHES_CtC_Mf_to_Mesenchyme_Heatmap_Dotplot_Analysis_04_09_2026.R
#before running this script

# ============================================================
# COMBINED A4 PUBLICATION FIGURE
# Macrophage -> Immune + Macrophage -> Mesenchyme
#
# Dot color = signed log2FC
# Dot size = adjusted P value
#
# Background highlighting:
# Pale peach = top-5 increased interaction for that receiver
# Pale blue = top-5 decreased interaction for that receiver
# ============================================================

library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(patchwork)

# ============================================================
# 1. CHECK REQUIRED OBJECTS
# ============================================================

required_objects <- c(
  "Mf_Imm_dot_full",
  "Mf_Mes_dot_full",
  "Mf_Imm_top",
  "Mf_Mes_top",
  "receiver_order_Imm",
  "receiver_order_Mes"
)

missing_objects <- required_objects[
  !sapply(required_objects, exists)
]

if(length(missing_objects) > 0) {
  stop(
    paste(
      "Missing required objects:",
      paste(missing_objects, collapse = ", ")
    )
  )
}

# ============================================================
# 2. PREPARE DOT-PLOT DATA
# ============================================================

p_cap <- 0.0001

# ------------------------------------------------------------
# Macrophage -> Immune
# ------------------------------------------------------------

Mf_Imm_dot_full <- Mf_Imm_dot_full %>%
  mutate(
    neg_log10_p = -log10(
      pmax(
        p_val_adj,
        .Machine$double.xmin
      )
    ),
    neg_log10_p_plot = pmin(
      neg_log10_p,
      -log10(p_cap)
    ),
    LigRecept = as.character(LigRecept),
    ReceivingType = as.character(ReceivingType)
  ) %>%
  filter(
    !is.na(neg_log10_p_plot),
    is.finite(neg_log10_p_plot),
    !is.na(signed_log2FC),
    !is.na(LigRecept),
    !is.na(ReceivingType)
  )

# ------------------------------------------------------------
# Macrophage -> Mesenchyme
# ------------------------------------------------------------

Mf_Mes_dot_full <- Mf_Mes_dot_full %>%
  mutate(
    neg_log10_p = -log10(
      pmax(
        p_val_adj,
        .Machine$double.xmin
      )
    ),
    neg_log10_p_plot = pmin(
      neg_log10_p,
      -log10(p_cap)
    ),
    LigRecept = as.character(LigRecept),
    ReceivingType = as.character(ReceivingType)
  ) %>%
  filter(
    !is.na(neg_log10_p_plot),
    is.finite(neg_log10_p_plot),
    !is.na(signed_log2FC),
    !is.na(LigRecept),
    !is.na(ReceivingType)
  )

# ------------------------------------------------------------
# Make top-5 tables character-based
# ------------------------------------------------------------

Mf_Imm_top <- Mf_Imm_top %>%
  mutate(
    LigRecept = as.character(LigRecept),
    ReceivingType = as.character(ReceivingType),
    SSc_direction = as.character(SSc_direction)
  )

Mf_Mes_top <- Mf_Mes_top %>%
  mutate(
    LigRecept = as.character(LigRecept),
    ReceivingType = as.character(ReceivingType),
    SSc_direction = as.character(SSc_direction)
  )

receiver_order_Imm <- as.character(receiver_order_Imm)
receiver_order_Mes <- as.character(receiver_order_Mes)

# ============================================================
# 3. CHECK TOP-5 SELECTIONS
# ============================================================

cat("\nMacrophage -> Immune top-5 counts:\n")

print(
  Mf_Imm_top %>%
    count(
      ReceivingType,
      SSc_direction
    )
)

cat("\nMacrophage -> Mesenchyme top-5 counts:\n")

print(
  Mf_Mes_top %>%
    count(
      ReceivingType,
      SSc_direction
    )
)

# ============================================================
# 4. COMMON EFFECT-SIZE COLOR SCALE
# ============================================================

global_effect_limit <- max(
  quantile(
    abs(Mf_Imm_dot_full$signed_log2FC),
    probs = 0.95,
    na.rm = TRUE
  ),
  quantile(
    abs(Mf_Mes_dot_full$signed_log2FC),
    probs = 0.95,
    na.rm = TRUE
  )
)

global_effect_limit

# ============================================================
# 5. COMMON P-VALUE LEGEND SETTINGS
# ============================================================

p_breaks <- -log10(
  c(
    0.05,
    0.01,
    0.001,
    0.0001
  )
)

p_labels <- c(
  "0.05",
  "0.01",
  "0.001",
  "≤0.0001"
)

p_limits <- c(
  -log10(0.05),
  -log10(0.0001)
)

# ============================================================
# 6. HIGHLIGHT COLORS
# ============================================================

highlight_inc_color <- "#F4D9C5"
highlight_dec_color <- "#D5E7F3"

# ============================================================
# 7. HIGHLIGHTED PUBLICATION DOT-PLOT FUNCTION
#
# L-R ordering:
#
# 1. Start with leftmost receiver
# 2. Add its top-5 increased interactions
# 3. Add its top-5 decreased interactions
# 4. Move to next receiver
# 5. Add L-R pairs not already present
#
# This creates the intended top-left -> bottom-right pattern.
#
# If the same L-R pair was selected by multiple receivers,
# the first receiver that selected it determines its y-axis
# position. The relevant background cell remains highlighted
# for every receiver for which it was a top-5 selection.
# ============================================================

make_highlighted_pub_dotplot <- function(
    dot_df,
    top_df,
    receiver_order,
    effect_limit,
    x_lab = NULL,
    y_text_size = 5,
    x_text_size = 8
) {
  
  # ----------------------------------------------------------
  # Ensure character vectors before ordering
  # ----------------------------------------------------------
  
  receiver_order <- as.character(receiver_order)
  
  top_df <- top_df %>%
    mutate(
      ReceivingType = as.character(ReceivingType),
      LigRecept = as.character(LigRecept),
      SSc_direction = as.character(SSc_direction)
    )
  
  dot_df <- dot_df %>%
    mutate(
      ReceivingType = as.character(ReceivingType),
      LigRecept = as.character(LigRecept)
    )
  
  # ----------------------------------------------------------
  # 7A. Determine top-left -> bottom-right L-R ordering
  # ----------------------------------------------------------
  
  ordered_selection <- top_df %>%
    filter(
      ReceivingType %in% receiver_order,
      !is.na(ReceivingType),
      !is.na(LigRecept),
      !is.na(SSc_direction)
    ) %>%
    mutate(
      receiver_rank = match(
        ReceivingType,
        receiver_order
      ),
      direction_rank = case_when(
        SSc_direction == "Increased in SSc" ~ 1,
        SSc_direction == "Decreased in SSc" ~ 2,
        TRUE ~ 3
      )
    ) %>%
    arrange(
      receiver_rank,
      direction_rank,
      desc(avg_log2FC)
    )
  
  # ----------------------------------------------------------
  # Union of selected L-R pairs
  # ----------------------------------------------------------
  
  LR_order <- unique(
    ordered_selection$LigRecept
  )
  
  cat(
    "\nNumber of unique selected L-R pairs:",
    length(LR_order),
    "\n"
  )
  
  # ----------------------------------------------------------
  # 7B. Prepare full differential dot data
  # ----------------------------------------------------------
  
  dot_df_plot <- dot_df %>%
    filter(
      LigRecept %in% LR_order,
      ReceivingType %in% receiver_order,
      !is.na(neg_log10_p_plot),
      is.finite(neg_log10_p_plot),
      !is.na(signed_log2FC)
    ) %>%
    mutate(
      ReceivingType = factor(
        ReceivingType,
        levels = receiver_order
      ),
      LigRecept = factor(
        LigRecept,
        levels = rev(LR_order)
      )
    )
  
  # ----------------------------------------------------------
  # 7C. Exact top-5 selection provenance
  # ----------------------------------------------------------
  
  highlight_df <- ordered_selection %>%
    distinct(
      ReceivingType,
      LigRecept,
      SSc_direction
    ) %>%
    mutate(
      ReceivingType = factor(
        ReceivingType,
        levels = receiver_order
      ),
      LigRecept = factor(
        LigRecept,
        levels = rev(LR_order)
      )
    ) %>%
    filter(
      !is.na(ReceivingType),
      !is.na(LigRecept)
    )
  
  highlight_inc <- highlight_df %>%
    filter(
      SSc_direction == "Increased in SSc"
    )
  
  highlight_dec <- highlight_df %>%
    filter(
      SSc_direction == "Decreased in SSc"
    )
  
  cat(
    "Highlighted increased cells:",
    nrow(highlight_inc),
    "\n"
  )
  
  cat(
    "Highlighted decreased cells:",
    nrow(highlight_dec),
    "\n"
  )
  
  # ----------------------------------------------------------
  # 7D. Create legend-only data
  #
  # These invisible points generate a separate legend for
  # the background highlighting without interfering with
  # the continuous fill legend used by the actual dots.
  # ----------------------------------------------------------
  
  highlight_legend_df <- data.frame(
    ReceivingType = c(
      receiver_order[1],
      receiver_order[1]
    ),
    LigRecept = c(
      LR_order[1],
      LR_order[1]
    ),
    Top5_selection = c(
      "Increased in SSc",
      "Decreased in SSc"
    )
  )
  
  highlight_legend_df <- highlight_legend_df %>%
    mutate(
      ReceivingType = factor(
        ReceivingType,
        levels = receiver_order
      ),
      LigRecept = factor(
        LigRecept,
        levels = rev(LR_order)
      ),
      Top5_selection = factor(
        Top5_selection,
        levels = c(
          "Increased in SSc",
          "Decreased in SSc"
        )
      )
    )
  
  # ----------------------------------------------------------
  # 7E. Build plot
  # ----------------------------------------------------------
  
  p <- ggplot(
    dot_df_plot,
    aes(
      x = ReceivingType,
      y = LigRecept
    )
  ) +
    
    # --------------------------------------------------------
  # TOP-5 DECREASED BACKGROUND
  # --------------------------------------------------------
  
  geom_tile(
    data = highlight_dec,
    aes(
      x = ReceivingType,
      y = LigRecept
    ),
    inherit.aes = FALSE,
    fill = highlight_dec_color,
    alpha = 1,
    width = 0.96,
    height = 0.96
  ) +
    
    # --------------------------------------------------------
  # TOP-5 INCREASED BACKGROUND
  # --------------------------------------------------------
  
  geom_tile(
    data = highlight_inc,
    aes(
      x = ReceivingType,
      y = LigRecept
    ),
    inherit.aes = FALSE,
    fill = highlight_inc_color,
    alpha = 1,
    width = 0.96,
    height = 0.96
  ) +
    
    # --------------------------------------------------------
  # INVISIBLE LEGEND-ONLY POINTS
  #
  # These do not appear in the actual plotting area.
  # The guide override below displays them as colored
  # squares in the legend.
  # --------------------------------------------------------
  
  geom_point(
    data = highlight_legend_df,
    aes(
      x = ReceivingType,
      y = LigRecept,
      color = Top5_selection
    ),
    inherit.aes = FALSE,
    shape = 15,
    size = 0,
    alpha = 0,
    show.legend = TRUE
  ) +
    
    # --------------------------------------------------------
  # ACTUAL DIFFERENTIAL L-R DOTS
  # --------------------------------------------------------
  
  geom_point(
    aes(
      size = neg_log10_p_plot,
      fill = signed_log2FC
    ),
    shape = 21,
    color = "grey30",
    stroke = 0.18
  ) +
    
    # --------------------------------------------------------
  # EFFECT MAGNITUDE AND DIRECTION
  # --------------------------------------------------------
  
  scale_fill_gradient2(
    low = "#2166AC",
    mid = "white",
    high = "#B2182B",
    midpoint = 0,
    
    limits = c(
      -effect_limit,
      effect_limit
    ),
    
    oob = scales::squish,
    
    name = "SSc vs Control\nlog2FC",
    
    breaks = c(
      -effect_limit,
      0,
      effect_limit
    ),
    
    labels = c(
      "Decreased\nin SSc",
      "0",
      "Increased\nin SSc"
    )
  ) +
    
    # --------------------------------------------------------
  # TOP-5 BACKGROUND HIGHLIGHT LEGEND
  # --------------------------------------------------------
  
  scale_color_manual(
    name = "Top-5 selection",
    
    values = c(
      "Increased in SSc" = highlight_inc_color,
      "Decreased in SSc" = highlight_dec_color
    ),
    
    breaks = c(
      "Increased in SSc",
      "Decreased in SSc"
    ),
    
    labels = c(
      "Increased in SSc",
      "Decreased in SSc"
    )
  ) +
    
    # --------------------------------------------------------
  # STATISTICAL SIGNIFICANCE
  #
  # Dot size is based on -log10(adjusted P), but original
  # adjusted P values are displayed in the legend.
  #
  # Values <= 0.0001 share maximum displayed dot size.
  # --------------------------------------------------------
  
  scale_size_continuous(
    name = "Adjusted P value",
    
    breaks = p_breaks,
    
    labels = p_labels,
    
    limits = p_limits,
    
    range = c(
      0.35,
      2.6
    )
  ) +
    
    # --------------------------------------------------------
  # GUIDES
  # --------------------------------------------------------
  
  guides(
    fill = guide_colorbar(
      title.position = "top",
      title.hjust = 0.5,
      barheight = unit(
        32,
        "mm"
      ),
      barwidth = unit(
        4,
        "mm"
      ),
      order = 1
    ),
    
    size = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      order = 2
    ),
    
    color = guide_legend(
      title.position = "top",
      title.hjust = 0.5,
      order = 3,
      
      override.aes = list(
        shape = 15,
        size = 5,
        alpha = 1
      )
    )
  ) +
    
    # --------------------------------------------------------
  # LABELS
  # --------------------------------------------------------
  
  labs(
    x = x_lab,
    y = "Ligand—Receptor Pair"
  ) +
    
    # --------------------------------------------------------
  # PUBLICATION THEME
  # --------------------------------------------------------
  
  theme_minimal(
    base_size = 10
  ) +
    
    theme(
      plot.title = element_blank(),
      plot.subtitle = element_blank(),
      
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        size = x_text_size
      ),
      
      axis.text.y = element_text(
        size = y_text_size
      ),
      
      axis.title.x = element_text(
        size = 10,
        margin = margin(
          t = 6
        )
      ),
      
      axis.title.y = element_text(
        size = 10,
        margin = margin(
          r = 6
        )
      ),
      
      panel.grid.major = element_line(
        color = "grey90",
        linewidth = 0.25
      ),
      
      panel.grid.minor = element_blank(),
      
      legend.title = element_text(
        size = 9,
        face = "bold",
        margin = margin(
          b = 10
        )
      ),
      
      legend.text = element_text(
        size = 7.5
      ),
      
      legend.position = "right",
      
      legend.box = "vertical",
      
      plot.margin = margin(
        3,
        3,
        3,
        3
      )
    )
  
  return(p)
}

# ============================================================
# 8. BUILD MACROPHAGE -> IMMUNE PANEL
# ============================================================

p_imm <- make_highlighted_pub_dotplot(
  dot_df = Mf_Imm_dot_full,
  top_df = Mf_Imm_top,
  receiver_order = receiver_order_Imm,
  effect_limit = global_effect_limit,
  x_lab = NULL,
  y_text_size = 5.0,
  x_text_size = 8
)

# ============================================================
# 9. BUILD MACROPHAGE -> MESENCHYME PANEL
# ============================================================

p_mes <- make_highlighted_pub_dotplot(
  dot_df = Mf_Mes_dot_full,
  top_df = Mf_Mes_top,
  receiver_order = receiver_order_Mes,
  effect_limit = global_effect_limit,
  x_lab = "Receiving Cell Type",
  y_text_size = 4.6,
  x_text_size = 7.5
)

# ============================================================
# 10. CHECK INDIVIDUAL PANELS
#
# These are useful for confirming the background highlights
# and all three legend components before combining.
# ============================================================

p_imm
p_mes

# ============================================================
# 11. DETERMINE RELATIVE PANEL HEIGHTS
# ============================================================

h_imm <- length(
  unique(
    Mf_Imm_top$LigRecept
  )
)

h_mes <- length(
  unique(
    Mf_Mes_top$LigRecept
  )
)

h_imm
h_mes

rel_heights <- c(
  h_imm,
  h_mes
)

# ============================================================
# 12. OLD-PATCHWORK-COMPATIBLE PANEL THEMES
#
# No "& theme()" because the installed patchwork version
# does not support it.
#
# Tag styling is applied directly to each panel instead.
# ============================================================

p_imm_A4 <- p_imm +
  theme(
    legend.position = "right",
    plot.tag = element_text(
      size = 22,
      face = "bold"
    )
  )

p_mes_A4 <- p_mes +
  theme(
    legend.position = "right",
    plot.tag = element_text(
      size = 22,
      face = "bold"
    )
  )

# ============================================================
# 13. COMBINE PANELS
# ============================================================

combined_dotplots <- (
  p_imm_A4 /
    p_mes_A4
) +
  plot_layout(
    heights = rel_heights,
    guides = "collect"
  ) +
  plot_annotation(
    tag_levels = "A"
  )

# ============================================================
# 14. DISPLAY
# ============================================================

combined_dotplots

# ============================================================
# 15. SAVE A4 PDF
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/FINAL_HIGHLIGHT_PUBLICATION_Mf_Imm_Mf_Mes_dotplots_A4.pdf",
  plot = combined_dotplots,
  width = 8.27,
  height = 11.69,
  units = "in",
  limitsize = FALSE
)

# ============================================================
# 16. SAVE A4 PNG
# ============================================================

ggsave(
  filename = "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/Final_NICHES/CtC/FINAL_HIGHLIGHT_PUBLICATION_Mf_Imm_Mf_Mes_dotplots_A4_publication_highlighted.png",
  plot = combined_dotplots,
  width = 8.27,
  height = 11.69,
  units = "in",
  dpi = 600,
  limitsize = FALSE
)
