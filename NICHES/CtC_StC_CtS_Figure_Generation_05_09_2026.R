# ============================================================
# COMBINED A4 PUBLICATION FIGURE
#
# A = Cell-to-System / System-to-Cell
# B = Cell-to-Cell
# C = NICHES BioRender schematic
#
# REQUIRED BEFORE RUNNING:
#
# 1. Run CtC analysis script
#    -> creates object "p"
#
# 2. Run CtS/StC analysis script
#    -> creates object "p.sys"
#
# FINAL LAYOUT:
#
# LEFT:
#   A = CtS/StC
#   small gap
#   B = CtC
#
# RIGHT:
#   C = BioRender schematic
#   shared legend directly below
#
# ============================================================


# ============================================================
# 0. LIBRARIES
# ============================================================

library(ggplot2)
library(cowplot)
library(grid)
library(png)


# ============================================================
# 1. BIORENDER IMAGE
# ============================================================

biorender_file <- paste0(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/",
  "Final_NICHES/croppedbiorenderimage.png"
)


# ============================================================
# 2. OUTPUT DIRECTORY
# ============================================================

output_dir <- paste0(
  "/nfs/roberts/scratch/pi_mh2394/dan46/NICHES/",
  "Final_NICHES/"
)


# ============================================================
# 3. CHECK REQUIRED OBJECTS
# ============================================================

if(!exists("p")) {
  
  stop(
    paste0(
      "CtC plot object 'p' not found.\n",
      "Run the CtC analysis script first."
    )
  )
}


if(!exists("p.sys")) {
  
  stop(
    paste0(
      "CtS/StC plot object 'p.sys' not found.\n",
      "Run the CtS/StC analysis script first."
    )
  )
}


if(!file.exists(biorender_file)) {
  
  stop(
    paste0(
      "BioRender image not found:\n",
      biorender_file
    )
  )
}


if(!dir.exists(output_dir)) {
  
  dir.create(
    output_dir,
    recursive = TRUE
  )
}


# ============================================================
# 4. A4 DIMENSIONS
# ============================================================

A4_width_in <- 8.27
A4_height_in <- 11.69


# ============================================================
# 5. OUTER PAGE MARGINS
#
# Small margins only around the outer edge of the A4 page.
# ============================================================

outer_x <- 0.02
outer_y <- 0.02

outer_width <- 0.96
outer_height <- 0.96


# ============================================================
# 6. MAIN COLUMN WIDTHS
#
# Left = quantitative plots
# Right = BioRender + legend
# ============================================================

left_fraction <- 0.80
right_fraction <- 0.20


# ============================================================
# 7. MINIMAL INTERNAL GAPS
#
# vertical_gap_rel:
#   between A and B
#
# horizontal_gap_rel:
#   between quantitative plots and right-side column
# ============================================================

vertical_gap_rel <- 0.015

horizontal_gap_rel <- 0.012


# ============================================================
# 8. READ BIORENDER IMAGE
# ============================================================

biorender_img <- png::readPNG(
  biorender_file
)


biorender_grob <- rasterGrob(
  biorender_img,
  interpolate = TRUE
)


# ============================================================
# 9. PREPARE CtS / StC PANEL
#
# Keep original plot formatting intact.
# Remove only its legend because the CtC legend will be shared.
# ============================================================

p_system_noleg <- p.sys +
  
  labs(
    title = NULL,
    subtitle = NULL
  ) +
  
  theme(
    legend.position = "none",
    
    plot.title = element_blank(),
    
    plot.subtitle = element_blank(),
    
    plot.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0
    )
  )


# ============================================================
# 10. PREPARE CtC PANEL
#
# Keep original CtC formatting intact.
# ============================================================

p_CtC_noleg <- p +
  
  labs(
    title = NULL,
    subtitle = NULL
  ) +
  
  theme(
    legend.position = "none",
    
    plot.title = element_blank(),
    
    plot.subtitle = element_blank(),
    
    plot.margin = margin(
      t = 0,
      r = 0,
      b = 0,
      l = 0
    )
  )


# ============================================================
# 11. CREATE ONE SHARED LEGEND
#
# CtC already contains both:
#
# - Direction in SSc
# - Cell class
#
# Therefore the CtS/StC legend is redundant.
# ============================================================

p_shared_legend_source <- p +
  
  theme(
    legend.position = "right",
    
    # --------------------------------------------------------
    # Legend titles
    # --------------------------------------------------------
    
    legend.title = element_text(
      family = "Helvetica",
      face = "bold",
      size = 10
    ),
    
    # --------------------------------------------------------
    # Legend labels
    # --------------------------------------------------------
    
    legend.text = element_text(
      family = "Helvetica",
      size = 8.5
    ),
    
    # --------------------------------------------------------
    # Compact legend keys
    # --------------------------------------------------------
    
    legend.key.width = unit(
      4.5,
      "mm"
    ),
    
    legend.key.height = unit(
      4.5,
      "mm"
    ),
    
    # --------------------------------------------------------
    # Spacing between legend sections
    # --------------------------------------------------------
    
    legend.spacing.y = unit(
      1.5,
      "mm"
    ),
    
    # --------------------------------------------------------
    # Internal padding
    # --------------------------------------------------------
    
    legend.margin = margin(
      t = 3,
      r = 3,
      b = 3,
      l = 3
    ),
    
    legend.box.margin = margin(
      t = 1,
      r = 1,
      b = 1,
      l = 1
    ),
    
    # --------------------------------------------------------
    # Legend boundary
    # --------------------------------------------------------
    
    legend.box.background = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 0.5
    ),
    
    legend.background = element_blank(),
    
    legend.box = "vertical"
  )


shared_legend <- cowplot::get_legend(
  p_shared_legend_source
)


# ============================================================
# 12. PANEL LABEL HELPER
#
# Helvetica
# 24 pt
# plain
#
# x and y can be independently adjusted.
# ============================================================

add_panel_label <- function(
    plot_object,
    panel_label,
    x = 0.004,
    y = 0.995
) {
  
  ggdraw(
    plot_object
  ) +
    
    draw_label(
      label = panel_label,
      
      x = x,
      y = y,
      
      hjust = 0,
      vjust = 1,
      
      fontfamily = "Helvetica",
      fontface = "plain",
      
      size = 24
    )
}


# ============================================================
# 13. PANEL A
#
# Cell-to-System / System-to-Cell
# ============================================================

panel_A <- add_panel_label(
  plot_object = p_system_noleg,
  panel_label = "A",
  x = 0.004,
  y = 0.995
)


# ============================================================
# 14. PANEL B
#
# Cell-to-Cell
#
# B is deliberately raised slightly to prevent collision
# with the upper y-axis tick ("1000").
# ============================================================

panel_B <- add_panel_label(
  plot_object = p_CtC_noleg,
  panel_label = "B",
  x = 0.004,
  y = 1.02
)


# ============================================================
# 15. PANEL C
#
# BioRender schematic
#
# The image is placed immediately beneath the C label.
# ============================================================

panel_C <- ggdraw() +
  
  # ----------------------------------------------------------
# C label
# ----------------------------------------------------------

draw_label(
  label = "C",
  
  x = 0.01,
  y = 0.995,
  
  hjust = 0,
  vjust = 1,
  
  fontfamily = "Helvetica",
  fontface = "plain",
  
  size = 24
) +
  
  # ----------------------------------------------------------
# BioRender image
#
# This positioning keeps the image close beneath C.
# ----------------------------------------------------------

draw_grob(
  biorender_grob,
  
  x = 0.04,
  y = 0.25,
  
  width = 0.92,
  height = 0.66
)


# ============================================================
# 16. LEFT COLUMN
#
# A
# small gap
# B
# ============================================================

left_column <- plot_grid(
  
  panel_A,
  
  ggdraw(),
  
  panel_B,
  
  ncol = 1,
  
  rel_heights = c(
    0.41,
    vertical_gap_rel,
    0.59
  ),
  
  align = "v",
  
  axis = "lr"
)


# ============================================================
# 17. RIGHT COLUMN
#
# C remains at the top.
#
# The shared legend is positioned MANUALLY so its vertical
# center aligns approximately with the A/B panel junction.
#
# y coordinates are measured from the BOTTOM:
# 0 = bottom
# 1 = top
# ============================================================

right_column <- ggdraw() +
  
  # ----------------------------------------------------------
# PANEL C
#
# Occupies the upper portion of the right column.
# ----------------------------------------------------------

draw_plot(
  panel_C,
  
  x = 0,
  y = 0.60,
  
  width = 1,
  height = 0.40
) +
  
  # ----------------------------------------------------------
# SHARED LEGEND
#
# Positioned around the A/B junction.
#
# y = 0.47 and height = 0.22 gives a legend center at:
#
# 0.47 + (0.22 / 2) = 0.58
#
# which approximately matches the A/B intersection.
# ----------------------------------------------------------

draw_grob(
  shared_legend,
  
  x = 0.02,
  y = 0.47,
  
  width = 0.96,
  height = 0.22
)

# ============================================================
# 18. COMPLETE FIGURE BODY
#
# Left plots
# minimal horizontal gap
# right BioRender/legend column
# ============================================================

figure_body <- plot_grid(
  
  left_column,
  
  ggdraw(),
  
  right_column,
  
  ncol = 3,
  
  rel_widths = c(
    left_fraction,
    horizontal_gap_rel,
    right_fraction
  ),
  
  align = "h",
  
  axis = "tb"
)


# ============================================================
# 19. FINAL A4 FIGURE
#
# Small padding only around outer page boundaries.
# ============================================================

combined_NICHES_A4 <- ggdraw() +
  
  draw_plot(
    figure_body,
    
    x = outer_x,
    y = outer_y,
    
    width = outer_width,
    height = outer_height
  )


# ============================================================
# 20. DISPLAY
# ============================================================

combined_NICHES_A4


# ============================================================
# 21. SAVE A4 PDF
# ============================================================

ggsave(
  
  filename = file.path(
    output_dir,
    "FINAL_NICHES_CtC_CtS_StC_A4_publication.pdf"
  ),
  
  plot = combined_NICHES_A4,
  
  width = A4_width_in,
  height = A4_height_in,
  
  units = "in",
  
  device = cairo_pdf,
  
  bg = "white",
  
  limitsize = FALSE
)


# ============================================================
# 22. SAVE A4 PNG
# ============================================================

ggsave(
  
  filename = file.path(
    output_dir,
    "FINAL_NICHES_CtC_CtS_StC_A4_publication.png"
  ),
  
  plot = combined_NICHES_A4,
  
  width = A4_width_in,
  height = A4_height_in,
  
  units = "in",
  
  dpi = 600,
  
  bg = "white",
  
  limitsize = FALSE
)

