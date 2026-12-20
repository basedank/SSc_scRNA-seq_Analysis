# Cell proportions: minimum 75 immune cells; BH across 112 comparisons
# Final_CellProportions_Min75Cells_BH112_FacetLegends.R
# Eligibility: minimum_cells (default 75) captured immune cells per participant x tissue.
# Display: only BH-adjusted P <= 0.05 comparisons receive brackets.
# Inference: 4 contrasts x 14 annotated types x 2 tissues; BH over all 112 planned tests.
local({
  # ---- Packages and analysis settings ----
  pkgs <- c(
    "dplyr",
    "tidyr",
    "tibble",
    "ggplot2",
    "ggthemes",
    "ggpubr",
    "ggnewscale",
    "gridExtra",
    "scales",
    "forcats",
    "patchwork"
  )
  missing <- pkgs[!vapply(pkgs,
    requireNamespace,
    logical(1),
    quietly = TRUE
  )]
  if (length(missing)) stop(
    "Install required packages first: ",
    paste(missing,
      collapse = ", "
    )
  )
  suppressPackageStartupMessages(invisible(lapply(pkgs,
    library,
    character.only = TRUE
  )))
  minimum_cells <- 75L
  # EDIT THIS PARENT IF RUNNING ELSEWHERE. Existing files are never overwritten.
  output_parent <- "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/AMIT"
  save_figures <- TRUE
  display_figures <- TRUE
  save_scale <- 1 # Original comment: 1 for saving, 3 for on-screen viewing.
  view_scale <- 3
  source_rds <- "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/nlmega_NICHESPREP_24_07_2023.rds"
  annotation_map <- c(
    "0" = "Naive T",
    "3" = "NK/gdT",
    "6" = "sT_eff",
    "8" = "DC",
    "9" = "Mf",
    "10" = "CD14+ Mo",
    "11" = "B",
    "15" = "CD16+ Mo",
    "16" = "T_CD74",
    "18" = "Mast",
    "22" = "IFN-I T",
    "24" = "Plasma",
    "25" = "pDC",
    "27" = "S100B+/CD8+ T"
  )
  # Exact named palette inspected in NewCellProps/MASTTotimmColors.
  cell_colors <- c(
    "Naive T" = "#971e05",
    "Mf" = "#e2b7b3",
    "sT_eff" = "#e06337",
    "NK/gdT" = "#d5a646",
    "DC" = "#3c7942",
    "Mast" = "#6ca163",
    "CD14+ Mo" = "#Baa9c9",
    "B" = "#5ea6a2",
    "CD16+ Mo" = "#3dbbc7",
    "T_CD74" = "#25469C",
    "Plasma" = "#Ac7bd6",
    "IFN-I T" = "#E65dcc",
    "pDC" = "#ffbfde",
    "S100B+/CD8+ T" = "#F85F66"
  )
  group_levels <- c(
    "Control",
    "SSc",
    "lcSSc",
    "dcSSc"
  )
  group_colors <- c(
    "Control" = "#20b0a8",
    "SSc" = "#f98110",
    "lcSSc" = "#FFC300",
    "dcSSc" = "#C70039"
  )
  # ---- Read metadata from the original objects ----
  if (exists("nlmega",
    envir = .GlobalEnv,
    inherits = FALSE
  )) inventory <- get("nlmega",
    envir = .GlobalEnv
  )[[]] else inventory <- NULL
  if (exists("MASTtotimmcell",
    envir = .GlobalEnv,
    inherits = FALSE
  )) {
    md <- get("MASTtotimmcell",
      envir = .GlobalEnv
    )[[]]
  } else {
    if (is.null(inventory)) {
      if (!file.exists(source_rds)) stop("Load MASTtotimmcell or supply the original nlmega RDS path.")
      obj <- readRDS(source_rds)
      inventory <- obj[[]]
      rm(obj)
    }
    md <- inventory[as.character(inventory$RNA_snn_res.0.8) %in% names(annotation_map), ,
      drop = FALSE
    ]
  }
  required <- c(
    "Patient_ID",
    "Tissue",
    "Disease_Subtype",
    "Sample_ID",
    "RNA_snn_res.0.8"
  )
  stopifnot(
    all(required %in% names(md)),
    !anyDuplicated(rownames(md))
  )
  md[required] <- lapply(
    md[required],
    as.character
  )
  for (z in required) stopifnot(
    !anyNA(md[[z]]),
    all(nzchar(trimws(md[[z]])))
  )
  stopifnot(
    all(md$Tissue %in% c(
      "Skin",
      "Blood"
    )),
    all(md$Disease_Subtype %in% c(
      "Control",
      "lcSSc",
      "dcSSc"
    )),
    all(md$RNA_snn_res.0.8 %in% names(annotation_map))
  )
  mapped <- unname(annotation_map[md$RNA_snn_res.0.8])
  if ("Clustlabs" %in% names(md)) stopifnot(all(as.character(md$Clustlabs) == mapped))
  md$Clustlabs <- mapped
  type_levels <- unname(annotation_map)
  pg <- md |>
    dplyr::group_by(Patient_ID) |>
    dplyr::summarise(
      n_groups = dplyr::n_distinct(Disease_Subtype),
      .groups = "drop"
    )
  stopifnot(all(pg$n_groups == 1))
  sid <- md |>
    dplyr::group_by(Sample_ID) |>
    dplyr::summarise(
      n_units = dplyr::n_distinct(paste(Patient_ID,
        Tissue,
        sep = "::"
      )),
      .groups = "drop"
    )
  stopifnot(all(sid$n_units == 1))
  stopifnot(dir.exists(output_parent))
  analysis_label <- paste0(
    "Min",
    minimum_cells,
    "Cells_BH112"
  )
  analysis_root <- file.path(
    output_parent,
    "CellProportions_Results",
    analysis_label
  )
  dir.create(analysis_root,
    recursive = TRUE,
    showWarnings = FALSE
  )
  run_label <- paste0(
    "Run_",
    format(Sys.time(),
      "%Y-%m-%d_%H-%M-%S",
      tz = "Europe/Paris"
    ),
    "_FacetLegends"
  )
  out <- file.path(
    analysis_root,
    run_label
  )
  run_number <- 1L
  while (file.exists(out)) {
    run_number <- run_number + 1L
    out <- file.path(
      analysis_root,
      paste0(
        run_label,
        "_",
        sprintf(
          "%02d",
          run_number
        )
      )
    )
  }
  stopifnot(dir.create(out))
  dir.create(file.path(
    out,
    "Tissue"
  ))
  dir.create(file.path(
    out,
    "TotalImmuneCompartment"
  ))
  csv <- function(
      x,
      name) {
    name <- gsub("50cells",
      paste0(
        "Min",
        minimum_cells,
        "Cells"
      ),
      name,
      fixed = TRUE
    )
    write.csv(as.data.frame(x),
      file.path(
        out,
        paste0(
          name,
          ".csv"
        )
      ),
      row.names = FALSE,
      na = ""
    )
  }
  writeLines(
    normalizePath(out,
      winslash = "/",
      mustWork = TRUE
    ),
    file.path(
      analysis_root,
      "LATEST_RUN.txt"
    )
  )
  writeLines(
    c(
      paste(
        "Minimum cells per participant-tissue:",
        minimum_cells
      ),
      "BH correction family: all 112 planned comparisons",
      "Displayed brackets: BH-adjusted P <= 0.05",
      "Folder timestamp timezone: Europe/Paris",
      paste(
        "Full output directory:",
        normalizePath(out,
          winslash = "/",
          mustWork = TRUE
        )
      ),
      "Tissue/: eight individual panels and combined Figure 4, PDF and PNG",
      "TotalImmuneCompartment/: participant and group composition figures, PDF and PNG",
      "CSV files: full statistics, proportions, inclusion and flow"
    ),
    file.path(
      out,
      "START_HERE.txt"
    )
  )
  keys <- c(
    "Patient_ID",
    "Tissue",
    "Disease_Subtype"
  )
  # ---- Count immune cells and apply participant-tissue eligibility ----
  qc <- md |>
    dplyr::group_by(
      Patient_ID,
      Tissue,
      Disease_Subtype
    ) |>
    dplyr::summarise(
      n_immune = dplyr::n(),
      n_types = dplyr::n_distinct(Clustlabs),
      Sample_IDs = paste(sort(unique(Sample_ID)),
        collapse = ";"
      ),
      .groups = "drop"
    )
  if (!is.null(inventory)) {
    inventory[keys] <- lapply(
      inventory[keys],
      as.character
    )
    stopifnot(all(vapply(
      inventory[keys],
      function(x) !anyNA(x) && all(nzchar(trimws(x))),
      logical(1)
    )))
    ig <- inventory |>
      dplyr::group_by(Patient_ID) |>
      dplyr::summarise(
        n_groups = dplyr::n_distinct(Disease_Subtype),
        .groups = "drop"
      )
    stopifnot(all(ig$n_groups == 1))
    inv <- inventory |>
      dplyr::group_by(
        Patient_ID,
        Tissue,
        Disease_Subtype
      ) |>
      dplyr::summarise(
        n_source_cells = dplyr::n(),
        source_Sample_IDs = paste(sort(unique(as.character(Sample_ID))),
          collapse = ";"
        ),
        .groups = "drop"
      )
    qc <- dplyr::left_join(inv,
      qc,
      by = keys
    )
    qc$n_immune[is.na(qc$n_immune)] <- 0L
  }
  qc$eligible <- qc$n_immune >= minimum_cells
  qc$reason <- ifelse(qc$n_immune == 0,
    "No immune cells: undefined composition",
    ifelse(qc$eligible,
      "Included",
      paste0(
        "Fewer than ",
        minimum_cells,
        " immune cells in this tissue"
      )
    )
  )
  csv(
    qc,
    "Sample_inclusion_50cells"
  )
  flow <- qc |>
    dplyr::group_by(
      Tissue,
      Disease_Subtype
    ) |>
    dplyr::summarise(
      available = dplyr::n(),
      zero_immune = sum(n_immune == 0),
      included = sum(eligible),
      excluded = sum(!eligible),
      .groups = "drop"
    )
  csv(
    flow,
    "Participant_flow_50cells"
  )
  audit_cols <- intersect(
    c(
      keys,
      "Sample_ID",
      "AmpBatch",
      "orig.ident",
      "source_name",
      "selection_marker"
    ),
    names(md)
  )
  csv(
    unique(md[,
      audit_cols,
      drop = FALSE
    ]),
    "Sample_mapping"
  )
  csv(
    md |> dplyr::count(RNA_snn_res.0.8,
      Clustlabs,
      name = "n_cells"
    ),
    "Annotation_mapping"
  )
  # ---- Calculate zero-completed tissue-specific proportions ----
  counts <- md |> dplyr::count(Patient_ID,
    Tissue,
    Disease_Subtype,
    Clustlabs,
    name = "n_type"
  )
  props <- tidyr::crossing(
    qc[
      qc$eligible,
      keys
    ],
    Clustlabs = type_levels
  ) |>
    dplyr::left_join(counts,
      by = c(
        keys,
        "Clustlabs"
      )
    ) |>
    dplyr::left_join(
      qc[
        ,
        c(
          keys,
          "n_immune"
        )
      ],
      by = keys
    )
  props$n_type[is.na(props$n_type)] <- 0L
  props$Proportions <- props$n_type / props$n_immune
  check <- props |>
    dplyr::group_by(
      Patient_ID,
      Tissue
    ) |>
    dplyr::summarise(
      sum_counts = sum(n_type),
      den = unique(n_immune),
      sum_props = sum(Proportions),
      .groups = "drop"
    )
  stopifnot(
    all(check$sum_counts == check$den),
    all(abs(check$sum_props - 1) < 1e-12),
    !anyDuplicated(props[
      ,
      c(
        "Patient_ID",
        "Tissue",
        "Clustlabs"
      )
    ])
  )
  csv(
    props,
    "Tissue_zero_completed_proportions_50cells"
  )
  # ---- Test the four contrasts and adjust all 112 P values together ----
  contrasts <- list(
    c(
      "Control",
      "SSc"
    ),
    c(
      "Control",
      "lcSSc"
    ),
    c(
      "Control",
      "dcSSc"
    ),
    c(
      "lcSSc",
      "dcSSc"
    )
  )
  grab <- function(
      d,
      g) d$Proportions[if (g == "SSc") d$Disease_Subtype %in% c(
    "lcSSc",
    "dcSSc"
  ) else d$Disease_Subtype == g]
  test_rows <- list()
  for (ti in c(
    "Skin",
    "Blood"
  )) for (ct in type_levels) for (j in seq_along(contrasts)) {
    d <- props[props$Tissue == ti & props$Clustlabs == ct, ]
    co <- contrasts[[j]]
    a <- grab(
      d,
      co[1]
    )
    b <- grab(
      d,
      co[2]
    )
    p <- NA_real_
    u <- NA_real_
    status <- "insufficient participants (minimum 3 per group)"
    if (length(a) >= 3 && length(b) >= 3) {
      if (length(unique(c(
        a,
        b
      ))) == 1) {
        p <- 1
        u <- length(a) * length(b) / 2
        status <- "constant outcome: P=1"
      } else {
        wt <- stats::wilcox.test(a,
          b,
          alternative = "two.sided",
          paired = FALSE,
          exact = FALSE,
          correct = TRUE
        )
        p <- wt$p.value
        u <- unname(wt$statistic)
        status <- "tested"
      }
    }
    test_rows[[length(test_rows) + 1L]] <- data.frame(
      Tissue = ti,
      Clustlabs = ct,
      contrast_id = j,
      group1 = co[1],
      group2 = co[2],
      n1 = length(a),
      n2 = length(b),
      mean1 = if (length(a)) mean(a) else NA_real_,
      mean2 = if (length(b)) mean(b) else NA_real_,
      median1 = if (length(a)) median(a) else NA_real_,
      median2 = if (length(b)) median(b) else NA_real_,
      mean_difference_pp = if (length(a) * length(b)) 100 * (mean(b) - mean(a)) else NA_real_,
      cliffs_delta = if (length(a) * length(b)) mean(sign(outer(
        b,
        a,
        "-"
      ))) else NA_real_,
      statistic = u,
      p = p,
      status = status
    )
  }
  stats <- dplyr::bind_rows(test_rows)
  stopifnot(nrow(stats) == 112L)
  # IMPORTANT: one BH family covering ALL 112 planned tissue/type/contrast hypotheses,
  # including types not selected for the eight manuscript panels. Do not adjust grouped data.
  stats$p.adj <- stats::p.adjust(stats$p,
    method = "BH",
    n = 112L
  )
  stats$p.adj.signif <- ifelse(is.na(stats$p.adj),
    "NA",
    ifelse(stats$p.adj <= .001,
      "***",
      ifelse(stats$p.adj <= .01,
        "**",
        ifelse(stats$p.adj <= .05,
          "*",
          "ns"
        )
      )
    )
  )
  stats$p.sig <- stats$p.adj.signif
  stats$adjustment_method <- "BH"
  stats$adjustment_family <- "112 planned tests: 14 immune cell types x 2 tissues x 4 contrasts"
  stats$effect_direction <- "group2 minus group1"
  stats$minimum_cells <- minimum_cells
  # ---- Set tissue-panel labels and bracket positions ----
  display_names <- c(
    "Naive T" = "Naive T",
    "sT_eff" = "Skin T effector",
    "NK/gdT" = "NK/gdT",
    "B" = "B cell",
    "Plasma" = "Plasma cell",
    "Mf" = "Mf",
    "DC" = "DC",
    "Mast" = "Mast",
    "pDC" = "pDC",
    "CD14+ Mo" = "CD14+ Mo",
    "CD16+ Mo" = "CD16+ Mo",
    "T_CD74" = "T_CD74",
    "IFN-I T" = "IFN-I T",
    "S100B+/CD8+ T" = "S100B+ CD8+ T"
  )
  stats$NewClusts <- paste(unname(display_names[stats$Clustlabs]),
    stats$Tissue,
    sep = " - "
  )
  # Preserve original bracket heights. Raise all four together only if the new observations/mean labels would overlap.
  heights <- list(
    "Naive T - Skin" = c(
      .54,
      .64,
      .74,
      .84
    ),
    "Naive T - Blood" = c(
      .75,
      .80,
      .85,
      .90
    ),
    "NK/gdT - Skin" = c(
      .20,
      .24,
      .28,
      .32
    ),
    "NK/gdT - Blood" = c(
      .52,
      .57,
      .62,
      .67
    ),
    "Skin T effector - Skin" = c(
      .80,
      .85,
      .90,
      .95
    ),
    "B cell - Skin" = c(
      .08,
      .11,
      .14,
      .17
    ),
    "B cell - Blood" = c(
      .27,
      .31,
      .35,
      .39
    ),
    "Plasma cell - Skin" = c(
      .08,
      .11,
      .14,
      .17
    ),
    "Plasma cell - Blood" = c(
      .08,
      .11,
      .14,
      .17
    ),
    "CD14+ Mo - Blood" = c(
      .35,
      .39,
      .43,
      .47
    ),
    "CD16+ Mo - Blood" = c(
      .23,
      .27,
      .31,
      .35
    ),
    "DC - Skin" = c(
      .55,
      .60,
      .65,
      .70
    ),
    "Mf - Skin" = c(
      .65,
      .75,
      .85,
      .95
    ),
    "Mast - Skin" = c(
      .47,
      .51,
      .55,
      .59
    ),
    "pDC - Skin" = c(
      .09,
      .11,
      .13,
      .15
    )
  )
  plot_data <- props |> dplyr::mutate(
    Samples = Patient_ID,
    Subtype = Disease_Subtype,
    FourGroup = Disease_Subtype,
    NewClusts = paste(unname(display_names[Clustlabs]),
      Tissue,
      sep = " - "
    )
  )
  ssc <- plot_data[plot_data$Subtype %in% c(
    "lcSSc",
    "dcSSc"
  ), ]
  ssc$FourGroup <- "SSc"
  plot_data <- rbind(
    plot_data,
    ssc
  )
  plot_data$FourGroup <- factor(plot_data$FourGroup,
    levels = group_levels
  )
  stats$y.position <- rep(
    NA_real_,
    nrow(stats)
  )
  for (nm in unique(stats$NewClusts)) {
    ix <- which(stats$NewClusts == nm)
    dd <- plot_data[plot_data$NewClusts == nm, ]
    h <- heights[[nm]]
    if (is.null(h)) h <- seq(.2,
      .35,
      length.out = 4
    )
    if (nrow(dd)) {
      ymax <- max(dd$Proportions)
      means_y <- max(vapply(
        split(dd$Proportions,
          dd$FourGroup,
          drop = TRUE
        ),
        function(x) boxplot.stats(x)$stats[5] + .04,
        numeric(1)
      ))
      h <- h + max(
        0,
        max(
          ymax,
          means_y
        ) + .025 - h[1]
      )
    }
    stats$y.position[ix] <- h[stats$contrast_id[ix]]
  }
  csv(
    stats,
    "Tissue_Specific_Cell_Props_Statistics_BH112_50cells"
  )
  csv(
    plot_data,
    "Tissue_plot_data_with_combined_SSc"
  )
  cell_type_pairs <- list(
    c(
      "Naive T - Skin",
      "Naive T - Blood"
    ),
    c("Skin T effector - Skin"),
    c(
      "NK/gdT - Skin",
      "NK/gdT - Blood"
    ),
    c(
      "B cell - Skin",
      "B cell - Blood"
    ),
    c(
      "Plasma cell - Skin",
      "Plasma cell - Blood"
    ),
    c(
      "CD14+ Mo - Blood",
      "CD16+ Mo - Blood"
    ),
    c(
      "Mf - Skin",
      "DC - Skin"
    ),
    c(
      "Mast - Skin",
      "pDC - Skin"
    )
  )
  cell_types <- c(
    "Naive_T",
    "Skin_T_effector",
    "NK_gdT",
    "B_cells",
    "Plasma",
    "Monocytes",
    "DC_and_Mf",
    "Mast_and_pDC"
  )
  plot_one_facet <- function(
      pair,
      data,
      stat_data,
      scale_factor = 1) {
    pd <- data[data$NewClusts %in% pair, ]
    pd$NewClusts <- factor(pd$NewClusts,
      levels = pair
    )
    st <- stat_data[stat_data$NewClusts %in% pair & is.finite(stat_data$p.adj) & stat_data$p.adj <= .05, ]
    st$NewClusts <- factor(st$NewClusts,
      levels = pair
    )
    tissues <- unique(pd$Tissue)
    legend_labels <- function(tissue) {
      q <- pd[pd$Tissue == tissue, ] |>
        dplyr::distinct(
          Samples,
          FourGroup
        ) |>
        dplyr::count(FourGroup,
          name = "n",
          .drop = FALSE
        )
      paste0(
        group_levels,
        "\nn = ",
        q$n[match(
          group_levels,
          as.character(q$FourGroup)
        )]
      )
    }
    mean_text_fun <- function(x) data.frame(
      y = boxplot.stats(x)$stats[5] + .04,
      label = scales::percent(
        round(
          mean(x),
          3
        ),
        accuracy = .1
      )
    )
    # Retain the original two overlaid boxplot layers and separate fill scales/legends.
    g <- ggplot2::ggplot(
      pd,
      ggplot2::aes(FourGroup,
        Proportions,
        fill = FourGroup
      )
    ) +
      ggplot2::geom_boxplot(
        position = ggplot2::position_dodge(width = .9),
        outlier.shape = NA,
        outlier.color = "black",
        outlier.alpha = .5,
        alpha = .5,
        linewidth = scale_factor * .2,
        median.linewidth = scale_factor * .3
      ) +
      ggplot2::scale_fill_manual(
        name = "Group",
        values = group_colors,
        breaks = group_levels,
        labels = legend_labels(tissues[1]),
        drop = FALSE,
        guide = ggplot2::guide_legend(
          title = NULL,
          order = 1,
          nrow = 1,
          byrow = TRUE
        )
      ) +
      ggplot2::geom_blank(ggplot2::aes(y = 0)) +
      ggnewscale::new_scale_fill() +
      ggplot2::geom_boxplot(ggplot2::aes(fill = FourGroup),
        position = ggplot2::position_dodge(width = .9),
        outlier.shape = NA,
        outlier.color = "black",
        outlier.alpha = .5,
        alpha = .5,
        linewidth = scale_factor * .2,
        median.linewidth = scale_factor * .3
      ) +
      ggplot2::scale_fill_manual(
        name = "Group",
        values = group_colors,
        breaks = group_levels,
        labels = legend_labels(tissues[length(tissues)]),
        drop = FALSE,
        guide = if (length(tissues) > 1) ggplot2::guide_legend(
          title.position = "left",
          order = 2
        ) else "none"
      ) +
      ggplot2::scale_color_manual(
        values = group_colors,
        breaks = group_levels,
        labels = group_levels
      ) +
      ggplot2::geom_point(ggplot2::aes(color = FourGroup),
        position = ggplot2::position_jitterdodge(
          jitter.width = 1.5,
          seed = 50
        ),
        show.legend = TRUE,
        size = scale_factor * .25
      ) +
      ggplot2::facet_wrap(~NewClusts,
        scales = "free"
      ) +
      ggplot2::stat_summary(
        fun.data = mean_text_fun,
        geom = "text",
        position = ggplot2::position_dodge(width = .9),
        size = scale_factor * 1.5,
        fontface = "bold"
      ) +
      (if (nrow(st) > 0L) ggpubr::stat_pvalue_manual(st,
        inherit.aes = FALSE,
        label = "p.sig",
        size = scale_factor * 2,
        bracket.size = scale_factor * .2
      ) else NULL) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(
        .05,
        .05
      ))) +
      ggplot2::labs(y = "Fraction of Skin or Blood Immune Cells") +
      ggthemes::theme_hc() +
      ggplot2::theme(
        panel.background = ggplot2::element_rect(
          fill = "white",
          color = NA
        ),
        plot.background = ggplot2::element_rect(
          fill = "white",
          color = NA
        ),
        plot.title = ggplot2::element_text(
          hjust = .5,
          face = "bold"
        ),
        axis.title.x = ggplot2::element_blank(),
        axis.title.y = ggplot2::element_text(size = scale_factor * 4),
        legend.text = ggplot2::element_text(
          size = scale_factor * 4.5,
          margin = ggplot2::margin(
            l = 1,
            r = 1
          )
        ),
        legend.title = ggplot2::element_text(size = scale_factor * 4.5),
        legend.key.spacing.x = grid::unit(
          1,
          "pt"
        ),
        legend.spacing.x = grid::unit(
          0,
          "pt"
        ),
        legend.key.size = grid::unit(
          scale_factor * .225,
          "cm"
        ),
        legend.position = "bottom",
        legend.box = "horizontal",
        legend.box.just = "center",
        legend.justification = "center",
        legend.margin = ggplot2::margin(
          0,
          0,
          0,
          0
        ),
        legend.box.margin = ggplot2::margin(
          0,
          0,
          0,
          0
        ),
        strip.background = ggplot2::element_rect(
          fill = "gray85",
          color = "black"
        ),
        strip.text.x = ggplot2::element_text(
          size = scale_factor * 8,
          face = "bold"
        ),
        axis.text.x = ggplot2::element_text(
          size = scale_factor * 6,
          face = "bold"
        ),
        axis.text.y = ggplot2::element_text(size = scale_factor * 4)
      ) +
      ggplot2::guides(
        alpha = "none",
        color = "none"
      )
    g
  }
  # Give each facet its own legend and keep that legend beneath its own panel.
  plot_cell_pair <- function(
      pair,
      data,
      stat_data,
      scale_factor = 1) {
    facet_plots <- lapply(
      seq_along(pair),
      function(j) {
        g <- plot_one_facet(
          pair[j],
          data,
          stat_data,
          scale_factor
        )
        if (j > 1L) g <- g + ggplot2::theme(axis.title.y = ggplot2::element_blank())
        g
      }
    )
    patchwork::wrap_plots(facet_plots,
      nrow = 1,
      guides = "keep"
    )
  }
  plots <- lapply(cell_type_pairs,
    plot_cell_pair,
    data = plot_data,
    stat_data = stats,
    scale_factor = save_scale
  )
  names(plots) <- cell_types
  # Original p1...p8 panel order; all objects remain inside this local environment.
  p1 <- plots[[1]]
  p2 <- plots[[2]]
  p3 <- plots[[3]]
  p4 <- plots[[4]]
  p5 <- plots[[5]]
  p6 <- plots[[6]]
  p7 <- plots[[7]]
  p8 <- plots[[8]]
  combined_plots <- gridExtra::arrangeGrob(
    grobs = lapply(
      plots,
      patchwork::patchworkGrob
    ),
    ncol = 2,
    nrow = 4
  )
  if (save_figures) {
    # Same individual saving loops, filenames, PDF/PNG, 4 x 2.75 inches and 300 dpi.
    for (i in seq_along(plots)) for (ext in c(
      "pdf",
      "png"
    )) ggplot2::ggsave(
      filename = paste0(
        cell_types[i],
        ".",
        ext
      ),
      plot = patchwork::patchworkGrob(plots[[i]]),
      dpi = 300,
      device = ext,
      path = file.path(
        out,
        "Tissue"
      ),
      width = 4,
      height = 2.75,
      units = "in"
    )
    for (ext in c(
      "pdf",
      "png"
    )) ggplot2::ggsave(
      file.path(
        out,
        "Tissue",
        paste0(
          "Fig4_ImmuneComposition_",
          analysis_label,
          ".",
          ext
        )
      ),
      combined_plots,
      width = 8,
      height = 11,
      units = "in",
      dpi = 300
    )
  }
  # Fig3: pool ONLY tissue units that pass minimum_cells. A failed skin unit never enters via blood.
  # ---- Combine eligible tissues within each participant ----
  pooled <- props |>
    dplyr::group_by(
      Patient_ID,
      Disease_Subtype,
      Clustlabs
    ) |>
    dplyr::summarise(
      n_type = sum(n_type),
      denominator = sum(n_immune),
      n_tissues = dplyr::n_distinct(Tissue),
      .groups = "drop"
    ) |>
    dplyr::mutate(
      Proportions = n_type / denominator,
      Samples = Patient_ID,
      Subtype = Disease_Subtype
    )
  stopifnot(all(abs((pooled |> dplyr::group_by(Patient_ID) |> dplyr::summarise(
    s = sum(Proportions),
    .groups = "drop"
  ))$s - 1) < 1e-12))
  order_table <- pooled |>
    dplyr::group_by(
      Clustlabs,
      Subtype
    ) |>
    dplyr::summarise(
      Mean = mean(Proportions),
      .groups = "drop"
    ) |>
    dplyr::arrange(dplyr::desc(Mean))
  cell_order <- unique(order_table$Clustlabs)
  pooled$Clusters <- factor(pooled$Clustlabs,
    levels = cell_order
  )
  pooled$Subtype <- factor(pooled$Subtype,
    levels = c(
      "Control",
      "lcSSc",
      "dcSSc"
    )
  )
  # ---- Combine eligible tissues within each participant ----
  pooled <- pooled |> dplyr::arrange(
    Subtype,
    Clusters,
    Proportions
  )
  pooled$Samples <- factor(pooled$Samples,
    levels = unique(pooled$Samples)
  )
  csv(
    pooled,
    "Pooled_participant_proportions_eligible_tissues_only"
  )
  pooled$FourGroup <- as.character(pooled$Subtype)
  both <- pooled[pooled$Subtype %in% c(
    "lcSSc",
    "dcSSc"
  ), ]
  both$FourGroup <- "SSc"
  four <- rbind(
    pooled,
    both
  )
  group_summary <- four |>
    dplyr::group_by(
      Clusters,
      FourGroup
    ) |>
    dplyr::summarise(
      MeanProps = mean(Proportions),
      n_participants = dplyr::n(),
      pooled_cell_fraction = sum(n_type) / sum(denominator),
      .groups = "drop"
    )
  group_summary$FourGroup <- factor(group_summary$FourGroup,
    levels = group_levels,
    labels = c(
      "Ctrl",
      "SSc",
      "lcSSc",
      "dcSSc"
    )
  )
  csv(
    group_summary,
    "Pooled_group_means_and_cell_weighted_fractions"
  )
  # Pooled plots are descriptive; they have no additional significance tests or stars.
  # ---- Draw participant-level immune compositions ----
  individual_plot <- ggplot2::ggplot(
    pooled,
    ggplot2::aes(Samples,
      Proportions,
      fill = forcats::fct_rev(Clusters)
    )
  ) +
    ggplot2::geom_bar(
      width = 1,
      stat = "identity"
    ) +
    ggplot2::facet_grid(~Subtype,
      scales = "free_x",
      space = "free_x"
    ) +
    ggplot2::scale_fill_manual(
      values = cell_colors,
      name = "Cell Type"
    ) +
    ggplot2::labs(
      y = "Fraction of Total Immune Cells",
      x = "Individuals"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(
        angle = 50,
        hjust = 1.1,
        vjust = 1.1,
        size = 6
      ),
      axis.text.y = ggplot2::element_text(size = 8),
      axis.title = ggplot2::element_text(size = 10),
      plot.title = ggplot2::element_text(
        hjust = .5,
        face = "bold",
        size = 12
      ),
      legend.title = ggplot2::element_text(
        face = "bold",
        size = 10
      ),
      legend.key.size = grid::unit(
        .4,
        "cm"
      ),
      legend.text = ggplot2::element_text(size = 8),
      legend.box.spacing = grid::unit(
        3,
        "pt"
      ),
      legend.position = "bottom",
      legend.margin = ggplot2::margin(
        t = 5,
        r = 0,
        b = 5,
        l = 0
      ),
      panel.spacing = grid::unit(
        1,
        "lines"
      ),
      strip.text = ggplot2::element_text(size = 9)
    ) +
    ggplot2::guides(fill = ggplot2::guide_legend(
      reverse = TRUE,
      nrow = 2
    ))
  # Percentage labels sized from available slice space at the actual export dimensions.
  # Large slices share one cap; shrink only as needed; omit below the readable floor.
  group_label_max_mm <- 5.5
  group_label_min_mm <- 3.0
  # ---- Fit group percentage labels to the exported figure ----
  group_export_width_in <- 8.27 * 1.3
  group_export_height_in <- 3.9 * 1.3
  group_base <- ggplot2::ggplot(
    group_summary,
    ggplot2::aes(FourGroup,
      MeanProps,
      fill = Clusters,
      group = forcats::fct_rev(Clusters)
    )
  ) +
    ggplot2::labs(
      x = "Disease Status",
      y = "Fraction of Total Immune Cells"
    ) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::scale_fill_manual(
      values = cell_colors,
      name = "Cell Type"
    ) +
    ggplot2::theme_classic() +
    ggplot2::theme(
      panel.grid.major = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(
        hjust = .5,
        face = "bold"
      ),
      legend.title = ggplot2::element_text(face = "bold"),
      legend.position = "none",
      legend.key.size = grid::unit(
        .75,
        "cm"
      ),
      legend.box.spacing = grid::unit(
        2,
        "pt"
      ),
      legend.spacing.x = grid::unit(
        .1,
        "cm"
      ),
      legend.text = ggplot2::element_text(size = 8)
    )
  measure_group_labels <- function(
      plot,
      summary_table) {
    built <- ggplot2::ggplot_build(plot)
    bars <- built$data[[1]]
    colour_keys <- toupper(unname(cell_colors[as.character(summary_table$Clusters)]))
    ids <- match(
      paste(
        as.integer(summary_table$FourGroup),
        colour_keys
      ),
      paste(
        as.integer(bars$x),
        toupper(bars$fill)
      )
    )
    stopifnot(
      !anyNA(ids),
      !anyDuplicated(ids)
    )
    layout <- summary_table
    layout$SliceBottom <- bars$ymin[ids]
    layout$SliceTop <- bars$ymax[ids]
    layout$LabelY <- (layout$SliceBottom + layout$SliceTop) / 2
    layout$Label <- sprintf(
      "%.1f%%",
      100 * layout$MeanProps
    )
    # Measure text and panel on a temporary device with the same final physical size.
    # No reference manuscript or previous figure files are modified.
    grDevices::pdf(
      file = NULL,
      width = group_export_width_in,
      height = group_export_height_in
    )
    on.exit(grDevices::dev.off(),
      add = TRUE
    )
    grid::grid.newpage()
    grid::grid.draw(ggplot2::ggplotGrob(plot))
    grid::grid.force()
    vp_names <- grid::grid.ls(
      viewports = TRUE,
      grobs = FALSE,
      print = FALSE
    )$name
    panel_vp <- grep("^panel\\.",
      vp_names,
      value = TRUE
    )
    if (!length(panel_vp)) stop("Cannot measure plot panel for percentage label fitting.")
    grid::seekViewport(panel_vp[1])
    panel_width_mm <- grid::convertWidth(
      grid::unit(
        1,
        "npc"
      ),
      "mm",
      valueOnly = TRUE
    )
    panel_height_mm <- grid::convertHeight(
      grid::unit(
        1,
        "npc"
      ),
      "mm",
      valueOnly = TRUE
    )
    stopifnot(
      panel_width_mm > 0,
      panel_height_mm > 0
    )
    text_metrics <- vapply(
      layout$Label,
      function(label) {
        tg <- grid::textGrob(label,
          gp = grid::gpar(
            fontsize = group_label_max_mm * 72.27 / 25.4,
            fontface = "bold",
            lineheight = 1
          )
        )
        c(
          width = grid::convertWidth(grid::grobWidth(tg),
            "mm",
            valueOnly = TRUE
          ),
          height = grid::convertHeight(grid::grobHeight(tg),
            "mm",
            valueOnly = TRUE
          )
        )
      },
      numeric(2)
    )
    xrange <- diff(built$layout$panel_params[[1]]$x.range)
    yrange <- diff(built$layout$panel_params[[1]]$y.range)
    # Retain readable mast-cell and CD14+ monocyte labels with 0.1 mm clearance above and below.
    vertical_padding_mm <- ifelse(as.character(layout$Clusters) %in% c(
      "Mast",
      "CD14+ Mo"
    ),
    0.2,
    1.0
    )
    layout$AvailableHeight_mm <- pmax(
      0,
      (layout$SliceTop - layout$SliceBottom) / yrange * panel_height_mm - vertical_padding_mm
    )
    layout$AvailableWidth_mm <- pmax(
      0,
      (bars$xmax[ids] - bars$xmin[ids]) / xrange * panel_width_mm - 2.0
    )
    fit <- pmax(
      0,
      pmin(
        1,
        layout$AvailableHeight_mm / text_metrics["height", ],
        layout$AvailableWidth_mm / text_metrics["width", ]
      )
    )
    layout$TextSize_mm <- group_label_max_mm * fit
    layout$Shown <- layout$MeanProps > 0 & layout$TextSize_mm >= group_label_min_mm
    layout$Reason <- ifelse(layout$Shown,
      "Fits at readable size",
      ifelse(layout$MeanProps == 0,
        "Zero-height slice",
        "Would require text below readable minimum"
      )
    )
    # Show a cell type only when ALL FOUR group labels pass the readability check.
    layout$IndividuallyReadable <- layout$Shown
    layout$Shown <- as.logical(ave(layout$IndividuallyReadable,
      layout$Clusters,
      FUN = function(x) length(x) == 4L && all(x)
    ))
    layout$Reason <- ifelse(layout$Shown,
      "All four group labels readable",
      ifelse(layout$IndividuallyReadable,
        "Hidden because another group label is unreadable",
        layout$Reason
      )
    )
    layout$TextHeight_mm <- text_metrics["height", ] * fit
    layout$TextWidth_mm <- text_metrics["width", ] * fit
    stopifnot(
      all(layout$LabelY >= layout$SliceBottom),
      all(layout$LabelY <= layout$SliceTop),
      all(layout$TextHeight_mm[layout$Shown] <= layout$AvailableHeight_mm[layout$Shown] + 1e-8),
      all(layout$TextWidth_mm[layout$Shown] <= layout$AvailableWidth_mm[layout$Shown] + 1e-8)
    )
    grid::upViewport(0)
    layout
  }
  label_layout <- measure_group_labels(
    group_base,
    group_summary
  )
  csv(
    label_layout,
    "Group_bar_percentage_label_layout"
  )
  pct <- label_layout[label_layout$Shown, ,
    drop = FALSE
  ]
  # Explicit centres from the COMPLETE stack keep omitted labels from shifting other labels.
  group_plot <- group_base + ggplot2::geom_text(
    data = pct,
    ggplot2::aes(
      x = FourGroup,
      y = LabelY,
      label = Label,
      size = TextSize_mm
    ),
    inherit.aes = FALSE,
    fontface = "bold",
    color = "black",
    lineheight = 1,
    vjust = .5
  ) + ggplot2::scale_size_identity()
  if (save_figures) for (ext in c(
    "png",
    "pdf"
  )) {
    ggplot2::ggsave(
      filename = paste0(
        "FINAL_Individual Cell Type Proportions.",
        ext
      ),
      plot = individual_plot,
      dpi = 300,
      device = ext,
      path = file.path(
        out,
        "TotalImmuneCompartment"
      ),
      width = 8.27,
      height = 3.9,
      units = "in",
      scale = 1.3
    )
    ggplot2::ggsave(
      filename = paste0(
        "FINAL_Group Cell Type Proportions.",
        ext
      ),
      plot = group_plot,
      dpi = 300,
      device = ext,
      path = file.path(
        out,
        "TotalImmuneCompartment"
      ),
      width = 8.27,
      height = 3.9,
      units = "in",
      scale = 1.3
    )
  }
  # Persist new plot objects for later viewing/editing without rerunning tests.
  # ---- Save new results and document analysis decisions ----
  saveRDS(
    list(
      settings = list(
        minimum_cells = minimum_cells,
        adjustment = "BH across 112 tests",
        save_scale = save_scale,
        group_label_max_mm = group_label_max_mm,
        group_label_min_mm = group_label_min_mm
      ),
      group_label_layout = label_layout,
      tissue_plots = plots,
      combined = combined_plots,
      individual_plot = individual_plot,
      group_plot = group_plot,
      statistics = stats,
      proportions = props,
      inclusion = qc
    ),
    file.path(
      out,
      paste0(
        "CellProportions_",
        analysis_label,
        "_results_and_plots.rds"
      )
    )
  )
  writeLines(
    gsub("50 immune cells",
      paste0(
        minimum_cells,
        " immune cells"
      ),
      c(
        "METHODS: Immune-cell proportions were calculated per participant and tissue among the original 14 annotated immune populations. Participant-tissue units with fewer than 50 immune cells were excluded independently by tissue. No doublet-label or cell-type-diversity filtering was applied. Unobserved populations were assigned zero counts within eligible units. Two-sided unpaired Wilcoxon rank-sum tests used asymptotic tie-corrected P values with continuity correction. BH correction covered all 112 planned hypotheses (14 types x 2 tissues x 4 contrasts).",
        "LEGEND: Points represent participant-tissue proportions; box centers are medians and printed percentages are means. Only significant comparisons receive plotted brackets. The full table retains all comparisons. Stars derive from unrounded BH-adjusted P values: *** <=0.001, ** <=0.01, * <=0.05; ns >0.05. Combined SSc contains each SSc participant once within a test and overlaps subtype groups across separate comparisons. Sample n values are recalculated after tissue-specific filtering.",
        "POOLED FIGURES: Participant compositions pool only eligible tissue units, weighted by captured cell yield within participant. Group bars are arithmetic means of participant proportions, not pooled-cell fractions. Tissue-specific results remain the inferential focus.",
        "DESIGN: Colors, panel order, theme_hc, overlaid boxplot layers, jitter, mean labels and PDF/PNG saving sizes follow NewCellProps. Save scale=1 follows the original saving comment; view scale=3 is configurable. Brackets retain original heights unless shifted upwards to avoid overlap. Legends use actual tissue/group n rather than slicing another panel's counts.",
        "LIMITATIONS: Sample IDs are provisionally pooled within participant-tissue; sorting comparability, visits and multiple skin sites require scientific review. The selected minimum cell count improves sampling precision but cannot validate capture comparability. This is a documented analysis revision after sensitivity exploration; thresholds and BH were not selected by counting significant findings."
      ),
      fixed = TRUE
    ),
    file.path(
      out,
      "METHODS_LEGEND_AND_DECISIONS.txt"
    )
  )
  capture.output(sessionInfo(),
    file = file.path(
      out,
      "sessionInfo.txt"
    )
  )
  csv(
    data.frame(
      file = list.files(out,
        recursive = TRUE
      ),
      bytes = file.info(list.files(out,
        recursive = TRUE,
        full.names = TRUE
      ))$size
    ),
    "Output_manifest"
  )
  if (display_figures) {
    print(individual_plot)
    print(group_plot)
    grid::grid.newpage()
    grid::grid.draw(combined_plots)
  }
  # To view one panel with the original large on-screen scale:
  # print(plot_cell_pair(cell_type_pairs[[1]], plot_data, stats, scale_factor=view_scale))
  cat(
    "CELL_PROPORTIONS_COMPLETE\nANALYSIS:",
    analysis_label,
    "\nOUTPUT_DIRECTORY:",
    normalizePath(out,
      winslash = "/",
      mustWork = TRUE
    ),
    "\nLATEST RUN POINTER:",
    file.path(
      analysis_root,
      "LATEST_RUN.txt"
    ),
    "\n"
  )
  print(flow)
  print(stats |> dplyr::filter(p.adj <= .05) |> dplyr::select(
    Tissue,
    Clustlabs,
    group1,
    group2,
    n1,
    n2,
    mean_difference_pp,
    p,
    p.adj,
    p.sig
  ))
})