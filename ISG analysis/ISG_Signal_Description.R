#Date modified: 10/10/25 --> changed the ISG list to be more specific to Type I IFN,
#fixed problems with original figures


#### Comprehensive ISG signal description
##Load in libraries
library(Seurat)
library(tibble)
library(forcats)
library(tidyverse)
library(speckle)
library(ggstance)
library(ggthemes)
library(Polychrome)
library(patchwork)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(tidyr)
library(ggnewscale)
library(purrr)
library(patchwork)
library(ggpubr)
library(scales)
library(rstatix)
library(gridExtra)
require(webshot2)
require(kableExtra)
library(devtools)
devtools::install_github('immunogenomics/presto')

## Load in objects
mmMyAnnot <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/mmMyAnnot.rds")
Laf_myeloidcellunfilt <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/LAFYATIS/November_2024/newnames_LAF_myeloidcell.rds")
Odell_myeloidcell <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/ODELL/newnames_ODELL_myeloidcell.rds")

############## Format objects

#Amit --> filter out small subsets of cells (Fb-like, DC_XCR1, LC, Mf_TREM2, etc.)
Idents(mmMyAnnot) <- "Annots"
Amit_myeloidcell <- subset(mmMyAnnot, idents = c("CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf"))
unique(Amit_myeloidcell$Annots)
Amit_myeloidcell$Annots <- fct_drop(Amit_myeloidcell$Annots)
unique(Amit_myeloidcell$Annots)

unique(Amit_myeloidcell$Disease_Status)


#Laf --> filter out "FB" and "Proliferating cells" subclusters
Idents(Laf_myeloidcellunfilt) <- "Myeloidcell_labs"
Laf_myeloidcell <- subset(Laf_myeloidcellunfilt, idents = c("M2_Mf", "cDC2", "Inflam_MoDC/Mf", "cDC1", "Mature_DC"))
unique(Laf_myeloidcell$Myeloidcell_labs)
Laf_myeloidcell$Myeloidcell_labs <- fct_drop(Laf_myeloidcell$Myeloidcell_labs)
unique(Laf_myeloidcell$Myeloidcell_labs)

unique(Laf_myeloidcell$Disease_Status)



#Odell
Idents(Odell_myeloidcell) <- "Myeloidcell_labs"
unique(Odell_myeloidcell$Myeloidcell_labs)


unique(Odell_myeloidcell$Disease_Status)

############### 
############### 
############### 
# === IFN Signal Analysis Pipeline for scRNA-seq Data of Myeloid Cells in SSc ===

# List of ISGs to analyze
ISGs <- c(
  # Type I interferon ligands
  "IFNA1","IFNA2","IFNA4","IFNA5","IFNA6","IFNA7","IFNA8","IFNA10","IFNA13","IFNA14","IFNA16","IFNA17","IFNA21",
  "IFNB1","IFNE","IFNK","IFNW1",
  
  # Type I IFN receptor & core signaling molecules
  "IFNAR1","IFNAR2","JAK1","TYK2","STAT1","STAT2","IRF9","IRF7","IRF3",
  
  # Negative regulators / modulators of IFN-I signaling
  "SOCS1","SOCS3","USP18","ZC3H12A","PIAS1","PIAS3","TRIM21","TRIM25",
  
  # Classical/Canonical antiviral ISGs (broadly used readouts)
  "ISG15","MX1","MX2","OAS1","OAS2","OAS3","OASL","EIF2AK2","RNASEL","PKR" ,
  "IFIT1","IFIT2","IFIT3","IFIT5","IFITM1","IFITM2","IFITM3","BST2","RSAD2","Viperin" ,
  
  # Additional antiviral / effector ISGs
  "PML","DDX58","IFIH1","DHX58","ZC3HAV1","TRIM5","TRIM22","TRIM14","TRIM6","TRIM56",
  "APOBEC3A","APOBEC3G","APOBEC3B","SAMHD1","GBP1","GBP2","GBP5","HERC5","HERC6",
  "ISG20","ADAR","CMPK2","IFI6","IFI16","IFI27","IFI35","IFI44","IFI44L","IFIT1B",
  
  # Immune modulators / chemokines commonly induced by IFN-I
  "CXCL10","CXCL11","CCL5","CXCL9",
  
  # Interferon pathway transcriptional regulators & cofactors
  "IRF1","IRF2","IRF5","NMI","STAT3","STAT6","EPSTI1","ZBP1",
  
  # Ubiquitin / ISGylation system components
  "UBE2L6","HERC5","USP18","ISG15","UBE1L" ,
  
  # Membrane / restriction factors and others
  "LY6E","SIGLEC1","SAMD9","SAMD9L","TDRD7","TAP1","TAP2","TAPBP","TRIM21","VPS4A",
  
  # Additional ISGs frequently reported in Type I IFN studies (broad coverage)
  "OAS3","OAS1","OAS2","OASL","MX1","MX2","RSAD2","IFI44","IFI44L","IFI27","IFI27L2",
  "IFI35","IFI6","GBP1","GBP2","GBP3","GBP4","GBP5","IFI44L","ISG15","ISG20","HERC5",
  "USP18","ZC3HAV1","ZC3H12A","DDX60","DDX58","IFITM1","IFITM2","IFITM3","IFIT1","IFIT2",
  "IFIT3","IFIT5","PML","TRIM25","TRIM5","TRIM22","TRIM14","TRIM21","TRIM56","RNASEL",
  "EIF2AK2","ADAR","APOBEC3A","APOBEC3G","BST2","SIGLEC1","LY6E","CXCL10","CXCL11","CCL5",
  "OASL","ISG20","IFIH1","IFI16","IRF7","IRF9","IRF1","STAT1","STAT2","IRF3","JAK1","TYK2",
  "IFNAR1","IFNAR2")
  
  
      #c("ISG15", "ISG20", "ISG54", "ISG56", "ISG58", "ISG60", "IFIT1", "IFIT2", "IFIT3", "IFIT5", 
          #"MX1", "MX2", "OAS1", "OAS2", "OAS3", "OASL", "PKR", "RSAD2", "BST2", "IRF1", 
          #"IRF3", "IRF7", "IRF9", "IFIH1", "DDX58", "cGAS", "ZAP", "TRIM5", "TRIM14", "TRIM21", 
          #"TRIM22", "TRIM25", "TRIM56", "IFI6", "IFI16", "IFI27", "IFI35", "IFI44", "IFI44L", 
          #"IFITM1", "IFITM2", "IFITM3", "MAP3K14", "MOV10", "NAMPT", "RTP4", "TREX1", "UNC84B", 
          #"ADAR", "FAM46C", "LY6E", "MCOLN2", "APOBEC3A", "APOBEC3B", "APOBEC3C", "APOBEC3F", 
          #"APOBEC3G", "GBP1", "GBP2", "GBP4", "GBP5", "HPSE", "CD74", "DDIT4", "PML", "NT5C3", 
          #"P2RY6", "PHF15", "SLC15A3", "SLC25A28", "SSBP3", "STAT1", "STAT2", "USP18", "SOCS1", 
          #"SOCS3", "CXCL9", "CXCL10", "CXCL11", "CCL2", "CCL5", "CCL8", "TLR3", "TLR7", "TLR9", 
          #"RIG-I", "MDA5", "STING", "Viperin", "CH25H", "PARP9", "PARP12", "PARP14", "HLA-A", 
          #"HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "PSMB8", "PSMB9", "PSMB10", "XAF1", "DDX60", 
          #"HERC5", "HERC6", "SP100", "SAMHD1", "ZBP1", "DHX58", "EIF2AK2", "PLSCR1", "RNF213")


# === Analysis for Exploratory Dataset (Amit) ===
# Set the active identities to cluster names
Idents(Amit_myeloidcell) <- "Annots"

# Extract cluster names
amit_clusters <- levels(Amit_myeloidcell$Annots)

# Create empty list to store DE results
amit_DE_list <- list()

# Process each cluster separately
for (cluster in amit_clusters) {
  # Subset for this cluster only
  cluster_obj <- subset(Amit_myeloidcell, cells = WhichCells(Amit_myeloidcell, idents = cluster))
  
  # Set disease status as identity
  Idents(cluster_obj) <- "Disease_Status"
  
  # Run FindAllMarkers with Amit-specific parameters
  # You can customize these parameters as needed
  DE_results <- FindMarkers(cluster_obj,
                               ident.1 = "SSc",
                               ident.2 = "Control",
                               min.pct = 0.05,         # Modify as needed for Amit
                               logfc.threshold = 0.1, # Modify as needed for Amit
                               test.use = "wilcox",    # Modify as needed for Amit
                               only.pos = FALSE)      # Get both up and down regulated genes
  View(DE_results)
  # Add metadata columns
  DE_results$Gene <- rownames(DE_results)
  DE_results$CellType <- cluster
  DE_results$ratio <- DE_results$pct.1/DE_results$pct.2
  DE_results$Dataset <- "Gur et al."
  
  # Add to list
  amit_DE_list[[cluster]] <- DE_results
}

# Combine all Amit results into one dataframe
amit_all_DE <- do.call(rbind, amit_DE_list)

# Create ISG-specific dataframe
amit_ISG_DE <- amit_all_DE[amit_all_DE$Gene %in% ISGs, ]
amit_ISG_DE <- amit_ISG_DE %>% arrange(desc(avg_log2FC))

# Filter for significant ISGs
amit_ISG_DE_sig <- amit_ISG_DE[amit_ISG_DE$p_val_adj < 0.05, ]



# === Analysis for Confirmatory Dataset #1 (Laf) ===
# Set the active identities to cluster names  
Idents(Laf_myeloidcell) <- "Myeloidcell_labs"

# Extract cluster names
laf_clusters <- levels(Laf_myeloidcell$Myeloidcell_labs)

# Create empty list to store DE results
laf_DE_list <- list()

# Process each cluster separately
for (cluster in laf_clusters) {
  # Subset for this cluster only
  cluster_obj <- subset(Laf_myeloidcell, cells = WhichCells(Laf_myeloidcell, idents = cluster))
  
  # Set disease status as identity
  Idents(cluster_obj) <- "Disease_Status"
  
  # Run FindAllMarkers with Laf-specific parameters
  # You can customize these parameters as needed
  DE_results <- FindMarkers(cluster_obj,
                               ident.1 = "SSc",
                               ident.2 = "Control",
                               min.pct = 0.05,         # Modify as needed for Laf
                               logfc.threshold = 0.1,   # Modify as needed for Laf
                               test.use = "wilcox",     # Modify as needed for Laf
                               only.pos = FALSE)       # Get both up and down regulated genes
  
  # Add metadata columns
  DE_results$Gene <- rownames(DE_results)
  DE_results$CellType <- cluster
  DE_results$ratio <- DE_results$pct.1/DE_results$pct.2
  DE_results$Dataset <- "Tabib et al."
  
  # Add to list
  laf_DE_list[[cluster]] <- DE_results
}

# Combine all Laf results into one dataframe
laf_all_DE <- do.call(rbind, laf_DE_list)

# Create ISG-specific dataframe
laf_ISG_DE <- laf_all_DE[laf_all_DE$Gene %in% ISGs, ]
laf_ISG_DE <- laf_ISG_DE %>% arrange(desc(avg_log2FC))

# Filter for significant ISGs
laf_ISG_DE_sig <- laf_ISG_DE[laf_ISG_DE$p_val_adj < 0.05, ]




# === Analysis for Confirmatory Dataset #2 (Odell) ===
# Set the active identities to cluster names
Idents(Odell_myeloidcell) <- "Myeloidcell_labs"

# Extract cluster names
odell_clusters <- levels(Odell_myeloidcell$Myeloidcell_labs)

# Create empty list to store DE results
odell_DE_list <- list()

# Process each cluster separately
for (cluster in odell_clusters) {
  # Subset for this cluster only
  cluster_obj <- subset(Odell_myeloidcell, cells = WhichCells(Odell_myeloidcell, idents = cluster))
  
  # Set disease status as identity
  Idents(cluster_obj) <- "Disease_Status"
  
  # Run FindAllMarkers with Odell-specific parameters
  # You can customize these parameters as needed
  DE_results <- FindMarkers(cluster_obj,
                               ident.1 = "SSc",
                               ident.2 = "Control",
                               min.pct = 0.05,         # Modify as needed for Odell
                               logfc.threshold = 0.1, # Modify as needed for Odell
                               test.use = "wilcox",    # Modify as needed for Odell
                               only.pos = FALSE)      # Get both up and down regulated genes
  
  # Add metadata columns
  DE_results$Gene <- rownames(DE_results)
  DE_results$CellType <- cluster
  DE_results$ratio <- DE_results$pct.1/DE_results$pct.2
  DE_results$Dataset <- "Odell et al."
  
  # Add to list
  odell_DE_list[[cluster]] <- DE_results
}

# Combine all Odell results into one dataframe
odell_all_DE <- do.call(rbind, odell_DE_list)

# Create ISG-specific dataframe
odell_ISG_DE <- odell_all_DE[odell_all_DE$Gene %in% ISGs, ]
odell_ISG_DE <- odell_ISG_DE %>% arrange(desc(avg_log2FC))

# Filter for significant ISGs
odell_ISG_DE_sig <- odell_ISG_DE[odell_ISG_DE$p_val_adj < 0.05, ]






# === Combine all ISG results for visualization ===
all_ISG_results <- rbind(
  amit_ISG_DE,
  laf_ISG_DE,
  odell_ISG_DE
) %>% mutate(Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")))
View(all_ISG_results)

# Create a combined significant ISG dataset
all_ISG_sig <- rbind(
  amit_ISG_DE_sig,
  laf_ISG_DE_sig,
  odell_ISG_DE_sig
) %>% group_by(Gene, CellType) %>% arrange(desc(avg_log2FC)) %>% ungroup() %>% 
  mutate(Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")))
View(all_ISG_sig)
head(all_ISG_sig)

# Save results to file for future use
setwd("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/10_10_25_ISG_Signal_3_datasets")

write.csv(all_ISG_results, "all_ISG_results.csv", row.names = FALSE)
write.csv(all_ISG_sig, "all_ISG_significant.csv", row.names = FALSE)
saveRDS(all_ISG_results, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/10_10_25_ISG_Signal_3_datasets/all_ISG_results.rds")
saveRDS(all_ISG_sig, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/10_10_25_ISG_Signal_3_datasets/all_ISG_sig.rds")

# Save complete DE results for each dataset
write.csv(amit_all_DE, "amit_all_DE.csv", row.names = FALSE)
write.csv(laf_all_DE, "laf_all_DE.csv", row.names = FALSE)
write.csv(odell_all_DE, "odell_all_DE.csv", row.names = FALSE)

all_ISG_results %>%
  group_by(Dataset, CellType) %>%
  summarize() %>%
  ungroup()
###########################
###########################
###########################
###########################
###########################
###########################
###########################
###########################
###########################
###########################





# === Visualization Options for IFN Signal Analysis ===
library(ggplot2)
library(dplyr)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(RColorBrewer)
library(kableExtra)
library(enrichplot)
library(pheatmap)
heatmap_data <- all_ISG_sig %>%
  select(Gene, CellType, avg_log2FC, Dataset) %>%
  pivot_wider(names_from = c(CellType, Dataset), 
              values_from = avg_log2FC)

# Convert to matrix for heatmap
rownames(heatmap_data) <- heatmap_data$Gene
head(heatmap_data)
heatmap_matrix <- as.matrix(heatmap_data[,-1])

# Create color function for the heatmap
col_fun <- colorRamp2(c(min(heatmap_matrix, na.rm = TRUE), 
                        0, 
                        max(heatmap_matrix, na.rm = TRUE)), 
                      c("blue", "white", "red"))

# Create annotation for datasets and cell types
col_info <- data.frame(colnames(heatmap_matrix))
colnames(col_info) <- "col_name"

# 1. HEATMAP VISUALIZATION
# This will show the log2FC values of significant ISGs across all clusters and datasets
create_ifn_heatmap <- function(sig_ISG_data) {
  # Reshape data for heatmap
  heatmap_data <- sig_ISG_data %>%
    select(Gene, CellType, avg_log2FC, Dataset) %>%
    pivot_wider(names_from = c(CellType, Dataset), 
                values_from = avg_log2FC)
  
  # Convert to matrix for heatmap
  rownames(heatmap_data) <- heatmap_data$Gene
  heatmap_matrix <- as.matrix(heatmap_data[,-1])
  
  # Create color function for the heatmap
  col_fun <- colorRamp2(c(min(heatmap_matrix, na.rm = TRUE), 
                          0, 
                          max(heatmap_matrix, na.rm = TRUE)), 
                        c("blue", "white", "red"))
  
  # Create annotation for datasets and cell types
  col_info <- data.frame(colnames(heatmap_matrix))
  colnames(col_info) <- "col_name"
  col_info <- col_info %>%
    separate(col_name, into = c("CellType", "Dataset"), sep = "_")
  
  col_ha <- HeatmapAnnotation(
    CellType = col_info$CellType,
    Dataset = col_info$Dataset,
    col = list(
      CellType = setNames(brewer.pal(n = length(unique(col_info$CellType)), name = "Set1"), 
                          unique(col_info$CellType)),
      Dataset = setNames(c("#E41A1C", "#377EB8", "#4DAF4A"), 
                         c("Exploratory", "Confirmatory1", "Confirmatory2"))
    )
  )
  
  # Create the heatmap
  heatmap <- Heatmap(heatmap_matrix,
                     name = "log2FC",
                     col = col_fun,
                     cluster_rows = TRUE,
                     cluster_columns = TRUE,
                     show_row_names = TRUE,
                     show_column_names = FALSE,
                     top_annotation = col_ha,
                     row_names_gp = gpar(fontsize = 8),
                     column_names_gp = gpar(fontsize = 8),
                     row_dend_width = unit(2, "cm"),
                     column_dend_height = unit(2, "cm"))
  
  return(heatmap)
}














# 2. DOT PLOT VISUALIZATION
# Shows both expression level (size) and log2FC (color) for top ISGs
create_ifn_dotplot <- function(sig_ISG_data, ISG_list) {
  library(dplyr)
  library(ggplot2)
  library(tibble)
  library(scales)
  
  # Correct cell types per dataset
  cell_order <- tibble::tibble(
    Dataset = c(
      rep("Gur et al.", 4),
      rep("Tabib et al.", 5),
      rep("Odell et al.", 5)
    ),
    CellType = c(
      "CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf",
      "Inflam_MoDC/Mf", "M2_Mf", "Mature_DC", "cDC1", "cDC2",
      "Inflam_MoDC/Mf", "M2_Mf", "Mature_DC", "cDC1", "cDC2_Lang"
    )
  ) %>%
    mutate(Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")))
  
  # Dataset outline colors
  dataset_colors <- c(
    "Gur et al."  = "#d84a4a",
    "Tabib et al." = "#6887e2",
    "Odell et al." = "#57c7af"
  )
  
  # Define desired gene order (top to bottom)
  gene_order <- c(
    "UBE2L6","TAPBP","TAP1","STAT1","SOCS3","SAMHD1","SAMD9L",
    "OAS3","OAS2","NMI","MX2","MX1","LY6E","ISG15","ISG20", "IRF1",
    "IFITM3","IFITM2","IFITM1","IFIT3","IFIT2","IFI6","IFI44L",
    "IFI27L2","IFI27","IFI16","EPSTI1","APOBEC3A"," "
  )
  
  # Filter to ISGs present in data
  plot_data <- sig_ISG_data
  
  # Merge to include all cell types
  all_cells <- cell_order %>%
    left_join(plot_data, by = c("Dataset", "CellType")) %>%
    mutate(
      Gene_plot = as.character(Gene),
      Gene_plot = ifelse(is.na(Gene_plot), " ", Gene_plot),  # replace NA with blank
      avg_log2FC_plot = ifelse(is.na(avg_log2FC), 0, avg_log2FC),
      ratio_plot = ifelse(is.na(ratio), 0, ratio),
      stroke_scaled = ifelse(ratio_plot > 0, scales::rescale(ratio_plot, to = c(0.4, 1.5)), 0),
      Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")),
      CellType = factor(CellType, levels = unique(CellType)),
      # Set gene order factor (top to bottom)
      Gene_plot = factor(Gene_plot, levels = rev(gene_order))  
    )
  
  # Only plot non-empty genes
  plot_cells <- all_cells
  
  # Create dot plot
  dotplot <- ggplot(plot_cells, aes(x = CellType, y = Gene_plot)) +
    geom_point(
      aes(
        size = ratio_plot,
        fill = avg_log2FC_plot,
        stroke = stroke_scaled
      ),
      shape = 21,
      color = dataset_colors[plot_cells$Dataset]
    ) +
    facet_wrap(~Dataset, scales = "free_x") +
    scale_fill_gradient2(
      low = "#7b3294",   # negative
      mid = "white",     # zero
      high = "#fdb863",  # positive
      midpoint = 0,
      name = "log2FC"
    ) +
    scale_size_continuous(name = "Expression\nRatio", range = c(1, 6)) +
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),
      strip.background = element_rect(fill = "lightgrey"),
      panel.grid.major = element_line(color = "grey95", size = 0.3),
      panel.grid.minor = element_line(color = "grey97", size = 0.2),
      legend.position = "right"
    ) +
    labs(
      fill = "log2FC",
      size = "Expression\nRatio",
      x = "",
      y = ""
    )
  
  return(dotplot)
}
















# 3. ENRICHMENT SCORE VISUALIZATION
# Calculates and visualizes the overall IFN signature enrichment score
calculate_ifn_score <- function(all_DE_data, ISG_list) {
  # Define correct cell type order per dataset
  cell_order <- tibble::tibble(
    Dataset = c(
      rep("Gur et al.", 4),
      rep("Tabib et al.", 5),
      rep("Odell et al.", 5)
    ),
    CellType = c(
      "CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf",
      "Inflam_MoDC/Mf", "M2_Mf", "Mature_DC", "cDC1", "cDC2",
      "Inflam_MoDC/Mf", "M2_Mf", "Mature_DC", "cDC1", "cDC2_Lang"
    )
  )
  
  # Filter for ISGs
  ISG_data <- all_DE_data
  
  # Summarize per dataset + cell type
  ifn_scores <- ISG_data %>%
    group_by(Dataset, CellType) %>%
    summarize(
      sig_ISG_count = sum(p_val_adj < 0.05, na.rm = TRUE),
      IFN_score = ifelse(
        sig_ISG_count > 0,
        mean(avg_log2FC[p_val_adj < 0.05], na.rm = TRUE),
        0
      ),
      total_ISG_count = n(),
      .groups = "drop"
    ) %>%
    mutate(label_text = ifelse(sig_ISG_count == 0, "", sig_ISG_count)) %>%
    # Ensure all cell types appear and have correct factor order
    right_join(cell_order, by = c("Dataset", "CellType")) %>%
    group_by(Dataset) %>%
    mutate(CellType = factor(CellType, levels = unique(CellType))) %>%
    ungroup() %>%
    # Set Dataset as factor to control facet order
    mutate(Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")))
  
  # Background stripes per dataset
  bg_df <- ifn_scores %>%
    distinct(Dataset, CellType) %>%
    group_by(Dataset) %>%
    arrange(CellType) %>%
    mutate(fill_bg = rep(c("gray95", "gray85"), length.out = n())) %>%
    ungroup() %>%
    mutate(Dataset = factor(Dataset, levels = c("Gur et al.", "Tabib et al.", "Odell et al.")))
  
  # Max y for horizontal lines
  y_max <- 3
  y_buffer <- 0.05  # small space below 0 for labels and ticks
  
  # === Plot ===
  score_plot <- ggplot() +
    # Background stripes
    geom_tile(
      data = bg_df,
      aes(x = CellType, y = y_max/2, fill = fill_bg),
      width = 1,
      height = y_max,
      alpha = 0.3,
      inherit.aes = FALSE,
      show.legend = FALSE
    ) +
    scale_fill_identity() +
    ggnewscale::new_scale_fill() +
    
    # Horizontal lines behind bars
    geom_hline(yintercept = seq(0, y_max, by = 1),
               linetype = "dashed", color = "grey70", size = 0.3) +
    geom_hline(yintercept = seq(0.5, y_max, by = 1),
               linetype = "dotted", color = "grey70", size = 0.2) +
    
    # Tick marks linking bars to labels
    geom_segment(
      data = ifn_scores,
      aes(
        x = CellType,
        xend = CellType,
        y = 0,
        yend = -y_buffer
      ),
      position = position_dodge(width = 0.9),
      color = "grey50",
      size = 0.3
    ) +
    
    # Bars
    geom_bar(
      data = ifn_scores,
      aes(x = CellType, y = IFN_score, fill = Dataset),
      stat = "identity",
      position = position_dodge(width = 0.9),
      color = "white",
      linewidth = 0.2
    ) +
    
    # Bar labels
    geom_text(
      data = ifn_scores,
      aes(x = CellType, y = IFN_score, label = label_text),
      position = position_dodge(width = 0.9),
      vjust = -0.5, size = 3
    ) +
    
    # Dataset colors
    scale_fill_manual(
      name = "Dataset",
      values = c(
        "Gur et al."  = "#d84a4a",
        "Tabib et al." = "#6887e2",
        "Odell et al." = "#57c7af"
      )
    ) +
    
    # Facets
    facet_wrap(~Dataset, scales = "free_x") +
    
    # Theme and axis tweaks
    theme_minimal() +
    theme(
      axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1.30),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.spacing.x = unit(2, "pt"),
      strip.background = element_rect(fill = "lightgrey", color = "black"),
      legend.position = "bottom",
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 9)
    ) +
    
    # Labels and limits
    labs(
      x = "",
      y = "Mean log2FC of significant ISGs",
      fill = "Dataset"
    ) +
    coord_cartesian(ylim = c(-y_buffer, y_max))
  
  return(score_plot)
}













# 4. TABLE VISUALIZATION
# Creates formatted tables with top ISGs per cell type
create_ifn_tables <- function(sig_ISG_data) {
  # List to store tables
  table_list <- list()
  
  # Process each dataset
  for (dataset in unique(sig_ISG_data$Dataset)) {
    # Filter data for this dataset
    dataset_data <- sig_ISG_data %>%
      filter(Dataset == dataset) %>%
      filter(p_val_adj < 0.05)
    
    # Find maximum avg_log2FC value for each cell type
    celltype_max_values <- dataset_data %>%
      group_by(CellType) %>%
      summarize(max_log2FC = max(avg_log2FC, na.rm = TRUE)) %>%
      arrange(desc(max_log2FC)) %>%
      pull(CellType)
    
    # Get top 10 ISGs per cell type
    top_ISGs <- dataset_data %>%
      group_by(CellType) %>%
      top_n(10, avg_log2FC) %>%
      select(Gene, CellType, avg_log2FC, p_val_adj)
    
    # Format p-values in scientific notation
    top_ISGs <- top_ISGs %>%
      mutate(p_val_adj_formatted = formatC(p_val_adj, format = "e", digits = 2))
    
    # Use the order of cell types determined by their maximum avg_log2FC value
    top_ISGs$CellType <- factor(top_ISGs$CellType, levels = celltype_max_values)
    
    # Order by cell type (now ordered by max avg_log2FC) and then by avg_log2FC within each cell type
    top_ISGs <- top_ISGs %>%
      arrange(CellType, desc(avg_log2FC))
    
    # Create a formatted table
    table <- kable(top_ISGs %>% select(Gene, CellType, avg_log2FC, p_val_adj_formatted), 
                   col.names = c("Gene", "CellType", "avg_log2FC", "p_val_adj"),
                   caption = paste("Top 10 ISGs in", dataset, "dataset"),
                   format = "html") %>%
      kable_styling(bootstrap_options = c("striped", "hover", "condensed"),
                    full_width = F) %>%
      column_spec(3, color = "white",
                  background = spec_color(top_ISGs$avg_log2FC, end = 0.8, option = "D")) %>%
      column_spec(4, color = "white",
                  background = spec_color(-log10(top_ISGs$p_val_adj), end = 0.8, option = "B"))
    
    table_list[[dataset]] <- table
  }
  
  return(table_list)
}









View(all_ISG_sig)






unique(all_ISG_sig$Gene)

####################################################################################
####################################################################################
####################################################################################
####################################################################################
####################################################################################
####################################################################################
####################################################################################


# Let's create all visualizations if we have the data
# (This would run after the analysis pipeline)

setwd("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/10_10_25_ISG_Signal_3_datasets/Plots")

# Create heatmap
ifn_heatmap <- create_ifn_heatmap(all_ISG_sig)
ifn_heatmap
pdf("IFN_heatmap.pdf", width = 12, height = 10)
print(ifn_heatmap)
dev.off()

# Create dot plot
ifn_dotplot <- create_ifn_dotplot(all_ISG_sig, ISGs)
ifn_dotplot
pdf("IFN_dotplot.pdf", width = 8, height = 6)
print(ifn_dotplot)
dev.off()

# Create enrichment score visualization
ifn_score_plot <- calculate_ifn_score(all_ISG_results, ISGs)
ifn_score_plot
pdf("IFN_score_plot.pdf", width = 8, height = 6)
print(ifn_score_plot)
dev.off()

# Create tables
ifn_tables <- create_ifn_tables(all_ISG_sig)
ifn_tables
print(ifn_tables[1])
print(ifn_tables[2])
print(ifn_tables[3])

#order tables
ifn_tables <- c(ifn_tables[3], ifn_tables[1], ifn_tables[2])
print(ifn_tables[1])
print(ifn_tables[2])
print(ifn_tables[3])


# 2. Arrange them side by side in a PDF while preserving colors
pdf("FINAL_ISG_tables_combined.pdf", width = 20, height = 10)

table_grobs <- list()
for (i in seq_along(ifn_tables)) {
  # Save each HTML table to a temporary file
  temp_html <- tempfile(fileext = ".html")
  cat(as.character(ifn_tables[[i]]), file = temp_html)
  
  # Convert HTML to PNG using webshot2
  temp_png <- tempfile(fileext = ".png")
  webshot2::webshot(temp_html, temp_png, vwidth = 600, vheight = 800)
  
  # Read the PNG as a grob
  img <- png::readPNG(temp_png)
  table_grobs[[i]] <- rasterGrob(img)
}

# Arrange images side by side
grid.arrange(grobs = table_grobs, ncol = length(table_grobs))

dev.off()



















































# Function to arrange tables side by side in a single PDF page
arrange_tables_side_by_side_pdf <- function(ifn_tables, output_file = "ISG_tables_side_by_side.pdf") {
  # Required packages
  require(gridExtra)
  require(grid)
  require(kableExtra)
  
  # Get dataset names
  dataset_names <- names(ifn_tables)
  
  # Start PDF device with landscape orientation and appropriate width
  pdf(output_file, width = 20, height = 10, paper = "a4r")
  
  # Convert HTML tables to grobs
  table_grobs <- list()
  
  for (i in 1:length(dataset_names)) {
    # Extract HTML content from each table
    html_content <- ifn_tables[[i]]
    
    # Create a title for each dataset
    title_grob <- textGrob(
      dataset_names[i],
      gp = gpar(fontface = "bold", fontsize = 12),
      x = 0.5,
      just = "center"
    )
    
    # Save HTML to temp file and convert to image
    temp_file <- tempfile(fileext = ".html")
    cat(as.character(html_content), file = temp_file)
    
    # Use webshot if available, otherwise use a placeholder
    if (requireNamespace("webshot2", quietly = TRUE)) {
      img_file <- tempfile(fileext = ".png")
      webshot2::webshot(temp_file, img_file, vwidth = 500, vheight = 800)
      img_grob <- rasterGrob(png::readPNG(img_file))
    } else {
      # Create the table directly using tableGrob as a fallback
      # Extract data from the HTML table using XML parsing
      html_doc <- xml2::read_html(as.character(html_content))
      table_rows <- xml2::xml_find_all(html_doc, "//tr")
      
      # Extract headers
      headers <- xml2::xml_find_all(table_rows[1], ".//th")
      col_names <- sapply(headers, xml2::xml_text)
      
      # Extract data rows
      data_rows <- table_rows[-1]  # Skip header row
      table_data <- lapply(data_rows, function(row) {
        cells <- xml2::xml_find_all(row, ".//td")
        sapply(cells, xml2::xml_text)
      })
      
      # Convert to data frame
      df <- do.call(rbind, table_data)
      colnames(df) <- col_names
      
      # Create table grob
      img_grob <- tableGrob(
        df,
        rows = NULL,
        theme = ttheme_minimal(
          core = list(
            fg_params = list(fontsize = 8),
            bg_params = list(fill = rep(c("grey95", "white"), length.out = nrow(df)))
          ),
          colhead = list(
            fg_params = list(fontsize = 9, fontface = "bold"),
            bg_params = list(fill = "grey90")
          )
        )
      )
    }
    
    # Combine title and table
    table_grobs[[i]] <- arrangeGrob(title_grob, img_grob, heights = c(0.1, 0.9))
  }
  
  # Create main title
  main_title <- textGrob(
    "", #Interferon Stimulated Genes (ISGs) Across Datasets
    gp = gpar(fontface = "bold", fontsize = 2), #16
    x = 0.5
  )
  
  # Arrange all tables side by side with main title
  grid.arrange(
    main_title,
    do.call(arrangeGrob, c(table_grobs, ncol = length(dataset_names))),
    heights = c(0.05, 0.95)
  )
  
  # Close PDF device
  dev.off()
  
  return(paste("Created", output_file))
}



#reverse order of tables and then save as pdf
ifn_tables
ifn_tables <- create_ifn_tables(all_ISG_sig)

arrange_tables_side_by_side_pdf(ifn_tables, "DIFF_testISG_tables_combined.pdf")













































# Alternative simplified version that doesn't require webshot2
create_side_by_side_tables_simple <- function(sig_ISG_data, output_file = "ISG_tables_simple.pdf") {
  # Required packages
  require(dplyr)
  require(kableExtra)
  require(gridExtra)
  require(grid)
  
  # Process each dataset and create table content
  datasets <- unique(sig_ISG_data$Dataset)
  table_list <- list()
  
  for (dataset in datasets) {
    # Filter data for this dataset
    dataset_data <- sig_ISG_data %>%
      filter(Dataset == dataset) %>%
      filter(p_val_adj < 0.05)
    
    # Find maximum avg_log2FC value for each cell type
    celltype_max_values <- dataset_data %>%
      group_by(CellType) %>%
      summarize(max_log2FC = max(avg_log2FC, na.rm = TRUE)) %>%
      arrange(desc(max_log2FC)) %>%
      pull(CellType)
    
    # Get top 10 ISGs per cell type
    top_ISGs <- dataset_data %>%
      group_by(CellType) %>%
      top_n(10, avg_log2FC) %>%
      select(Gene, CellType, avg_log2FC, p_val_adj)
    
    # Format p-values in scientific notation
    top_ISGs <- top_ISGs %>%
      mutate(p_val_adj_formatted = formatC(p_val_adj, format = "e", digits = 2))
    
    # Use the order of cell types determined by their maximum avg_log2FC value
    top_ISGs$CellType <- factor(top_ISGs$CellType, levels = celltype_max_values)
    
    # Order by cell type (now ordered by max avg_log2FC) and then by avg_log2FC within each cell type
    top_ISGs <- top_ISGs %>%
      arrange(CellType, desc(avg_log2FC))
    
    # Create a table grob directly
    title_grob <- textGrob(
      paste("Dataset:", dataset),
      gp = gpar(fontface = "bold", fontsize = 12)
    )
    
    # Format the table content
    table_content <- top_ISGs %>% 
      select(Gene, CellType, avg_log2FC, p_val_adj_formatted) %>%
      rename("p-value" = p_val_adj_formatted)
    
    # Create a colorful tableGrob
    table_grob <- tableGrob(
      table_content,
      rows = NULL,
      theme = ttheme_minimal(
        core = list(
          fg_params = list(fontsize = 8),
          bg_params = list(fill = rep(c("grey95", "white"), length.out = nrow(table_content)))
        ),
        colhead = list(
          fg_params = list(fontsize = 9, fontface = "bold"),
          bg_params = list(fill = "grey90")
        )
      )
    )
    
    # Store combined grob
    table_list[[dataset]] <- arrangeGrob(title_grob, table_grob, heights = c(0.05, 0.95))
  }
  
  # Start PDF device with landscape orientation
  pdf(output_file, width = 16, height = 8, paper = "a4r") 
  
  # Create main title
  main_title <- textGrob(
    "", #Interferon Stimulated Genes (ISGs) Across Datasets
    gp = gpar(fontface = "bold", fontsize = 2) #16
  )
  
  # Arrange all tables side by side with main title
  grid.arrange(
    main_title,
    do.call(arrangeGrob, c(table_list, ncol = length(datasets))),
    heights = c(0.05, 0.95)
  )
  
  # Close PDF device
  dev.off()
  
  return(paste("Created", output_file))
}


#reverse order of tables and then save as pdf
ifn_tables <- rev(ifn_tables)
ifn_tables
create_side_by_side_tables_simple(all_ISG_sig, "testISG_tables_combined.pdf")
