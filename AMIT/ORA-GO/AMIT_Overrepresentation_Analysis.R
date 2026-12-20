#################### totimmcellCluster_Profiler #############################
#Load in libs
library(clusterProfiler)
library(ggplot2)
library(scales)
library(tidyverse)
library(Seurat)
library(speckle)
library(ggstance)
library(ggthemes)
library(viridis)

#Load in objects
#tot <- MASTtotimmcell #readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/totimmcell.rds")
nlmega <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/nlmega.rds")
V2NewColnlmega <- readRDS("/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/RDS files/V2NewColnlmega.rds")

#make total immune cells object containing just immune cells (by clusters of nlmega)
Idents(nlmega) <- "RNA_snn_res.0.8"
MASTtotimmcell <- subset(nlmega, idents = c("0", "3", "6", "16", "22", "27", 
                                            "24", "25", "11", 
                                            "8", "9", "10", "15",
                                            "18")) #add in the mast cells

tot <- MASTtotimmcell
Idents(tot) <- "Clustlabs"

#Find DEGs between SSc and Control in totimmCells
Idents(tot) <- "Disease_Status"
totDEGs <- FindAllMarkers(tot,
               slot = "data",
               test.use = "wilcox",
               only.pos = TRUE,
               min.pct = 0.1, 
               logfc.threshold = .25)

totDEGs$ratio <- totDEGs$pct.1/totDEGs$pct.2
totDEGs <- subset(totDEGs, p_val_adj < 0.05) %>%
  arrange(desc(avg_log2FC))

View(totDEGs)
totDEGsFilt <- totDEGs[-grep("RPL|RPS|MT-|HSP|HSPA1A|MTC|MTN|MTR|AC0|AC1|FP5|FP2|AL3",totDEGs$gene),] %>%
  filter(avg_log2FC > 0.4) #was 0.5
View(totDEGsFilt)

genes_to_test_tot <- rownames(totDEGsFilt)

library(clusterProfiler)
library(org.Hs.eg.db)
GO_results_totimm <- enrichGO(gene = genes_to_test_tot, OrgDb = org.Hs.eg.db, keyType = "SYMBOL", ont = "BP")

#write.csv(GO_results_totimm@result, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GO_Terms/GO_results.csv")

GO_results_totimm@result %>% rownames_to_column %>% filter(Count >=4 ) %>% View()

# Keep only the top 15 terms based on adjusted p-value (or another metric, if preferred)
top_terms <- GO_results_totimm@result %>%
  filter(Count > 3) %>%
  arrange(p.adjust) %>%
  slice_head(n = 15) %>%
  mutate(CustomSize = case_when(
    Count == 5 ~ 1,
    Count == 6 ~ 5,
    Count == 7 ~ 9,
    Count == 8 ~ 13,
    Count == 9 ~ 17,
    TRUE ~ NA_real_  # Handle cases where Count doesn't match
    )) %>%
  mutate(Description = str_wrap(Description, width = 40))

#write.csv(top_terms, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GO_Terms/top_GO_terms.csv")

View(top_terms)

#prepare dataframe for plotting, select subset of GO terms for visualization
totimm_GO <- GO_results_totimm@result %>%
  dplyr::slice(c(1,3,7,10,13,14,15,16,20,21,31,36,39,44)) %>% #OLD = #4,8,9,11,12,14,15,16,19,20,29)) %>%
  arrange(p.adjust) %>%
  mutate(Description = factor(Description, levels = rev(unique(totimm_GO$Description))))

View(totimm_GO)


# # fit <- plot(barplot(GO_results_totimm, showCategory = 15))
# fit

#functions for plot
myfuns <- list(min, median, max)
ls_val <- unlist(lapply(myfuns, function(f) f(totimm_GO$p.adjust)))
ls_val
#make plot
plt <- ggplot(top_terms) +
  geom_col(aes(x = Count, 
               y = Description,
               fill = -log10(p.adjust)), 
           width = 0.6) +
  scale_fill_viridis(trans='log10', option = "D",
                     name = "-log10(p-value)") +
  ggtitle("GO Term Enrichment of SSc vs Control Immune Cells") +
  scale_y_discrete(labels = label_wrap(35)) +
  ylab("Pathways") +
  theme_bw() +
  theme(plot.title = element_text(face = "bold"))

plt

ggsave(filename = "MASTORA_totimm.png",
       plot = plt, 
       device = "png", 
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/FINAL_CTRL_VS_SSC/", 
       width = 1300, 
       height = 700, 
       dpi = 150,
       units = "px")


View(totimm_GO)



# Create a dot plot
p <- ggplot(top_terms, aes(
  x = reorder(Description, -Count),  # Order terms by Count
  y = GeneRatio,                     # GeneRatio on y-axis
  #size = CustomSize,                      # Tie size to Count for the legend
  color = -log10(p.adjust)           # Color by significance
)) +
  geom_point(alpha = 0.8, aes(size = CustomSize)) +  # Use CustomSize for actual sizes
  scale_size_continuous(
    name = "Gene Count",             # Legend title
    breaks = c(1, 5, 9, 13, 17),      # Specify breaks corresponding to CustomSize values
    labels = c(5, 6, 7, 8, 9),       # Map CustomSize to original gene counts
  ) +
  scale_color_gradient(low = "blue", high = "red") + # Gradient for significance
  coord_flip() +                      # Flip the axes for horizontal layout
  labs(
    x = "", #GO Term Description",
    y = "Gene Ratio",
    color = expression(-log[10](adjusted~p))#, title = "GO Term Enrichment"
  ) +
  theme_bw(base_size = 10) +     # Use a minimal theme for clarity
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.y = element_text(size = 5.5), # Adjust y-axis label size
    legend.position = "right"
  )

p

# Save the plot for publication (adjust the dimensions for a third of an A4 page)
ggsave(filename = "go_term_enrichment.png",
       plot = p,
       dpi = 600,                  # Set DPI for resolution
       device = "png",             # Specify the format (PNG in this case)
       path = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/GO_Terms",         # Specify your file path here
       width = 8.27,               # Width of A4 paper (in inches)
       height = 3.9,               # Height for 1/3 of A4 (in inches)
       units = "in"                # Use inches for dimensions
)


# Display the plot
print(p)
