#Creation date : 08/09/26
###################### Patient Demographics ###########################
#Load in libraries/packages
library(tidyverse)
library(gtsummary)
library(Seurat)
library(dplyr)

#Load in RDS
nlmega <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/nlmega_NICHESPREP_24_07_2023.rds") #nlmega_COPY_24_07_2023 #new command = 10/10/25
#nlmega <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/nlmega_COPY_24_07_2023.rds")
length(grep("^Ctrl", unique(nlmega$Patient_ID)))

############################### START ##################################
unique(nlmega$Disease_Status)
Idents(nlmega) <- "Disease_Status"
nlmeganoNA = subset(nlmega, idents = c("Control", "SSc"))
Idents(nlmeganoNA) <- "RNA_snn_res.0.8"

md <- nlmeganoNA@meta.data
unique(md$Disease_Status)
unique(md$Disease_Subtype)
md$Patient_ID <- factor(md$Patient_ID, levels = unique(md$Patient_ID))
md$Disease_Status[grep("Control", md$Disease_Status)] <- "Controls" #grammar
md$Disease_Subtype[grep("Control", md$Disease_Status)] <- "Controls" #grammar

unique(md$Disease_Status)
unique(md$Disease_Subtype)

# Step 0: Fix data entry errors in the four controls
# Convert 0 values to "?" for DLCO and ILD_Severity in these patients
md <- md %>%
  mutate(
    DLCO = case_when(
      Patient_ID %in% c("Ctrl055", "Ctrl056", "Ctrl057", "Ctrl060") ~ "?",
      TRUE ~ DLCO
    ),
    ILD_Severity = case_when(
      Patient_ID %in% c("Ctrl055", "Ctrl056", "Ctrl057", "Ctrl060") ~ "?",
      TRUE ~ ILD_Severity
    )
  )


# Step 1: Convert all "?" and "N/A" to NA explicitly
ind <- md %>% data.frame() %>%
  group_by(Patient_ID) %>%
  summarise_all(first) %>%
  distinct(Patient_ID, .keep_all = TRUE) %>%
  ungroup() %>%
  dplyr::select(1,2:4,8:10,14:38) %>% 
  dplyr::rename("Sex" = "Gender", "Disease_Duration" = "Duration", "Autoantibodies" = "Autoantibody_Cat") %>%
  dplyr::mutate(
    Disease_Duration = case_when(
      Disease_Duration == "?" ~ "0",
      TRUE ~ Disease_Duration),
    Disease_Duration = as.numeric(Disease_Duration),
    Disease_Status = factor(Disease_Status, levels = c("Controls", "SSc")),
    Disease_Subtype = factor(Disease_Subtype, levels = c("Controls", "lcSSc", "dcSSc")),
    Sex = factor(Sex, levels = c("M", "F")),
    Disease_Duration = dplyr::case_when(
      Disease_Duration == 0 ~ "NA",
      Disease_Duration <= 3 & Disease_Duration > 0 ~ "Early",
      Disease_Duration > 3 & Disease_Duration < 10 ~ "Intermediate",
      Disease_Duration >= 10  ~ "Late",),
    Disease_Duration = factor(
      Disease_Duration,
      levels = c("NA", "Early", "Intermediate", "Late")),
    Skin_Score = dplyr::case_when(
      Skin_Score >= 20 ~ "High",
      Skin_Score < 20 & Skin_Score > 10 ~ "Intermediate",
      Skin_Score <= 10 ~ "Low"
    ),
    Skin_Score = factor(
      Skin_Score,
      levels = c("Low", "Intermediate", "High")
    ),
    # Recode Autoantibodies
    Autoantibodies = recode(Autoantibodies,
                            "ACA" = "ACA",
                            "ACA/Urnp" = "ACA+Anti-U1RNP",
                            "ANA" = "Other ANA",
                            "Neg" = "Negative",
                            "RNAPIII" = "Anti-RNA Pol III",
                            "scl70" = "Anti-Scl-70"),
    # Reorder Autoantibodies by descending frequency
    Autoantibodies = fct_infreq(Autoantibodies),
    Autoantibodies = fct_rev(Autoantibodies)) %>% # optional: reverse to get descending order
  mutate(across(c(ILD, FVC, DLCO, ILD_Severity), ~na_if(., "?"))) %>%
  mutate(across(c(ILD, FVC, ILD_Severity), ~na_if(., "N/A"))) %>%
  # Step 2: Convert to numeric, replacing non-numeric values with NA
  mutate(across(c(ILD, FVC, DLCO, ILD_Severity), ~as.numeric(as.character(.)))) %>%
  # Step 3: Replace NA with 400
  mutate(across(c(ILD, FVC, DLCO, ILD_Severity), ~ifelse(is.na(.), 400, .)))

# Recode with 400 mapped to "Unknown"
ind <- ind %>%
  mutate(
    ILD_Presence = case_when(
      ILD == 0 ~ "Absent",
      ILD == 1 ~ "Present",
      ILD == 400 ~ "Unknown",
      TRUE ~ NA_character_
    ),
    ILD_Presence = factor(
      ILD_Presence,
      levels = c("Absent", "Present", "Unknown")),
    
    FVC_Category = case_when(
      FVC == 0 ~ "Normal",
      FVC == 1 ~ "Mild",
      FVC == 2 ~ "Moderate",
      FVC == 3 ~ "Severe",
      FVC == 4 ~ "Very Severe",
      FVC == 400 ~ "Unknown",
      TRUE ~ NA_character_
    ),
    FVC_Category = factor(
      FVC_Category,
      levels = c("Normal", "Mild", "Moderate", "Severe", "Very Severe", "Unknown")),
    
    DLCO_Category = case_when(
      DLCO == 400 ~ "Unknown",  # Prioritize 400 check
      DLCO >= 80 ~ "Normal",
      DLCO >= 70 & DLCO <= 79 ~ "Mild",
      DLCO >= 60 & DLCO <= 69 ~ "Moderate",
      DLCO < 60 ~ "Severe",
      TRUE ~ NA_character_
    ),
    DLCO_Category = factor(
      DLCO_Category,
      levels = c("Normal", "Mild", "Moderate", "Severe", "Unknown")),
    
    ILD_Severity_Category = case_when(
      ILD_Severity == 0 ~ "None",
      ILD_Severity <= 40 ~ "Mild",
      ILD_Severity <= 70 ~ "Moderate",
      ILD_Severity == 400 ~ "Unknown",
      ILD_Severity > 70 ~ "Severe",
      TRUE ~ NA_character_
    ),
    ILD_Severity_Category = factor(
      ILD_Severity_Category,
      levels = c("None", "Mild", "Moderate", "Severe", "Unknown")),
    
    ILD_Extent = case_when(
      (FVC == 400 | ILD_Severity == 400) ~ "Unknown",
      (FVC >= 2 | ILD_Severity > 70) ~ "Extensive",
      (FVC <= 1 & ILD_Severity <= 70) ~ "Limited",
      TRUE ~ NA_character_
    )
  ) %>%
  # Reorder columns after ILD_Severity (assumed as column 20 without "md.")
  relocate(ILD_Presence, FVC_Category, DLCO_Category, ILD_Severity_Category, ILD_Extent, 
           .after = ILD_Severity)

View(ind)
View(md)

#saveRDS(ind, file = "/gpfs/gibbs/project/hinchcliff/dan46/Single-Cell/PublishPlots/ind.rds")
######### Start Building Visual Representation Table ########

#assign labels for correct titles in gtsummary table
library(labelled)
var_label(ind) <- list(
  Disease_Status = "Disease Status",
  Disease_Duration = "Disease Duration",
  Skin_Score = "Skin Score",
  Autoantibodies = "Autoantibodies",
  ILD_Presence = "ILD",
  FVC_Category = "FVC Category"
  #DLCO_Category = "DLCO Category",
  #ILD_Severity_Category = "ILD Severity",
  #ILD_Extent = "ILD Extent"
)


#####Create summary table
theme_gtsummary_journal(journal = "jama")

nlmega_summary_table <- ind %>%
  dplyr::select(
    Disease_Subtype, Sex, Age, Disease_Duration, Skin_Score, 
    Autoantibodies, ILD_Presence, FVC_Category
  ) %>%
  tbl_summary(
    by = Disease_Subtype,
    missing = "ifany",
    statistic = list(
      all_continuous() ~ "{mean} ({sd})",
      all_categorical() ~ "{n} ({p}%)"
    )
  ) %>%
  add_p(
    test.args = all_tests("fisher.test") ~ list(workspace = 2e9)
  ) %>% 
  separate_p_footnotes() %>%
  add_n() %>%
  bold_labels() %>%
  
  # Remove "(0%)" and "(100%) when percentage is zero or 100%
  modify_table_body(
    ~ .x %>%
      dplyr::mutate(
        dplyr::across(
          dplyr::starts_with("stat_"),
          ~ stringr::str_replace(
            .x,
            "\\s*\\((?:0|100)(?:\\.0+)?%\\)$",
            ""
          )
        )
      )
  ) %>%
  
  as_flex_table()

nlmega_summary_table


# Save as png
ft2 <- nlmega_summary_table %>%
  flextable::autofit() %>%
  flextable::fontsize(size = 9, part = "all") %>%
  flextable::line_spacing(space = 1.4, part = "header") %>%
  
  # give header more room away from the top border
  flextable::padding(
    padding.top = 8,
    padding.bottom = 4,
    part = "header"
  ) %>%
  
  # body spacing
  flextable::padding(
    padding.top = 3,
    padding.bottom = 3,
    part = "body"
  ) %>%
  
  # give footer/footnotes a bit of room
  flextable::padding(
    padding.top = 3,
    padding.bottom = 6,
    part = "footer"
  ) %>%
  flextable::fontsize(size = 8, part = "footer") %>%
  
  flextable::valign(valign = "center", part = "all") %>%
  flextable::align(align = "center", part = "all")

ragg::agg_png(
  filename = "/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/PublishPlots/FINAL_UpdatedDescriptiveTable_08_09_26.png",
  width = 8.27,
  height = 11.69,
  units = "in",
  res = 300,
  background = "white"
)

grid::grid.newpage()

# draw with margins so top header and bottom footnotes don't get clipped
grid::pushViewport(
  grid::viewport(
    x = 0.5, y = 0.52,
    width = 0.96, height = 0.92
  )
)

grid::grid.draw(
  flextable::gen_grob(ft2, fit = "width")
)

grid::popViewport()
dev.off()
