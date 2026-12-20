# ============================================================
# PATIENT-LEVEL TYPE I IFN ANALYSIS
#
# Goal:
# 1. Score the exact Hallmark type I IFN gene set used for GSEA
# 2. Calculate IFN activity for each:
#       Patient x Myeloid Cell Type
# 3. Determine which dcSSc patients consistently show
#    elevated IFN-I activity
# 4. Merge patient-level clinical metadata
# 5. Test association with:
#       - mRSS / Skin Score
#       - Disease Duration
#       - ILD
#       - ILD Severity
#       - FVC
#       - DLCO
#       - Autoantibody status
#
# IMPORTANT:
# Statistical unit = PATIENT, not individual cell.
#
# ============================================================


# ============================================================
# 0. LIBRARIES
# ============================================================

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
library(UCell)
library(escape)
library(gtools)

# ------------------------------------------------------------
# Seurat object
# ------------------------------------------------------------
mmMyAnnot <- readRDS("/nfs/roberts/project/pi_mh2394/dan46/project/Single-Cell/RDS files/mmMyAnnot.rds")


#create identical object for myeloid_obj
Idents(mmMyAnnot) <- "Annots"
unique(mmMyAnnot$Annots)
myeloid_obj <- subset(mmMyAnnot, idents = c("CD14+ Monocyte", "CD16+ Monocyte", "DC", "Mf"))
unique(myeloid_obj$Annots)
myeloid_obj$Annots<-fct_drop(myeloid_obj$Annots)
unique(myeloid_obj$Annots)

myeloid_obj <- ScaleData(myeloid_obj, features = rownames(myeloid_obj))



#Sanity check for myeloid_obj (presence/absence of NAs)
sum(is.na(myeloid_obj$Disease_Status)) # 0 NA's
names(myeloid_obj@meta.data)

#Rename disease_duration
myeloid_obj@meta.data <- myeloid_obj@meta.data %>%
  dplyr::rename("Disease_Duration" = "Duration")


#Create Type I IFN gene list
GS.H <- getGeneSets(species = "Homo sapiens",
                    library = "H")

grep(
  "INTERFERON",
  names(GS.H),
  value = TRUE
)



TypeI_IFN_genes <- GS.H[["HALLMARK-INTERFERON-ALPHA-RESPONSE"]]

TypeI_IFN_genes

TypeI_IFN_genes_present <- intersect(
  TypeI_IFN_genes,
  rownames(myeloid_obj)
)

length(TypeI_IFN_genes)
length(TypeI_IFN_genes_present)

setdiff(
  TypeI_IFN_genes,
  rownames(myeloid_obj)
)

# ============================================================
# CLEAN CLINICAL METADATA FOR PATIENT-LEVEL IFN ANALYSIS
#
# IMPORTANT:
#
# - Original clinical columns are retained.
# - Continuous measurements get cleaned numeric versions.
# - Useful categorical versions are created separately.
# - Disease_Status and Disease_Subtype are cleaned in place.
# - Autoantibody_Cat is cleaned in place.
#
# Based on Gur et al. clinical metadata structure.
# ============================================================
# ============================================================
# 0. HELPER FUNCTIONS
# ============================================================


# ------------------------------------------------------------
# Convert common missing-value strings to NA and then numeric
# ------------------------------------------------------------

clean_numeric <- function(x) {
  
  x <- as.character(x)
  
  x[
    x %in% c(
      "",
      "?",
      "NA",
      "N/A",
      "na",
      "n/a",
      "NaN"
    )
  ] <- NA_character_
  
  suppressWarnings(
    as.numeric(x)
  )
}


# ------------------------------------------------------------
# Same as above, but treat 0 as missing.
#
# ONLY use this for measurements where 0 is physiologically
# implausible and appears to mean "not measured".
#
# Examples:
#   DLCO
#   PAP
#   LVEF
#   FVC % predicted
# ------------------------------------------------------------

clean_numeric_zero_to_na <- function(x) {
  
  x <- clean_numeric(x)
  
  x[
    !is.na(x) &
      x == 0
  ] <- NA_real_
  
  x
}


# ------------------------------------------------------------
# Convert binary clinical variables:
#
# 0 -> No
# 1 -> Yes
# ? -> NA
# ------------------------------------------------------------

clean_binary <- function(x) {
  
  x <- as.character(x)
  
  x[
    x %in% c(
      "",
      "?",
      "NA",
      "N/A"
    )
  ] <- NA_character_
  
  x <- dplyr::recode(
    x,
    "0" = "No",
    "1" = "Yes",
    .default = x
  )
  
  factor(
    x,
    levels = c(
      "No",
      "Yes"
    )
  )
}


# ------------------------------------------------------------
# Clean a 0-4 severity score
# ------------------------------------------------------------

clean_severity_numeric <- function(x) {
  
  x <- clean_numeric(x)
  
  x[
    !is.na(x) &
      !x %in% 0:4
  ] <- NA_real_
  
  x
}


# ------------------------------------------------------------
# Create ordered factor from 0-4 severity score
# ------------------------------------------------------------

clean_severity_factor <- function(x) {
  
  x <- clean_severity_numeric(x)
  
  factor(
    x,
    levels = 0:4,
    ordered = TRUE
  )
}


# ============================================================
# 1. CLEAN / EXPAND METADATA
# ============================================================

myeloid_obj@meta.data <- myeloid_obj@meta.data %>%
  
  mutate(
    
    # ========================================================
    # DISEASE STATUS
    #
    # Clean in place.
    # ========================================================
    
    Disease_Status = factor(
      as.character(Disease_Status),
      levels = c(
        "Control",
        "SSc"
      )
    ),
    
    
    # ========================================================
    # DISEASE SUBTYPE
    #
    # Clean in place.
    #
    # Maintain your preferred order:
    # Control -> lcSSc -> dcSSc
    # ========================================================
    
    Disease_Subtype = factor(
      as.character(Disease_Subtype),
      levels = c(
        "Control",
        "lcSSc",
        "dcSSc"
      )
    ),
    
    
    # ========================================================
    # GENDER
    # ========================================================
    
    Gender = factor(
      as.character(Gender),
      levels = c(
        "F",
        "M"
      )
    ),
    
    
    # ========================================================
    # TISSUE
    # ========================================================
    
    Tissue = factor(
      as.character(Tissue),
      levels = c(
        "Blood",
        "Skin"
      )
    ),
    
    
    # ========================================================
    # AGE
    #
    # Preserve original Age.
    # Create numeric analysis variable.
    # ========================================================
    
    Age_Numeric = clean_numeric(
      Age
    ),
    
    
    # ========================================================
    # SKIN SCORE / mRSS
    #
    # Preserve original Skin_Score.
    #
    # Create:
    #   Skin_Score_Numeric
    #   Skin_Score_Category
    #
    # NOTE:
    # mRSS = 0 is biologically valid and MUST NOT become NA.
    # ========================================================
    
    Skin_Score_Numeric = clean_numeric(
      Skin_Score
    ),
    
    Skin_Score_Category = case_when(
      
      is.na(
        Skin_Score_Numeric
      ) ~ NA_character_,
      
      Skin_Score_Numeric <= 10 ~
        "LowSS",
      
      Skin_Score_Numeric > 10 &
        Skin_Score_Numeric < 20 ~
        "InterSS",
      
      Skin_Score_Numeric >= 20 ~
        "HighSS"
    ),
    
    Skin_Score_Category = factor(
      Skin_Score_Category,
      levels = c(
        "HighSS",
        "InterSS",
        "LowSS"
      )
    ),
    
    
    # ========================================================
    # DISEASE DURATION
    #
    # Preserve original Disease_Duration.
    #
    # IMPORTANT:
    # "?" becomes NA, NOT 0.
    #
    # Create:
    #   Disease_Duration_Numeric
    #   Disease_Duration_Category
    # ========================================================
    
    Disease_Duration_Numeric = clean_numeric(
      Disease_Duration
    ),
    
    Disease_Duration_Category = case_when(
      
      is.na(
        Disease_Duration_Numeric
      ) ~ NA_character_,
      
      Disease_Duration_Numeric > 0 &
        Disease_Duration_Numeric <= 3 ~
        "Early",
      
      Disease_Duration_Numeric > 3 &
        Disease_Duration_Numeric < 10 ~
        "Intermediate",
      
      Disease_Duration_Numeric >= 10 ~
        "Late",
      
      TRUE ~ NA_character_
    ),
    
    Disease_Duration_Category = factor(
      Disease_Duration_Category,
      levels = c(
        "Early",
        "Intermediate",
        "Late"
      )
    ),
    
    
    # ========================================================
    # AUTOANTIBODY
    #
    # Clean in place.
    # ========================================================
    
    Autoantibody_Cat = dplyr::recode(
      as.character(Autoantibody_Cat),
      
      "Neg" = "Negative",
      "ANA" = "ANA",
      "ACA" = "ACA",
      "ACA/Urnp" = "ACA/Urnp",
      "scl70" = "Scl-70",
      "RNAPIII" = "RNAPIII",
      
      .default =
        as.character(
          Autoantibody_Cat
        )
    ),
    
    Autoantibody_Cat = factor(
      Autoantibody_Cat,
      levels = c(
        "Negative",
        "ANA",
        "ACA",
        "ACA/Urnp",
        "Scl-70",
        "RNAPIII"
      )
    ),
    
    
    # ========================================================
    # DIGITAL ULCERS
    #
    # DU = binary presence/absence.
    #
    # DU_Severity appears to be a 0-4 severity score.
    # ========================================================
    
    DU_Status = clean_binary(
      DU
    ),
    
    DU_Severity_Score = clean_severity_numeric(
      DU_Severity
    ),
    
    DU_Severity_Ordered = clean_severity_factor(
      DU_Severity
    ),
    
    
    # ========================================================
    # GASTROINTESTINAL INVOLVEMENT
    # ========================================================
    
    GI_Status = clean_binary(
      GI
    ),
    
    GI_Severity_Score = clean_severity_numeric(
      GI_Severity
    ),
    
    GI_Severity_Ordered = clean_severity_factor(
      GI_Severity
    ),
    
    
    # ========================================================
    # INTERSTITIAL LUNG DISEASE
    #
    # Binary ILD presence/absence.
    # ========================================================
    
    ILD_Status = clean_binary(
      ILD
    ),
    
    
    # ========================================================
    # PULMONARY SEVERITY SCORE
    #
    # IMPORTANT:
    #
    # Your original column "FVC" contains only:
    #
    # 0, 1, 2, 3, 4
    #
    # Therefore it behaves like the pulmonary/Medsger
    # severity score rather than FVC % predicted.
    #
    # Preserve FVC untouched.
    # Create explicit analysis variables.
    # ========================================================
    
    Pulmonary_Severity_Score =
      clean_severity_numeric(
        FVC
      ),
    
    Pulmonary_Severity_Ordered =
      clean_severity_factor(
        FVC
      ),
    
    
    # ========================================================
    # FVC % PREDICTED
    #
    # IMPORTANT INTERPRETATION:
    #
    # The original "ILD_Severity" column ranges approximately
    # 27-102, which is much more compatible with FVC %
    # predicted than a 0-4 severity score.
    #
    # Therefore create:
    #
    #   FVC_Percent_Predicted
    #
    # BUT preserve the original ILD_Severity column.
    #
    # 0 is treated as missing/not measured.
    # ========================================================
    
    FVC_Percent_Predicted =
      clean_numeric_zero_to_na(
        ILD_Severity
      ),
    
    
    # ========================================================
    # DLCO % PREDICTED
    #
    # Values up to ~115 are compatible with % predicted.
    #
    # 0 is treated as missing/not measured.
    # ========================================================
    
    DLCO_Percent_Predicted =
      clean_numeric_zero_to_na(
        DLCO
      ),
    
    
    # ========================================================
    # PULMONARY HYPERTENSION
    # ========================================================
    
    PHT_Status = clean_binary(
      PHT
    ),
    
    
    # ========================================================
    # PULMONARY ARTERY PRESSURE
    #
    # Continuous pressure measurement.
    #
    # 0 is treated as missing/not measured.
    # ========================================================
    
    PAP_mmHG_Numeric =
      clean_numeric_zero_to_na(
        PAP_mmHG
      ),
    
    
    # ========================================================
    # PULMONARY HYPERTENSION SEVERITY
    # ========================================================
    
    PAP_Severity_Score =
      clean_severity_numeric(
        PAP_Severity
      ),
    
    PAP_Severity_Ordered =
      clean_severity_factor(
        PAP_Severity
      ),
    
    
    # ========================================================
    # CARDIAC INVOLVEMENT
    # ========================================================
    
    Heart_Status = clean_binary(
      Heart
    ),
    
    
    # ========================================================
    # EJECTION FRACTION
    #
    # Original variable = EJF.
    #
    # Median ~65 and range up to ~75 strongly suggest LVEF %.
    #
    # 0 is treated as missing/not measured.
    # ========================================================
    
    LVEF_Percent =
      clean_numeric_zero_to_na(
        EJF
      ),
    
    
    # ========================================================
    # CARDIAC SEVERITY
    # ========================================================
    
    Heart_Severity_Score =
      clean_severity_numeric(
        Heart_Severity
      ),
    
    Heart_Severity_Ordered =
      clean_severity_factor(
        Heart_Severity
      ),
    
    
    # ========================================================
    # MYOPATHY
    # ========================================================
    
    Myopathy_Status = clean_binary(
      Myopathy
    ),
    
    Myopathy_Severity_Score =
      clean_severity_numeric(
        Myopathy_Severity
      ),
    
    Myopathy_Severity_Ordered =
      clean_severity_factor(
        Myopathy_Severity
      ),
    
    
    # ========================================================
    # SCLERODERMA RENAL CRISIS
    # ========================================================
    
    Renal_SRC_Status = clean_binary(
      Renal_SRC
    ),
    
    Renal_SRC_Severity_Score =
      clean_severity_numeric(
        Renal_SRC_Severity
      ),
    
    Renal_SRC_Severity_Ordered =
      clean_severity_factor(
        Renal_SRC_Severity
      ),
    
    
    # ========================================================
    # JOINT CONTRACTURES / SYNOVITIS
    # ========================================================
    
    Joint_Contracture_Synovitis_Status =
      clean_binary(
        Joint_Contracture_Synovitis
      ),
    
    
    # ========================================================
    # DMARD THERAPY
    #
    # Preserve original Therapy_DMARDs.
    #
    # Create cleaned categorical variable.
    # ========================================================
    
    Therapy_DMARDs_Clean =
      as.character(
        Therapy_DMARDs
      ),
    
    Therapy_DMARDs_Clean =
      dplyr::na_if(
        Therapy_DMARDs_Clean,
        "N/A"
      ),
    
    Therapy_DMARDs_Clean =
      dplyr::na_if(
        Therapy_DMARDs_Clean,
        "?"
      ),
    
    Therapy_DMARDs_Clean =
      factor(
        Therapy_DMARDs_Clean
      ),
    
    
    # ========================================================
    # ANY DMARD
    # ========================================================
    
    Any_DMARD = case_when(
      
      is.na(
        Therapy_DMARDs_Clean
      ) ~ NA_character_,
      
      as.character(
        Therapy_DMARDs_Clean
      ) == "0" ~
        "No",
      
      TRUE ~
        "Yes"
    ),
    
    Any_DMARD = factor(
      Any_DMARD,
      levels = c(
        "No",
        "Yes"
      )
    )
  )


# ============================================================
# 2. CREATE INDIVIDUAL THERAPY FLAGS
#
# Useful if you want to ask whether IFN-high patients are
# disproportionately receiving MMF, MTX, HCQ, etc.
#
# These are derived from the original combination strings.
# ============================================================

therapy_string <- as.character(
  myeloid_obj$Therapy_DMARDs
)


therapy_string[
  therapy_string %in%
    c(
      "N/A",
      "?",
      ""
    )
] <- NA_character_


myeloid_obj$MMF_Therapy <- factor(
  case_when(
    is.na(therapy_string) ~ NA_character_,
    grepl("\\bMMF\\b", therapy_string) ~ "Yes",
    TRUE ~ "No"
  ),
  levels = c(
    "No",
    "Yes"
  )
)


myeloid_obj$MTX_Therapy <- factor(
  case_when(
    is.na(therapy_string) ~ NA_character_,
    grepl("\\bMTX\\b", therapy_string) ~ "Yes",
    TRUE ~ "No"
  ),
  levels = c(
    "No",
    "Yes"
  )
)


myeloid_obj$HCQ_Therapy <- factor(
  case_when(
    is.na(therapy_string) ~ NA_character_,
    grepl("\\bHCQ\\b", therapy_string) ~ "Yes",
    TRUE ~ "No"
  ),
  levels = c(
    "No",
    "Yes"
  )
)


myeloid_obj$AZA_Therapy <- factor(
  case_when(
    is.na(therapy_string) ~ NA_character_,
    grepl("\\bAZA\\b", therapy_string) ~ "Yes",
    TRUE ~ "No"
  ),
  levels = c(
    "No",
    "Yes"
  )
)


myeloid_obj$IVIG_Therapy <- factor(
  case_when(
    is.na(therapy_string) ~ NA_character_,
    grepl("\\bIVIG\\b", therapy_string) ~ "Yes",
    TRUE ~ "No"
  ),
  levels = c(
    "No",
    "Yes"
  )
)


# ============================================================
# 3. INSPECT IMPORTANT CLEANED VARIABLES
# ============================================================

cat(
  "\n\n========================================\n",
  "DISEASE STATUS\n",
  "========================================\n"
)

print(
  table(
    myeloid_obj$Disease_Status,
    useNA = "ifany"
  )
)


cat(
  "\n\n========================================\n",
  "DISEASE SUBTYPE\n",
  "========================================\n"
)

print(
  table(
    myeloid_obj$Disease_Subtype,
    useNA = "ifany"
  )
)


cat(
  "\n\n========================================\n",
  "AUTOANTIBODY\n",
  "========================================\n"
)

print(
  table(
    myeloid_obj$Autoantibody_Cat,
    useNA = "ifany"
  )
)


cat(
  "\n\n========================================\n",
  "ILD STATUS\n",
  "========================================\n"
)

print(
  table(
    myeloid_obj$ILD_Status,
    useNA = "ifany"
  )
)


cat(
  "\n\n========================================\n",
  "PULMONARY SEVERITY SCORE\n",
  "========================================\n"
)

print(
  table(
    myeloid_obj$Pulmonary_Severity_Ordered,
    useNA = "ifany"
  )
)


# ============================================================
# 4. CONTINUOUS VARIABLE SUMMARY
#
# NOTE:
# This is still a CELL-LEVEL summary and should only be used
# to verify that cleaning worked.
#
# Actual clinical statistics must be patient-level.
# ============================================================

continuous_variables <- c(
  "Age_Numeric",
  "Skin_Score_Numeric",
  "Disease_Duration_Numeric",
  "FVC_Percent_Predicted",
  "DLCO_Percent_Predicted",
  "PAP_mmHG_Numeric",
  "LVEF_Percent"
)

continuous_summary <- lapply(
  continuous_variables,
  function(current_variable) {
    
    x <- myeloid_obj@meta.data[[current_variable]]
    
    x_nonmissing <- x[!is.na(x)]
    
    data.frame(
      Variable = current_variable,
      
      N = length(x_nonmissing),
      
      Min = if(length(x_nonmissing) > 0) {
        min(x_nonmissing)
      } else {
        NA_real_
      },
      
      Median = if(length(x_nonmissing) > 0) {
        median(x_nonmissing)
      } else {
        NA_real_
      },
      
      Mean = if(length(x_nonmissing) > 0) {
        mean(x_nonmissing)
      } else {
        NA_real_
      },
      
      Max = if(length(x_nonmissing) > 0) {
        max(x_nonmissing)
      } else {
        NA_real_
      }
    )
  }
) %>%
  dplyr::bind_rows()

print(continuous_summary)


# ============================================================
# 5. CREATE PATIENT-LEVEL CLINICAL DATA
#
# IMPORTANT:
#
# This is the table you should use for clinical associations.
#
# One row = one patient.
# ============================================================

clinical_variables <- c(
  
  "Patient_ID",
  
  "Disease_Status",
  "Disease_Subtype",
  
  "Gender",
  "Age_Numeric",
  
  "Disease_Duration_Numeric",
  "Disease_Duration_Category",
  
  "Autoantibody_Cat",
  
  "Skin_Score_Numeric",
  "Skin_Score_Category",
  
  "DU_Status",
  "DU_Severity_Score",
  "DU_Severity_Ordered",
  
  "GI_Status",
  "GI_Severity_Score",
  "GI_Severity_Ordered",
  
  "ILD_Status",
  
  "Pulmonary_Severity_Score",
  "Pulmonary_Severity_Ordered",
  
  "FVC_Percent_Predicted",
  "DLCO_Percent_Predicted",
  
  "PHT_Status",
  "PAP_mmHG_Numeric",
  "PAP_Severity_Score",
  "PAP_Severity_Ordered",
  
  "Heart_Status",
  "LVEF_Percent",
  "Heart_Severity_Score",
  "Heart_Severity_Ordered",
  
  "Myopathy_Status",
  "Myopathy_Severity_Score",
  "Myopathy_Severity_Ordered",
  
  "Renal_SRC_Status",
  "Renal_SRC_Severity_Score",
  "Renal_SRC_Severity_Ordered",
  
  "Joint_Contracture_Synovitis_Status",
  
  "Therapy_DMARDs_Clean",
  "Any_DMARD",
  
  "MMF_Therapy",
  "MTX_Therapy",
  "HCQ_Therapy",
  "AZA_Therapy",
  "IVIG_Therapy"
)


# ============================================================
# 6. CHECK FOR CONFLICTING VALUES WITHIN PATIENT
#
# Because every clinical value is repeated over thousands
# of cells, we want to make sure the values agree within
# each patient before collapsing.
# ============================================================

clinical_cells <- myeloid_obj@meta.data %>%
  
  dplyr::select(
    dplyr::all_of(
      clinical_variables
    )
  )


clinical_conflicts <- clinical_cells %>%
  dplyr::group_by(Patient_ID) %>%
  dplyr::summarise(
    dplyr::across(
      dplyr::everything(),
      ~ dplyr::n_distinct(.x[!is.na(.x)])
    ),
    .groups = "drop"
  ) %>%
  tidyr::pivot_longer(
    cols = -Patient_ID,
    names_to = "Variable",
    values_to = "n_unique_values"
  ) %>%
  dplyr::filter(
    n_unique_values > 1
  )

clinical_conflicts


cat(
  "\n\n========================================\n",
  "PATIENT METADATA CONFLICTS\n",
  "========================================\n"
)


if(
  nrow(
    clinical_conflicts
  ) == 0
) {
  
  cat(
    "No conflicting within-patient clinical values detected.\n"
  )
  
} else {
  
  print(
    clinical_conflicts,
    n = Inf
  )
}


# ============================================================
# 7. FUNCTION TO EXTRACT FIRST NON-MISSING VALUE
# ============================================================

first_nonmissing <- function(x) {
  
  keep <-
    !is.na(
      x
    )
  
  
  if(
    is.character(
      x
    )
  ) {
    
    keep <-
      keep &
      x != ""
  }
  
  
  if(
    !any(
      keep
    )
  ) {
    
    return(
      x[
        NA_integer_
      ][1]
    )
  }
  
  
  x[
    which(
      keep
    )[1]
  ]
}


# ============================================================
# 8. COLLAPSE TO ONE ROW PER PATIENT
# ============================================================

patient_metadata_clean <- clinical_cells %>%
  
  group_by(
    Patient_ID
  ) %>%
  
  summarise(
    
    across(
      everything(),
      first_nonmissing
    ),
    
    .groups = "drop"
  )


# ============================================================
# 9. VIEW PATIENT-LEVEL DATA
# ============================================================

patient_metadata_clean %>%
  
  arrange(
    Disease_Subtype,
    Patient_ID
  ) %>%
  
  print(
    n = Inf,
    width = Inf
  )


# ============================================================
# PATIENT-LEVEL SUMMARY OF CONTINUOUS VARIABLES
# ============================================================

patient_continuous_variables <- c(
  "Age_Numeric",
  "Skin_Score_Numeric",
  "Disease_Duration_Numeric",
  "FVC_Percent_Predicted",
  "DLCO_Percent_Predicted",
  "PAP_mmHG_Numeric",
  "LVEF_Percent"
)

patient_continuous_summary <- lapply(
  patient_continuous_variables,
  function(current_variable) {
    
    x <- patient_metadata_clean[[current_variable]]
    
    x_nonmissing <- x[!is.na(x)]
    
    data.frame(
      Variable = current_variable,
      
      N_Patients = length(x_nonmissing),
      
      Min = if(length(x_nonmissing) > 0) {
        min(x_nonmissing)
      } else {
        NA_real_
      },
      
      Median = if(length(x_nonmissing) > 0) {
        median(x_nonmissing)
      } else {
        NA_real_
      },
      
      Mean = if(length(x_nonmissing) > 0) {
        mean(x_nonmissing)
      } else {
        NA_real_
      },
      
      Max = if(length(x_nonmissing) > 0) {
        max(x_nonmissing)
      } else {
        NA_real_
      }
    )
  }
) %>%
  dplyr::bind_rows()

cat(
  "\n\n========================================\n",
  "PATIENT-LEVEL CONTINUOUS SUMMARY\n",
  "========================================\n"
)


print(
  patient_continuous_summary
)


# ============================================================
# 11. PATIENT-LEVEL CATEGORICAL SUMMARY
# ============================================================

patient_categorical_variables <- c(
  "Disease_Subtype",
  "Autoantibody_Cat",
  
  "Skin_Score_Category",
  "Disease_Duration_Category",
  
  "DU_Status",
  "GI_Status",
  "ILD_Status",
  "PHT_Status",
  "Heart_Status",
  "Myopathy_Status",
  "Renal_SRC_Status",
  "Joint_Contracture_Synovitis_Status",
  
  "Pulmonary_Severity_Ordered",
  
  "Any_DMARD"
)

for(current_variable in patient_categorical_variables) {
  
  cat(
    "\n\n========================================\n"
  )
  
  cat(
    current_variable,
    "\n"
  )
  
  cat(
    "========================================\n"
  )
  
  print(
    table(
      patient_metadata_clean[[current_variable]],
      useNA = "ifany"
    )
  )
}

# ============================================================
# 12. FOCUS ON dcSSc
#
# This will ultimately be merged with your patient-level
# IFN score.
# ============================================================

dcSSc_metadata <- patient_metadata_clean %>%
  
  filter(
    Disease_Subtype ==
      "dcSSc"
  )


cat(
  "\n\n========================================\n",
  "NUMBER OF dcSSc PATIENTS\n",
  "========================================\n"
)


print(
  nrow(
    dcSSc_metadata
  )
)


# ============================================================
# 13. SAVE CLEANED PATIENT METADATA
# ============================================================

write.csv(
  patient_metadata_clean,
  file =
    "/nfs/roberts/project/pi_mh2394/dan46/project/Article_Final_Analyses_October_2026/patient_metadata_clean_for_IFN_analysis.csv",
  row.names = FALSE
)


write.csv(
  dcSSc_metadata,
  file =
    "/nfs/roberts/project/pi_mh2394/dan46/project/Article_Final_Analyses_October_2026/dcSSc_patient_metadata_clean_for_IFN_analysis.csv",
  row.names = FALSE
)


# ============================================================
# 14. VARIABLES TO USE IN YOUR IFN PIPELINE
#
# Replace the old metadata mappings with these.
# ============================================================

mRSS_col <-
  "Skin_Score_Numeric"

disease_duration_col <-
  "Disease_Duration_Numeric"

ILD_col <-
  "ILD_Status"

pulmonary_severity_col <-
  "Pulmonary_Severity_Score"

FVC_col <-
  "FVC_Percent_Predicted"

DLCO_col <-
  "DLCO_Percent_Predicted"

PHT_col <-
  "PHT_Status"

PAP_col <-
  "PAP_mmHG_Numeric"

LVEF_col <-
  "LVEF_Percent"

autoantibody_col <-
  "Autoantibody_Cat"

DU_col <-
  "DU_Status"

GI_col <-
  "GI_Status"

DMARD_col <-
  "Any_DMARD"


# ============================================================
# END
# ============================================================





































































































# ============================================================
# IFN_patient_level_v4_no_cohort.R
#
# PRIMARY:
# Among dcSSc patients, is myeloid type I IFN activity
# associated with clinical features?
#
# SECONDARY:
# Same analysis among all SSc patients, adjusting for
# Disease_Subtype.
#
# NO cohort/site variable is assumed or derived from Patient_ID.
#
# Requires:
# myeloid_obj
# patient_metadata_clean
# TypeI_IFN_genes
# ============================================================

# ============================================================
# SETTINGS
# ============================================================

output_dir <- "/nfs/roberts/project/pi_mh2394/dan46/project/Article_Final_Analyses_October_2026/v5_final"

min_cells_primary <- 10
min_cells_patient_tissue <- 10
max_cells_per_stratum <- 300
min_patients_model <- 10
min_per_group <- 3
ctrl_q <- 0.95

n_perm_default <- 199
n_perm_gs <- 999

run_exploratory <- TRUE
run_sensitivity <- TRUE

set.seed(1)

dir.create(output_dir,showWarnings=FALSE,recursive=TRUE)


# ============================================================
# PACKAGES
# ============================================================

suppressPackageStartupMessages({
  library(Seurat)
  library(UCell)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(glmmTMB)
  library(edgeR)
  library(limma)
})


# ============================================================
# CHECK REQUIRED OBJECTS
# ============================================================

stopifnot(
  exists("myeloid_obj"),
  exists("patient_metadata_clean"),
  exists("TypeI_IFN_genes")
)


# ============================================================
# MYELOID CELL-TYPE LABELS
# ============================================================

if(!"Myeloid_CellType" %in% colnames(myeloid_obj@meta.data)){
  
  stopifnot(
    "Annots" %in% colnames(myeloid_obj@meta.data)
  )
  
  myeloid_obj$Myeloid_CellType <- dplyr::recode(
    as.character(myeloid_obj$Annots),
    "Mf"="Macrophage",
    "DC"="Dendritic Cell",
    "CD14+ Monocyte"="CD14+ Monocyte",
    "CD16+ Monocyte"="CD16+ Monocyte",
    .default=NA_character_
  )
  
  myeloid_obj <- subset(
    myeloid_obj,
    cells=rownames(myeloid_obj@meta.data)[
      !is.na(myeloid_obj$Myeloid_CellType)
    ]
  )
}

cat("\nMyeloid cell types:\n")

print(
  table(
    myeloid_obj$Myeloid_CellType,
    useNA="ifany"
  )
)


# ============================================================
# REQUIRED METADATA
# ============================================================

missing_cols <- setdiff(
  c(
    "Patient_ID",
    "Tissue",
    "Disease_Status",
    "Disease_Subtype"
  ),
  colnames(myeloid_obj@meta.data)
)

if(length(missing_cols)>0){
  
  stop(
    "Missing metadata columns: ",
    paste(missing_cols,collapse=", ")
  )
}


# ============================================================
# EXACT HALLMARK IFN-ALPHA GENE SET
# ============================================================

ifn_genes <- intersect(
  TypeI_IFN_genes,
  rownames(myeloid_obj)
)

cat(
  "\nIFN genes in Hallmark set:",
  length(TypeI_IFN_genes),
  "\nIFN genes present:",
  length(ifn_genes),
  "\n"
)

if(length(ifn_genes)<10){
  stop("Too few IFN genes present.")
}


# ============================================================
# UCell SCORE + COUNTS
# ============================================================

DefaultAssay(myeloid_obj) <- "RNA"

if(inherits(myeloid_obj[["RNA"]],"Assay5")){
  myeloid_obj <- JoinLayers(myeloid_obj)
}

myeloid_obj <- UCell::AddModuleScore_UCell(
  myeloid_obj,
  features=list(IFN=ifn_genes)
)

stopifnot(
  "IFN_UCell" %in% colnames(myeloid_obj@meta.data)
)

get_counts <- function(obj){
  
  tryCatch(
    GetAssayData(
      obj,
      assay="RNA",
      layer="counts"
    ),
    error=function(e){
      GetAssayData(
        obj,
        assay="RNA",
        slot="counts"
      )
    }
  )
}

counts_all <- get_counts(myeloid_obj)

meta <- myeloid_obj@meta.data

stopifnot(
  identical(
    colnames(counts_all),
    rownames(meta)
  )
)


# ============================================================
# CELL TABLE
# ============================================================

cell_tab <- tibble(
  cell=rownames(meta),
  Patient_ID=as.character(meta$Patient_ID),
  Disease_Status=as.character(meta$Disease_Status),
  Disease_Subtype=as.character(meta$Disease_Subtype),
  Tissue=as.character(meta$Tissue),
  CellType=as.character(meta$Myeloid_CellType),
  IFN_UCell=meta$IFN_UCell,
  L_all=as.numeric(
    Matrix::colSums(counts_all)
  ),
  S_ifn=as.numeric(
    Matrix::colSums(
      counts_all[
        ifn_genes,
        ,
        drop=FALSE
      ]
    )
  )
) %>%
  filter(
    L_all>0,
    !is.na(Patient_ID),
    !is.na(CellType),
    !is.na(Tissue)
  )


# ============================================================
# PATIENT TABLE + AUTOANTIBODY VARIABLES
# ============================================================

pat <- patient_metadata_clean %>%
  mutate(
    Patient_ID=as.character(Patient_ID),
    
    Scl70=factor(
      case_when(
        is.na(Autoantibody_Cat)~NA_character_,
        Autoantibody_Cat=="Scl-70"~"Scl-70",
        TRUE~"Other"
      ),
      levels=c("Other","Scl-70")
    ),
    
    RNAPIII=factor(
      case_when(
        is.na(Autoantibody_Cat)~NA_character_,
        Autoantibody_Cat=="RNAPIII"~"RNAPIII",
        TRUE~"Other"
      ),
      levels=c("Other","RNAPIII")
    ),
    
    ANA_Status=factor(
      case_when(
        is.na(Autoantibody_Cat)~NA_character_,
        Autoantibody_Cat=="ANA"~"ANA",
        TRUE~"Other"
      ),
      levels=c("Other","ANA")
    ),
    
    ACA_Status=factor(
      case_when(
        is.na(Autoantibody_Cat)~NA_character_,
        Autoantibody_Cat %in% c("ACA","ACA/Urnp")~"ACA",
        TRUE~"Other"
      ),
      levels=c("Other","ACA")
    )
  ) %>%
  filter(
    Patient_ID %in% cell_tab$Patient_ID
  )


# ============================================================
# POPULATIONS
# ============================================================

pop_pat <- list(
  
  dcSSc=pat %>%
    filter(
      Disease_Subtype=="dcSSc"
    ),
  
  SSc_all=pat %>%
    filter(
      Disease_Subtype %in% c(
        "dcSSc",
        "lcSSc"
      )
    )
)

pop_pat <- pop_pat[
  vapply(
    pop_pat,
    nrow,
    1L
  )>=min_patients_model
]

cat("\nPatients per population:\n")

print(
  vapply(
    pop_pat,
    nrow,
    1L
  )
)


# ============================================================
# AUTOANTIBODY / SRC DIAGNOSTICS
# ============================================================

cat("\ndcSSc autoantibody counts:\n")

print(
  pat %>%
    filter(
      Disease_Subtype=="dcSSc"
    ) %>%
    count(
      Autoantibody_Cat
    ),
  n=Inf
)

cat("\ndcSSc SRC by autoantibody:\n")

print(
  pat %>%
    filter(
      Disease_Subtype=="dcSSc"
    ) %>%
    count(
      Renal_SRC_Status,
      Autoantibody_Cat
    ),
  n=Inf
)


# ============================================================
# SSc CELLS
# ============================================================

ssc_cells <- cell_tab %>%
  filter(
    Disease_Subtype %in% c(
      "dcSSc",
      "lcSSc"
    )
  )


# ============================================================
# FIXED M2 CELL SUBSAMPLE
#
# Sampling is done once here so every clinical variable uses
# the same capped set of cells.
# ============================================================

set.seed(1)

ssc_cells_m2 <- ssc_cells %>%
  group_by(
    Patient_ID,
    Tissue,
    CellType
  ) %>%
  mutate(
    keep_m2=if(
      is.finite(max_cells_per_stratum) &&
      n()>max_cells_per_stratum
    ){
      row_number() %in% sample.int(
        n(),
        max_cells_per_stratum
      )
    } else {
      rep(TRUE,n())
    }
  ) %>%
  ungroup() %>%
  filter(
    keep_m2
  ) %>%
  select(
    -keep_m2
  )


# ============================================================
# M3 CONTROL IFN-HIGH THRESHOLDS
# ============================================================

ctrl_thr <- cell_tab %>%
  filter(
    Disease_Status=="Control"
  ) %>%
  group_by(
    Tissue,
    CellType
  ) %>%
  summarise(
    n_ctrl=n(),
    thr=as.numeric(
      quantile(
        IFN_UCell,
        ctrl_q,
        na.rm=TRUE
      )
    ),
    .groups="drop"
  ) %>%
  filter(
    n_ctrl>=50
  )

cat("\nControl IFN-high thresholds:\n")

print(
  ctrl_thr,
  n=Inf
)

cell_tab <- cell_tab %>%
  left_join(
    ctrl_thr %>%
      select(
        Tissue,
        CellType,
        thr
      ),
    by=c(
      "Tissue",
      "CellType"
    )
  ) %>%
  mutate(
    is_high=IFN_UCell>thr
  )

ssc_cells <- ssc_cells %>%
  left_join(
    cell_tab %>%
      select(
        cell,
        thr,
        is_high
      ),
    by="cell"
  )


# ============================================================
# CLINICAL VARIABLES
# ============================================================

primary_vars <- c(
  "Disease_Duration_Numeric",
  "Skin_Score_Numeric",
  "Scl70",
  "ILD_Status",
  "FVC_Percent_Predicted",
  "DLCO_Percent_Predicted"
)

exploratory_vars <- c(
  "RNAPIII",
  "ANA_Status",
  "ACA_Status",
  "HCQ_Therapy",
  "MMF_Therapy",
  "DU_Severity_Score",
  "DU_Status",
  "Age_Numeric",
  "Any_DMARD",
  "GI_Status",
  "PHT_Status",
  "PAP_mmHG_Numeric",
  "LVEF_Percent",
  "Pulmonary_Severity_Score",
  "Heart_Status",
  "Myopathy_Status",
  "Renal_SRC_Status"
)


# ============================================================
# BASE COVARIATES
#
# dcSSc: none
# all SSc: Disease_Subtype only
# ============================================================

base_covs <- function(pop){
  
  if(pop=="SSc_all"){
    return("Disease_Subtype")
  }
  
  character(0)
}


# ============================================================
# ADJUSTMENT DEFINITIONS
# ============================================================

adj_defs <- function(pop,var){
  
  b <- base_covs(pop)
  
  therapy_covs <- setdiff(
    c(
      "HCQ_Therapy",
      "MMF_Therapy"
    ),
    var
  )
  
  list(
    base=list(
      covs=b,
      require=character(0)
    ),
    
    base_therapycases=list(
      covs=b,
      require=therapy_covs
    ),
    
    adj_HCQ_MMF=list(
      covs=c(
        b,
        therapy_covs
      ),
      require=therapy_covs
    )
  )
}


# ============================================================
# PREP CLINICAL VARIABLE
# ============================================================

prep_clin <- function(x){
  
  if(is.numeric(x)){
    
    if(length(unique(x))<3){
      return(NULL)
    }
    
    r <- rank(x)
    
    return(
      as.numeric(
        (r-mean(r))/sd(r)
      )
    )
  }
  
  f <- droplevels(
    factor(x)
  )
  
  if(
    nlevels(f)!=2 ||
    min(table(f))<min_per_group
  ){
    return(NULL)
  }
  
  f
}


# ============================================================
# SELECT PATIENTS
# ============================================================

select_patients <- function(
    pop,
    ids_with_cells,
    var,
    adj
){
  
  pp <- pop_pat[[pop]]
  
  need <- unique(
    c(
      var,
      adj$covs,
      adj$require
    )
  )
  
  if(!all(need %in% colnames(pp))){
    
    return(
      list(
        skip=paste(
          "missing column:",
          paste(
            setdiff(
              need,
              colnames(pp)
            ),
            collapse=","
          )
        )
      )
    )
  }
  
  pp <- pp[
    pp$Patient_ID %in% ids_with_cells,
    ,
    drop=FALSE
  ]
  
  if(length(need)>0){
    
    pp <- pp[
      stats::complete.cases(
        as.data.frame(pp)[
          ,
          need,
          drop=FALSE
        ]
      ),
      ,
      drop=FALSE
    ]
  }
  
  if(nrow(pp)<min_patients_model){
    
    return(
      list(
        skip="too few patients"
      )
    )
  }
  
  clin <- prep_clin(
    pp[[var]]
  )
  
  if(is.null(clin)){
    
    return(
      list(
        skip="variable constant or too few per group"
      )
    )
  }
  
  pp$clin <- clin
  
  covs <- adj$covs
  
  if(length(covs)>0){
    
    for(cv in covs){
      
      pp[[cv]] <- droplevels(
        factor(
          pp[[cv]]
        )
      )
    }
    
    covs <- covs[
      vapply(
        covs,
        function(cv){
          nlevels(pp[[cv]])>1
        },
        logical(1)
      )
    ]
  }
  
  mm <- model.matrix(
    reformulate(
      c(
        covs,
        "clin"
      )
    ),
    data=pp
  )
  
  if(qr(mm)$rank<ncol(mm)){
    
    return(
      list(
        skip="collinear design"
      )
    )
  }
  
  if(nrow(pp)-ncol(mm)<4){
    
    return(
      list(
        skip="too few residual df"
      )
    )
  }
  
  list(
    pp=pp,
    covs=covs
  )
}


# ============================================================
# SAFE MODEL WRAPPER
# ============================================================

safe <- function(expr){
  
  warns <- character()
  
  val <- withCallingHandlers(
    tryCatch(
      expr,
      error=function(e){
        structure(
          list(
            msg=conditionMessage(e)
          ),
          class="fit_error"
        )
      }
    ),
    warning=function(w){
      warns <<- c(
        warns,
        conditionMessage(w)
      )
      invokeRestart("muffleWarning")
    }
  )
  
  list(
    val=val,
    warns=unique(warns)
  )
}


# ============================================================
# RESULT ROW
# ============================================================

empty_row <- function(
    pop,
    model,
    unit,
    var,
    adj_name
){
  
  tibble(
    Population=pop,
    Model=model,
    Unit=unit,
    Variable=var,
    Adjustment=adj_name,
    N_patients=NA_integer_,
    N_cells=NA_integer_,
    Effect=NA_real_,
    CI_low=NA_real_,
    CI_high=NA_real_,
    Effect_scale=NA_character_,
    P=NA_real_,
    P_camera=NA_real_,
    P_fry=NA_real_,
    Direction=NA_character_,
    Note=NA_character_
  )
}


effect_scale <- function(
    clin,
    what
){
  
  if(is.numeric(clin)){
    
    paste(
      what,
      "per +1 SD of rank"
    )
    
  } else {
    
    paste0(
      what,
      ": ",
      levels(clin)[2],
      " vs ",
      levels(clin)[1]
    )
  }
}


# ============================================================
# M2 PREPARATION
# ============================================================

prep_m2 <- function(
    pop,
    tissue,
    var,
    adj
){
  
  ct <- ssc_cells_m2 %>%
    filter(
      Tissue==tissue
    )
  
  ids <- ct %>%
    count(
      Patient_ID
    ) %>%
    filter(
      n>=min_cells_patient_tissue
    ) %>%
    pull(
      Patient_ID
    )
  
  sel <- select_patients(
    pop,
    ids,
    var,
    adj
  )
  
  if(!is.null(sel$skip)){
    return(sel)
  }
  
  pp <- sel$pp
  covs <- sel$covs
  
  cc <- ct %>%
    filter(
      Patient_ID %in% pp$Patient_ID
    ) %>%
    select(
      -any_of(
        c(
          covs,
          "clin"
        )
      )
    ) %>%
    left_join(
      pp %>%
        select(
          Patient_ID,
          clin,
          all_of(covs)
        ),
      by="Patient_ID"
    )
  
  fx <- c(
    if(n_distinct(cc$CellType)>1){
      "CellType"
    },
    covs
  )
  
  make_rhs <- function(extra=NULL){
    
    terms <- c(
      fx,
      extra
    )
    
    if(length(terms)==0){
      "1"
    } else {
      paste(
        terms,
        collapse=" + "
      )
    }
  }
  
  list(
    pp=pp,
    cc=cc,
    covs=covs,
    
    f_full=as.formula(
      paste0(
        "S_ifn ~ ",
        make_rhs("clin"),
        " + offset(log(L_all)) + (1 | Patient_ID)"
      )
    ),
    
    f_null=as.formula(
      paste0(
        "S_ifn ~ ",
        make_rhs(),
        " + offset(log(L_all)) + (1 | Patient_ID)"
      )
    )
  )
}


# ============================================================
# M2: NB MIXED MODEL
# ============================================================

run_m2 <- function(
    pop,
    tissue,
    var,
    adj_name,
    adj
){
  
  row <- empty_row(
    pop,
    "M2_NB_GLMM_magnitude",
    tissue,
    var,
    adj_name
  )
  
  pm <- prep_m2(
    pop,
    tissue,
    var,
    adj
  )
  
  if(!is.null(pm$skip)){
    
    row$Note <- paste(
      "skipped:",
      pm$skip
    )
    
    return(row)
  }
  
  row$N_patients <- nrow(pm$pp)
  row$N_cells <- nrow(pm$cc)
  
  ff <- safe(
    glmmTMB(
      pm$f_full,
      data=pm$cc,
      family=nbinom2
    )
  )
  
  fn <- safe(
    glmmTMB(
      pm$f_null,
      data=pm$cc,
      family=nbinom2
    )
  )
  
  if(
    inherits(ff$val,"fit_error") ||
    inherits(fn$val,"fit_error")
  ){
    
    row$Note <- paste(
      "fit error:",
      if(inherits(ff$val,"fit_error")){
        ff$val$msg
      } else {
        fn$val$msg
      }
    )
    
    return(row)
  }
  
  lr <- anova(
    fn$val,
    ff$val
  )
  
  cf <- summary(
    ff$val
  )$coefficients$cond
  
  r <- grep(
    "^clin",
    rownames(cf)
  )
  
  if(length(r)!=1){
    
    row$Note <- "could not identify clinical coefficient"
    
    return(row)
  }
  
  est <- cf[r,"Estimate"]
  se <- cf[r,"Std. Error"]
  
  row$Effect <- exp(est)
  row$CI_low <- exp(est-1.96*se)
  row$CI_high <- exp(est+1.96*se)
  
  row$Effect_scale <- effect_scale(
    pm$pp$clin,
    "rate ratio of IFN-gene UMI share"
  )
  
  row$P <- lr[2,"Pr(>Chisq)"]
  
  warnings_all <- unique(
    c(
      ff$warns,
      fn$warns
    )
  )
  
  notes <- c(
    if(!isTRUE(ff$val$sdr$pdHess)){
      "non-PD Hessian"
    },
    if(length(warnings_all)>0){
      paste(
        "warnings:",
        paste(
          warnings_all,
          collapse=" | "
        )
      )
    }
  )
  
  if(length(notes)>0){
    row$Note <- paste(
      notes,
      collapse="; "
    )
  }
  
  row
}


# ============================================================
# M2 PERMUTATION CHECK
#
# dcSSc:
# clinical labels permuted across dcSSc patients.
#
# SSc_all:
# labels permuted within Disease_Subtype.
#
# This is slow. Run only for individual M2 findings that
# actually matter.
# ============================================================

perm_check_m2 <- function(
    pop,
    tissue,
    var,
    adj_name="base",
    B=n_perm_default,
    seed=1,
    progress_every=25
){
  
  set.seed(seed)
  
  adj <- adj_defs(
    pop,
    var
  )[[adj_name]]
  
  pm <- prep_m2(
    pop,
    tissue,
    var,
    adj
  )
  
  if(!is.null(pm$skip)){
    stop(pm$skip)
  }
  
  cat("\nFitting observed models...\n")
  
  fn <- glmmTMB(
    pm$f_null,
    data=pm$cc,
    family=nbinom2
  )
  
  ff <- glmmTMB(
    pm$f_full,
    data=pm$cc,
    family=nbinom2
  )
  
  obs <- 2*(
    as.numeric(logLik(ff))-
      as.numeric(logLik(fn))
  )
  
  cat(
    "Observed LRT statistic:",
    obs,
    "\n"
  )
  
  pp <- pm$pp
  
  if(length(pm$covs)==0){
    
    permutation_group <- factor(
      rep(
        "All",
        nrow(pp)
      )
    )
    
  } else {
    
    permutation_group <- interaction(
      pp[pm$covs],
      drop=TRUE
    )
  }
  
  cat(
    "Starting",
    B,
    "permutations...\n"
  )
  
  stat <- vapply(
    seq_len(B),
    function(b){
      
      if(
        b==1 ||
        b%%progress_every==0
      ){
        
        cat(
          "Permutation",
          b,
          "of",
          B,
          "\n"
        )
        
        flush.console()
      }
      
      perm_index <- ave(
        seq_len(nrow(pp)),
        permutation_group,
        FUN=function(i){
          sample(
            i,
            length(i),
            replace=FALSE
          )
        }
      )
      
      clin_permuted <- pp$clin[
        perm_index
      ]
      
      cc_b <- pm$cc
      
      cc_b$clin <- clin_permuted[
        match(
          cc_b$Patient_ID,
          pp$Patient_ID
        )
      ]
      
      fb <- tryCatch(
        suppressWarnings(
          glmmTMB(
            pm$f_full,
            data=cc_b,
            family=nbinom2
          )
        ),
        error=function(e){
          NULL
        }
      )
      
      if(is.null(fb)){
        
        NA_real_
        
      } else {
        
        2*(
          as.numeric(logLik(fb))-
            as.numeric(logLik(fn))
        )
      }
    },
    numeric(1)
  )
  
  p_perm <- (
    1+
      sum(
        stat>=obs,
        na.rm=TRUE
      )
  )/(
    1+
      sum(
        !is.na(stat)
      )
  )
  
  cat("\nPermutation analysis complete.\n")
  
  cat(
    "Successful permutations:",
    sum(!is.na(stat)),
    "of",
    B,
    "\n"
  )
  
  cat(
    "Asymptotic P:",
    pchisq(
      obs,
      1,
      lower.tail=FALSE
    ),
    "\n"
  )
  
  cat(
    "Permutation P:",
    p_perm,
    "\n"
  )
  
  list(
    LRT_chisq=obs,
    p_LRT_asymptotic=pchisq(
      obs,
      1,
      lower.tail=FALSE
    ),
    p_perm=p_perm,
    n_perm_ok=sum(
      !is.na(stat)
    ),
    perm_stat=stat
  )
}


# ============================================================
# M3: IFN-HIGH CELL PRESENCE
# ============================================================

run_m3 <- function(
    pop,
    tissue,
    var,
    adj_name,
    adj
){
  
  row <- empty_row(
    pop,
    "M3_BetaBin_GLMM_presence",
    tissue,
    var,
    adj_name
  )
  
  agg_all <- ssc_cells %>%
    filter(
      Tissue==tissue,
      !is.na(is_high)
    ) %>%
    group_by(
      Patient_ID,
      CellType
    ) %>%
    summarise(
      n=n(),
      k=sum(is_high),
      logL=mean(log(L_all)),
      .groups="drop"
    ) %>%
    filter(
      n>=min_cells_primary
    )
  
  sel <- select_patients(
    pop,
    unique(agg_all$Patient_ID),
    var,
    adj
  )
  
  if(!is.null(sel$skip)){
    
    row$Note <- paste(
      "skipped:",
      sel$skip
    )
    
    return(row)
  }
  
  pp <- sel$pp
  covs <- sel$covs
  
  agg <- agg_all %>%
    filter(
      Patient_ID %in% pp$Patient_ID
    ) %>%
    left_join(
      pp %>%
        select(
          Patient_ID,
          clin,
          all_of(covs)
        ),
      by="Patient_ID"
    )
  
  row$N_patients <- nrow(pp)
  row$N_cells <- sum(agg$n)
  
  if(
    sum(agg$k)<5 ||
    sum(agg$n-agg$k)<5
  ){
    
    row$Note <- "skipped: insufficient IFN-high variation"
    
    return(row)
  }
  
  agg$logL <- agg$logL-mean(agg$logL)
  
  frac_note <- paste0(
    "overall IFN-high fraction ",
    round(
      sum(agg$k)/sum(agg$n),
      3
    )
  )
  
  fx <- c(
    if(n_distinct(agg$CellType)>1){
      "CellType"
    },
    "logL",
    covs
  )
  
  make_rhs <- function(extra=NULL){
    
    terms <- c(
      fx,
      extra
    )
    
    if(length(terms)==0){
      "1"
    } else {
      paste(
        terms,
        collapse=" + "
      )
    }
  }
  
  f_full <- as.formula(
    paste0(
      "cbind(k,n-k) ~ ",
      make_rhs("clin"),
      " + (1 | Patient_ID)"
    )
  )
  
  f_null <- as.formula(
    paste0(
      "cbind(k,n-k) ~ ",
      make_rhs(),
      " + (1 | Patient_ID)"
    )
  )
  
  fit_pair <- function(fam){
    
    list(
      full=safe(
        glmmTMB(
          f_full,
          data=agg,
          family=fam
        )
      ),
      null=safe(
        glmmTMB(
          f_null,
          data=agg,
          family=fam
        )
      )
    )
  }
  
  good <- function(fp){
    
    !inherits(fp$full$val,"fit_error") &&
      !inherits(fp$null$val,"fit_error") &&
      isTRUE(fp$full$val$sdr$pdHess)
  }
  
  fp <- fit_pair(
    betabinomial()
  )
  
  fam_used <- "betabinomial"
  
  if(!good(fp)){
    
    fp <- fit_pair(
      binomial()
    )
    
    fam_used <- "binomial fallback"
  }
  
  if(
    inherits(fp$full$val,"fit_error") ||
    inherits(fp$null$val,"fit_error")
  ){
    
    row$Note <- "fit error"
    
    return(row)
  }
  
  lr <- anova(
    fp$null$val,
    fp$full$val
  )
  
  cf <- summary(
    fp$full$val
  )$coefficients$cond
  
  r <- grep(
    "^clin",
    rownames(cf)
  )
  
  if(length(r)!=1){
    
    row$Note <- "could not identify clinical coefficient"
    
    return(row)
  }
  
  est <- cf[r,"Estimate"]
  se <- cf[r,"Std. Error"]
  
  row$Effect <- exp(est)
  row$CI_low <- exp(est-1.96*se)
  row$CI_high <- exp(est+1.96*se)
  
  row$Effect_scale <- effect_scale(
    pp$clin,
    "odds ratio of an IFN-high cell"
  )
  
  row$P <- lr[2,"Pr(>Chisq)"]
  
  warnings_all <- unique(
    c(
      fp$full$warns,
      fp$null$warns
    )
  )
  
  row$Note <- paste(
    c(
      fam_used,
      frac_note,
      if(!isTRUE(fp$full$val$sdr$pdHess)){
        "non-PD Hessian"
      },
      if(length(warnings_all)>0){
        paste(
          "warnings:",
          paste(
            warnings_all,
            collapse=" | "
          )
        )
      }
    ),
    collapse="; "
  )
  
  row
}


# ============================================================
# M1 PSEUDOBULK
# ============================================================

pb_cache <- list()

get_pb <- function(
    tissue,
    ct
){
  
  key <- paste(
    tissue,
    ct,
    sep="|"
  )
  
  if(is.null(pb_cache[[key]])){
    
    cc <- ssc_cells %>%
      filter(
        Tissue==tissue,
        CellType==ct
      )
    
    if(nrow(cc)==0){
      
      pb_cache[[key]] <<- list(
        counts=NULL,
        n=integer(0)
      )
      
      return(
        pb_cache[[key]]
      )
    }
    
    g <- factor(
      cc$Patient_ID
    )
    
    dm <- Matrix::sparse.model.matrix(
      ~0+g
    )
    
    colnames(dm) <- levels(g)
    
    pb <- counts_all[
      ,
      cc$cell,
      drop=FALSE
    ] %*% dm
    
    tb <- table(g)
    
    pb_cache[[key]] <<- list(
      counts=as.matrix(pb),
      n=setNames(
        as.integer(tb),
        names(tb)
      )
    )
  }
  
  pb_cache[[key]]
}


run_m1 <- function(
    pop,
    tissue,
    ct,
    var,
    adj_name,
    adj
){
  
  row <- empty_row(
    pop,
    "M1_pseudobulk_magnitude",
    paste(
      tissue,
      ct,
      sep=" | "
    ),
    var,
    adj_name
  )
  
  pbo <- get_pb(
    tissue,
    ct
  )
  
  if(
    is.null(pbo$counts) ||
    length(pbo$n)==0
  ){
    
    row$Note <- "skipped: no cells"
    
    return(row)
  }
  
  sel <- select_patients(
    pop,
    names(pbo$n)[
      pbo$n>=min_cells_primary
    ],
    var,
    adj
  )
  
  if(!is.null(sel$skip)){
    
    row$Note <- paste(
      "skipped:",
      sel$skip
    )
    
    return(row)
  }
  
  pp <- sel$pp
  covs <- sel$covs
  
  row$N_patients <- nrow(pp)
  
  row$N_cells <- sum(
    pbo$n[
      pp$Patient_ID
    ]
  )
  
  design <- model.matrix(
    reformulate(
      c(
        covs,
        "clin"
      )
    ),
    data=pp
  )
  
  cn <- ncol(design)
  
  out <- safe({
    
    y <- DGEList(
      counts=pbo$counts[
        ,
        pp$Patient_ID,
        drop=FALSE
      ]
    )
    
    y <- y[
      filterByExpr(
        y,
        design=design
      ),
      ,
      keep.lib.sizes=FALSE
    ]
    
    y <- calcNormFactors(y)
    
    v <- voom(
      y,
      design
    )
    
    idx <- which(
      rownames(v) %in% ifn_genes
    )
    
    if(length(idx)<10){
      
      stop(
        paste(
          "only",
          length(idx),
          "IFN genes pass expression filter"
        )
      )
    }
    
    fit <- lmFit(
      v,
      design
    )
    
    cam <- camera(
      v,
      index=list(IFN=idx),
      design=design,
      contrast=cn,
      inter.gene.cor=NA
    )
    
    fr <- fry(
      v,
      index=list(IFN=idx),
      design=design,
      contrast=cn
    )
    
    E_i <- v$E[
      idx,
      ,
      drop=FALSE
    ]
    
    W_i <- v$weights[
      idx,
      ,
      drop=FALSE
    ]
    
    mean_t <- function(dm){
      
      fit_i <- lmFit(
        E_i,
        dm,
        weights=W_i
      )
      
      mean(
        fit_i$coefficients[,cn]/
          (
            fit_i$stdev.unscaled[,cn]*
              fit_i$sigma
          )
      )
    }
    
    obs <- mean_t(
      design
    )
    
    grp <- if(length(covs)>0){
      
      interaction(
        pp[covs],
        drop=TRUE
      )
      
    } else {
      
      factor(
        rep(
          1,
          nrow(pp)
        )
      )
    }
    
    stat_b <- vapply(
      seq_len(n_perm_gs),
      function(b){
        
        d2 <- design
        
        d2[,cn] <- ave(
          design[,cn],
          grp,
          FUN=function(z){
            sample(
              z,
              length(z),
              replace=FALSE
            )
          }
        )
        
        mean_t(d2)
      },
      numeric(1)
    )
    
    list(
      cam=cam,
      fr=fr,
      est=mean(
        fit$coefficients[
          idx,
          cn
        ]
      ),
      n_ifn=length(idx),
      obs=obs,
      p_perm=(
        1+
          sum(
            abs(stat_b)>=abs(obs)
          )
      )/(
        n_perm_gs+1
      )
    )
  })
  
  if(inherits(out$val,"fit_error")){
    
    row$Note <- paste(
      "fit error:",
      out$val$msg
    )
    
    return(row)
  }
  
  o <- out$val
  
  row$Effect <- o$est
  
  row$Effect_scale <- effect_scale(
    pp$clin,
    "mean IFN-gene coefficient (log2 CPM)"
  )
  
  row$P <- o$p_perm
  row$P_camera <- o$cam$PValue
  row$P_fry <- o$fr$PValue
  
  row$Direction <- if(
    o$obs>=0
  ){
    "Up"
  } else {
    "Down"
  }
  
  row$Note <- paste0(
    "P = patient-label permutation of mean IFN-gene t; ",
    n_perm_gs,
    " permutations; ",
    o$n_ifn,
    " IFN genes tested"
  )
  
  row
}


# ============================================================
# RUN ANALYSIS
# ============================================================

tissues <- sort(
  unique(
    ssc_cells$Tissue
  )
)

strata <- ssc_cells %>%
  distinct(
    Tissue,
    CellType
  ) %>%
  arrange(
    Tissue,
    CellType
  )

var_tab <- bind_rows(
  tibble(
    Variable=primary_vars,
    VarSet="primary"
  ),
  if(run_exploratory){
    tibble(
      Variable=exploratory_vars,
      VarSet="exploratory"
    )
  }
)

res_list <- list()

for(pop in names(pop_pat)){
  
  for(i in seq_len(nrow(var_tab))){
    
    var <- var_tab$Variable[i]
    vs <- var_tab$VarSet[i]
    
    adjs <- adj_defs(
      pop,
      var
    )
    
    if(
      !(vs=="primary" && run_sensitivity)
    ){
      adjs <- adjs["base"]
    }
    
    for(an in names(adjs)){
      
      message(
        sprintf(
          "[%s] %s | %s",
          pop,
          var,
          an
        )
      )
      
      for(tis in tissues){
        
        res_list[[length(res_list)+1]] <- run_m2(
          pop,
          tis,
          var,
          an,
          adjs[[an]]
        ) %>%
          mutate(
            VarSet=vs
          )
        
        res_list[[length(res_list)+1]] <- run_m3(
          pop,
          tis,
          var,
          an,
          adjs[[an]]
        ) %>%
          mutate(
            VarSet=vs
          )
      }
      
      # M1 only needs the base model.
      # This avoids repeating expensive M1 permutations for
      # therapy-sensitivity models that are not used.
      
      if(an=="base"){
        
        for(s in seq_len(nrow(strata))){
          
          res_list[[length(res_list)+1]] <- run_m1(
            pop,
            strata$Tissue[s],
            strata$CellType[s],
            var,
            an,
            adjs[[an]]
          ) %>%
            mutate(
              VarSet=vs
            )
        }
      }
    }
  }
}

results <- bind_rows(
  res_list
)


# ============================================================
# BH CORRECTION FOR PREDECLARED PRIMARY FAMILIES
# ============================================================

is_prim <- (
  results$VarSet=="primary" &
    results$Adjustment=="base"
)

results$P_BH_primary <- NA_real_

fam_key <- paste(
  results$Population,
  results$Model
)

for(k in unique(fam_key[is_prim])){
  
  ii <- (
    is_prim &
      fam_key==k
  )
  
  results$P_BH_primary[ii] <- p.adjust(
    results$P[ii],
    method="BH"
  )
}

results <- results %>%
  arrange(
    desc(VarSet=="primary"),
    Population,
    Model,
    P
  )


# ============================================================
# SAVE ALL RESULTS
# ============================================================

write.csv(
  results,
  file.path(
    output_dir,
    "IFN_clinical_associations_v5_final.csv"
  ),
  row.names=FALSE
)


# ============================================================
# PRINT PRIMARY RESULTS
# ============================================================

cat(
  "\n===== PRIMARY RESULTS =====\n"
)

primary_results <- results %>%
  filter(
    VarSet=="primary",
    Adjustment=="base"
  ) %>%
  select(
    Population,
    Model,
    Unit,
    Variable,
    N_patients,
    Effect,
    CI_low,
    CI_high,
    P,
    P_camera,
    P_fry,
    P_BH_primary,
    Direction,
    Note
  )

print(
  primary_results,
  n=Inf,
  width=Inf
)

write.csv(
  primary_results,
  file.path(
    output_dir,
    "IFN_primary_results_v5_final.csv"
  ),
  row.names=FALSE
)


# ============================================================
# THERAPY SENSITIVITY
# ============================================================

cat(
  "\n===== THERAPY SENSITIVITY =====\n"
)

sens <- results %>%
  filter(
    VarSet=="primary",
    grepl(
      "^M[23]_",
      Model
    )
  ) %>%
  select(
    Population,
    Model,
    Unit,
    Variable,
    Adjustment,
    N_patients,
    Effect,
    P
  ) %>%
  pivot_wider(
    names_from=Adjustment,
    values_from=c(
      N_patients,
      Effect,
      P
    )
  )

print(
  sens,
  n=Inf,
  width=Inf
)

write.csv(
  sens,
  file.path(
    output_dir,
    "IFN_clinical_therapy_sensitivity_v5_final.csv"
  ),
  row.names=FALSE
)


# ============================================================
# EXPLORATORY RESULTS
# ============================================================

if(run_exploratory){
  
  cat(
    "\n===== EXPLORATORY RESULTS =====\n"
  )
  
  exploratory_results <- results %>%
    filter(
      VarSet=="exploratory",
      Adjustment=="base"
    ) %>%
    arrange(
      Population,
      P
    )
  
  print(
    exploratory_results %>%
      select(
        Population,
        Model,
        Unit,
        Variable,
        N_patients,
        Effect,
        CI_low,
        CI_high,
        P,
        Direction,
        Note
      ),
    n=Inf,
    width=Inf
  )
  
  write.csv(
    exploratory_results,
    file.path(
      output_dir,
      "IFN_exploratory_results_v5_final.csv"
    ),
    row.names=FALSE
  )
}


# ============================================================
# AUTOANTIBODY RESULTS ONLY
# ============================================================

antibody_results <- results %>%
  filter(
    Adjustment=="base",
    Variable %in% c(
      "Scl70",
      "RNAPIII",
      "ANA_Status",
      "ACA_Status"
    )
  ) %>%
  arrange(
    Population,
    Variable,
    Model,
    P
  )

cat(
  "\n===== AUTOANTIBODY RESULTS =====\n"
)

print(
  antibody_results %>%
    select(
      Population,
      Model,
      Unit,
      Variable,
      N_patients,
      Effect,
      CI_low,
      CI_high,
      P,
      P_BH_primary,
      Direction,
      Note
    ),
  n=Inf,
  width=Inf
)

write.csv(
  antibody_results,
  file.path(
    output_dir,
    "IFN_autoantibody_results_v5_final.csv"
  ),
  row.names=FALSE
)


# ============================================================
# SRC RESULTS ONLY
# ============================================================

src_results <- results %>%
  filter(
    Adjustment=="base",
    Variable=="Renal_SRC_Status"
  ) %>%
  arrange(
    Population,
    Model,
    P
  )

cat(
  "\n===== SRC RESULTS =====\n"
)

print(
  src_results %>%
    select(
      Population,
      Model,
      Unit,
      N_patients,
      Effect,
      CI_low,
      CI_high,
      P,
      Direction,
      Note
    ),
  n=Inf,
  width=Inf
)

write.csv(
  src_results,
  file.path(
    output_dir,
    "IFN_SRC_results_v5_final.csv"
  ),
  row.names=FALSE
)


# ============================================================
# SESSION INFO
# ============================================================

writeLines(
  capture.output(
    sessionInfo()
  ),
  file.path(
    output_dir,
    "sessionInfo_v5.txt"
  )
)

cat(
  "\nAnalysis complete.\n",
  "Results saved to:\n",
  output_dir,
  "\n"
)
