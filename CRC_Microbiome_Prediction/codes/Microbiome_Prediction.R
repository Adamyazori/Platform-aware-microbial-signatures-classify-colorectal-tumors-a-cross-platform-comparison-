# CRC microbiome prediction: 16S
# Run from the repository root.

# 16S / AMP MICROBIOME PREDICTION ANALYSIS
# Install packages if needed
packages <- c(
  "data.table",
  "readxl",
  "dplyr",
  "pROC",
  "caret",
  "glmnet"
)

new_packages <- packages[!(packages %in% installed.packages()[, "Package"])]

if(length(new_packages) > 0){
  install.packages(new_packages)
}

library(data.table)
library(readxl)
library(dplyr)
library(pROC)
library(caret)

# File location
folder <- Sys.getenv("MICROBIOME_DATA_DIR", unset = "data")

metadata_file <- file.path(
  folder,
  "metadata_from_amp_complete_ps.xlsx"
)

taxonomy_file <- file.path(
  folder,
  "tax_table_from_amp_complete_ps.xlsx"
)

abundance_file <- file.path(
  folder,
  "otu_relative_abundance_from_amp_complete_ps.csv"
)

# STEP 1: IMPORT DATA
metadata <- read_excel(metadata_file)

taxonomy <- read_excel(taxonomy_file)

cat("Reading large abundance CSV...\n")

abundance <- fread(
  abundance_file,
  data.table = FALSE,
  check.names = FALSE,
  showProgress = TRUE
)

cat("\nIMPORT COMPLETE\n")

cat("\nMetadata dimensions:\n")
print(dim(metadata))

cat("\nTaxonomy dimensions:\n")
print(dim(taxonomy))

cat("\nAbundance dimensions:\n")
print(dim(abundance))

cat("\nMetadata variable names:\n")
print(names(metadata))

cat("\nTaxonomy variable names:\n")
print(names(taxonomy))

cat("\nFirst 10 abundance column names:\n")
print(names(abundance)[1:min(10, ncol(abundance))])

cat("\nFirst 5 rows / first 8 columns of abundance:\n")
print(abundance[1:5, 1:min(8, ncol(abundance))])

# STEP 2: CHECK AND ALIGN AMP DATA
# 2A. Rename ID columns
names(abundance)[1] <- "ASV_ID"
names(taxonomy)[1]  <- "ASV_ID"

# 2B. Basic checks
cat("\n===== BASIC DIMENSIONS =====\n")

cat("Metadata samples:", nrow(metadata), "\n")
cat("Taxonomy ASVs:", nrow(taxonomy), "\n")
cat("Abundance ASVs:", nrow(abundance), "\n")
cat("Abundance sample columns:", ncol(abundance) - 1, "\n")

# 2C. Check ASV IDs
cat("\n===== FIRST 10 ASV IDs =====\n")

cat("\nAbundance:\n")
print(head(abundance$ASV_ID, 10))

cat("\nTaxonomy:\n")
print(head(taxonomy$ASV_ID, 10))

# 2D. Check ASV matching
asv_in_taxonomy <- abundance$ASV_ID %in% taxonomy$ASV_ID
asv_in_abundance <- taxonomy$ASV_ID %in% abundance$ASV_ID

cat("\n===== ASV MATCHING =====\n")

cat(
  "Abundance ASVs found in taxonomy:",
  sum(asv_in_taxonomy),
  "of",
  nrow(abundance),
  "\n"
)

cat(
  "Taxonomy ASVs found in abundance:",
  sum(asv_in_abundance),
  "of",
  nrow(taxonomy),
  "\n"
)

cat(
  "Unmatched abundance ASVs:",
  sum(!asv_in_taxonomy),
  "\n"
)

cat(
  "Unmatched taxonomy ASVs:",
  sum(!asv_in_abundance),
  "\n"
)

# 2E. Check sample matching
abundance_samples <- names(abundance)[-1]

sample_in_metadata <- abundance_samples %in% metadata$Run
metadata_in_abundance <- metadata$Run %in% abundance_samples

cat("\n===== SAMPLE MATCHING =====\n")

cat(
  "Abundance samples found in metadata:",
  sum(sample_in_metadata),
  "of",
  length(abundance_samples),
  "\n"
)

cat(
  "Metadata samples found in abundance:",
  sum(metadata_in_abundance),
  "of",
  nrow(metadata),
  "\n"
)

cat(
  "Unmatched abundance samples:",
  sum(!sample_in_metadata),
  "\n"
)

cat(
  "Unmatched metadata samples:",
  sum(!metadata_in_abundance),
  "\n"
)

# 2F. Check metadata outcome variables
cat("\n===== CONDITION =====\n")
print(table(metadata$Condition, useNA = "ifany"))

cat("\n===== TISSUE TYPE =====\n")
print(table(metadata$Tissue.Type, useNA = "ifany"))

cat("\n===== STUDY =====\n")
print(table(metadata$Study, useNA = "ifany"))

# 2G. Check taxonomy completeness
cat("\n===== TAXONOMY COMPLETENESS =====\n")

cat("Missing Genus:",
    sum(is.na(taxonomy$Genus) | taxonomy$Genus == ""),
    "\n")

cat("Missing Species:",
    sum(is.na(taxonomy$Species) | taxonomy$Species == ""),
    "\n")

# 2H. Preview taxonomy
cat("\n===== FIRST 20 TAXONOMY ROWS =====\n")

print(
  taxonomy %>%
    select(ASV_ID, Kingdom, Phylum, Class,
           Order, Family, Genus, Species) %>%
    head(20)
)

# STEP 3: CALCULATE MEAN ABUNDANCE AND SELECT TOP 5%
# 3A. Calculate mean relative abundance for every ASV
cat("\n===== CALCULATING MEAN ABUNDANCE =====\n")

abundance_matrix <- as.matrix(abundance[, -1])

storage.mode(abundance_matrix) <- "numeric"

mean_abundance <- rowMeans(
  abundance_matrix,
  na.rm = TRUE
)

asv_mean <- data.frame(
  ASV_ID = abundance$ASV_ID,
  Mean_Abundance = mean_abundance,
  stringsAsFactors = FALSE
)

# 3B. Add taxonomy information
asv_mean_tax <- asv_mean %>%
  left_join(
    taxonomy,
    by = "ASV_ID"
  )

# 3C. Sort from highest to lowest abundance
asv_mean_tax <- asv_mean_tax %>%
  arrange(desc(Mean_Abundance)) %>%
  mutate(
    Rank = row_number()
  )

# 3D. Determine number of ASVs in top 5%
total_asvs <- nrow(asv_mean_tax)

n_top5 <- ceiling(total_asvs * 0.05)

cat("\n===== TOP 5% CALCULATION =====\n")

cat("Total ASVs:", total_asvs, "\n")

cat(
  "5% of total ASVs:",
  total_asvs * 0.05,
  "\n"
)

cat(
  "Number selected:",
  n_top5,
  "\n"
)

# 3E. Select top 5%
top5_asvs <- asv_mean_tax %>%
  slice_head(n = n_top5)

# 3F. Clean taxonomy labels for display
top5_asvs <- top5_asvs %>%
  mutate(
    Genus_clean =
      ifelse(
        is.na(Genus) |
          Genus == "" |
          Genus == "NA",
        "Unclassified",
        Genus
      ),
    
    Species_clean =
      ifelse(
        is.na(Species) |
          Species == "" |
          Species == "NA",
        "Unclassified",
        Species
      )
  )

# 3G. Summary
cat("\n===== TOP 5% SUMMARY =====\n")

cat(
  "Number of Top 5% ASVs:",
  nrow(top5_asvs),
  "\n"
)

cat(
  "Highest mean abundance:",
  max(top5_asvs$Mean_Abundance),
  "\n"
)

cat(
  "Lowest mean abundance in Top 5%:",
  min(top5_asvs$Mean_Abundance),
  "\n"
)

# STEP 3H: PRINT TOP 50 ASVs
cat("\n===== TOP 50 MOST ABUNDANT ASVs =====\n")

top50_display <- top5_asvs %>%
  select(
    Rank,
    ASV_ID,
    Mean_Abundance,
    Genus_clean,
    Species_clean
  ) %>%
  head(50)

print(as.data.frame(top50_display))

# STEP 3I: TAXONOMIC RESOLUTION OF TOP 5%
cat("\n===== TAXONOMIC RESOLUTION OF TOP 5% =====\n")

n_genus <- sum(
  top5_asvs$Genus_clean != "Unclassified",
  na.rm = TRUE
)

n_species <- sum(
  top5_asvs$Species_clean != "Unclassified",
  na.rm = TRUE
)

cat(
  "Classified to Genus:",
  n_genus,
  "of",
  nrow(top5_asvs),
  "\n"
)

cat(
  "Classified to Species:",
  n_species,
  "of",
  nrow(top5_asvs),
  "\n"
)

# STEP 3J: SAVE SELECTED ASV IDs
top5_ids <- top5_asvs$ASV_ID

cat("\nNumber of selected ASV IDs:",
    length(top5_ids), "\n")

cat("\nFirst 20 selected ASV IDs:\n")

print(head(top5_ids, 20))

# STEP 4: CREATE TOP 5% ASV ANALYSIS DATASET
cat("\n===== STEP 4: BUILDING ANALYSIS DATASET =====\n")

# 4A. Keep only Top 5% ASVs
top5_abundance <- abundance[
  abundance$ASV_ID %in% top5_ids,
]

cat("Selected ASVs:",
    nrow(top5_abundance), "\n")

cat("Samples:",
    ncol(top5_abundance) - 1, "\n")

# 4B. Put ASVs in abundance-ranking order
top5_abundance <- top5_abundance[
  match(top5_ids, top5_abundance$ASV_ID),
]

# Check order
stopifnot(
  all(top5_abundance$ASV_ID == top5_ids)
)

# 4C. Transpose:
#     rows = samples
#     columns = ASVs
amp_matrix <- t(
  as.matrix(top5_abundance[, -1])
)

storage.mode(amp_matrix) <- "numeric"

# Assign names
colnames(amp_matrix) <- top5_abundance$ASV_ID

rownames(amp_matrix) <- names(top5_abundance)[-1]

cat("\nTransposed matrix dimensions:\n")
print(dim(amp_matrix))

# 4D. Convert to data frame
amp_analysis <- data.frame(
  Run = rownames(amp_matrix),
  amp_matrix,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\nAnalysis matrix before metadata:\n")
print(dim(amp_analysis))

# 4E. Merge metadata
amp_analysis <- metadata %>%
  
  select(
    Run,
    Condition,
    Study,
    Tissue.Type,
    Library
  ) %>%
  
  inner_join(
    amp_analysis,
    by = "Run"
  )

# 4F. Create binary Tumor outcome
amp_analysis <- amp_analysis %>%
  
  mutate(
    
    Tumor = case_when(
      
      Condition == "Tumor" ~ 1,
      
      Condition == "Normal" ~ 0,
      
      TRUE ~ NA_real_
      
    )
    
  )

# 4G. Check final dimensions
cat("\n===== FINAL AMP ANALYSIS DATASET =====\n")

cat("Number of samples:",
    nrow(amp_analysis), "\n")

cat("Number of variables:",
    ncol(amp_analysis), "\n")

cat("Number of ASV predictors:",
    length(top5_ids), "\n")

# 4H. Check outcome
cat("\n===== CONDITION =====\n")

print(
  table(
    amp_analysis$Condition,
    useNA = "ifany"
  )
)

cat("\n===== TUMOR =====\n")

print(
  table(
    amp_analysis$Tumor,
    useNA = "ifany"
  )
)

# 4I. Check tissue type
cat("\n===== TISSUE TYPE =====\n")

print(
  table(
    amp_analysis$Tissue.Type,
    useNA = "ifany"
  )
)

# 4J. Check study
cat("\n===== STUDY =====\n")

print(
  table(
    amp_analysis$Study,
    useNA = "ifany"
  )
)

# 4K. Check missing ASV values
asv_data <- amp_analysis[, top5_ids]

cat("\n===== ASV MISSING VALUES =====\n")

cat(
  "Total missing ASV abundance values:",
  sum(is.na(asv_data)),
  "\n"
)

# 4L. Check abundance range
cat("\n===== ABUNDANCE RANGE =====\n")

cat(
  "Minimum:",
  min(as.matrix(asv_data), na.rm = TRUE),
  "\n"
)

cat(
  "Maximum:",
  max(as.matrix(asv_data), na.rm = TRUE),
  "\n"
)

# 4M. Preview first 10 samples
#     Only first 10 ASVs to avoid giant output
cat("\n===== FIRST 10 SAMPLES =====\n")

preview_vars <- c(
  "Run",
  "Condition",
  "Study",
  "Tissue.Type",
  "Tumor",
  top5_ids[1:10]
)

print(
  as.data.frame(
    amp_analysis[
      1:10,
      preview_vars
    ]
  )
)

# 4N. Final integrity checks
stopifnot(
  nrow(amp_analysis) == 2409
)

stopifnot(
  length(top5_ids) == 804
)

stopifnot(
  all(top5_ids %in% names(amp_analysis))
)

cat("\n========================================\n")
cat("STEP 4 COMPLETE\n")
cat("========================================\n")

# STEP 5: UNIVARIABLE LOGISTIC SCREENING
#         TOP 5% ASVs
cat("\n========================================\n")
cat("STEP 5: UNIVARIABLE LOGISTIC SCREENING\n")
cat("========================================\n")

# 5A. Function for one-ASV logistic regression
run_univariable <- function(asv_name) {
  
  x <- amp_analysis[[asv_name]]
  
  # Skip ASVs with no variation
  if (length(unique(x[!is.na(x)])) < 2) {
    
    return(
      data.frame(
        ASV_ID = asv_name,
        Estimate = NA,
        Std_Error = NA,
        Odds_Ratio = NA,
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = NA
      )
    )
  }
  
  model <- tryCatch(
    
    glm(
      Tumor ~ x,
      data = amp_analysis,
      family = binomial(link = "logit")
    ),
    
    error = function(e) NULL
  )

  if (is.null(model)) {
    
    return(
      data.frame(
        ASV_ID = asv_name,
        Estimate = NA,
        Std_Error = NA,
        Odds_Ratio = NA,
        CI_Lower = NA,
        CI_Upper = NA,
        P_Value = NA
      )
    )
  }

  coef_table <- summary(model)$coefficients
  
  beta <- coef_table["x", "Estimate"]
  se   <- coef_table["x", "Std. Error"]
  p    <- coef_table["x", "Pr(>|z|)"]

  data.frame(
    
    ASV_ID = asv_name,
    
    Estimate = beta,
    
    Std_Error = se,
    
    Odds_Ratio = exp(beta),
    
    CI_Lower = exp(beta - 1.96 * se),
    
    CI_Upper = exp(beta + 1.96 * se),
    
    P_Value = p
    
  )
}

# 5B. Run logistic regression for all 804 ASVs
cat("\nRunning 804 univariable logistic models...\n")

univ_results_list <- lapply(
  top5_ids,
  run_univariable
)

univ_results <- do.call(
  rbind,
  univ_results_list
)

cat("Univariable models complete.\n")

cat(
  "Number of ASVs analyzed:",
  nrow(univ_results),
  "\n"
)

# 5C. Add abundance rank and taxonomy
univ_results <- univ_results %>%
  
  left_join(
    
    top5_asvs %>%
      
      select(
        ASV_ID,
        Rank,
        Mean_Abundance,
        Genus_clean,
        Species_clean
      ),
    
    by = "ASV_ID"
    
  )

# 5D. Sort by P-value
univ_results <- univ_results %>%
  
  arrange(P_Value)

# 5E. Count significant / candidate ASVs
cat("\n===== SCREENING SUMMARY =====\n")

cat(
  "P < 0.05:",
  sum(
    univ_results$P_Value < 0.05,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "P < 0.10:",
  sum(
    univ_results$P_Value < 0.10,
    na.rm = TRUE
  ),
  "\n"
)

cat(
  "P < 0.20:",
  sum(
    univ_results$P_Value < 0.20,
    na.rm = TRUE
  ),
  "\n"
)

# 5F. Select candidate ASVs using P < 0.20
candidate_asvs <- univ_results %>%
  
  filter(
    !is.na(P_Value),
    P_Value < 0.20
  )

candidate_ids <- candidate_asvs$ASV_ID

cat("\n===== CANDIDATE ASVs =====\n")

cat(
  "Number entering multivariable stage:",
  length(candidate_ids),
  "\n"
)

# 5G. Display strongest 50 ASVs
cat("\n===== TOP 50 ASVs BY UNIVARIABLE P-VALUE =====\n")

top50_screening <- univ_results %>%
  
  select(
    ASV_ID,
    Rank,
    Mean_Abundance,
    Genus_clean,
    Species_clean,
    Estimate,
    Odds_Ratio,
    CI_Lower,
    CI_Upper,
    P_Value
  ) %>%
  
  head(50)

print(
  as.data.frame(top50_screening)
)

# 5H. Display all P < 0.05 ASVs
cat("\n===== ASVs WITH P < 0.05 =====\n")

significant_asvs <- univ_results %>%
  
  filter(
    !is.na(P_Value),
    P_Value < 0.05
  ) %>%
  
  select(
    ASV_ID,
    Rank,
    Mean_Abundance,
    Genus_clean,
    Species_clean,
    Estimate,
    Odds_Ratio,
    CI_Lower,
    CI_Upper,
    P_Value
  )

print(
  as.data.frame(significant_asvs)
)

# 5I. Basic QC
cat("\n===== MODEL QC =====\n")

cat(
  "Models with valid P-values:",
  sum(!is.na(univ_results$P_Value)),
  "\n"
)

cat(
  "Models with missing/failed P-values:",
  sum(is.na(univ_results$P_Value)),
  "\n"
)

# 5J. Save results in R objects
amp_univariable_results <- univ_results

amp_candidate_asvs <- candidate_asvs

amp_candidate_ids <- candidate_ids

cat("\n========================================\n")
cat("STEP 5 COMPLETE\n")
cat("========================================\n")

cat(
  "\nCandidate ASVs for next step:",
  length(amp_candidate_ids),
  "\n"
)

# STEP 6: LASSO FEATURE SELECTION
#         155 CANDIDATE ASVs
cat("\n========================================\n")
cat("STEP 6: LASSO FEATURE SELECTION\n")
cat("========================================\n")

# 6A. Install/load glmnet
if (!requireNamespace("glmnet", quietly = TRUE)) {
  install.packages("glmnet")
}

library(glmnet)

# 6B. Build predictor matrix
cat("\n===== BUILDING LASSO DATASET =====\n")

X <- as.matrix(
  amp_analysis[, amp_candidate_ids]
)

storage.mode(X) <- "numeric"

y <- amp_analysis$Tumor

cat("Number of samples:", nrow(X), "\n")
cat("Number of candidate ASVs:", ncol(X), "\n")

cat("\nOutcome distribution:\n")
print(table(y))

# 6C. Check predictors before LASSO
cat("\n===== PREDICTOR QC =====\n")

zero_variance <- apply(
  X,
  2,
  function(x) var(x, na.rm = TRUE) == 0
)

cat(
  "Zero-variance predictors:",
  sum(zero_variance),
  "\n"
)

if (any(zero_variance)) {
  
  X <- X[, !zero_variance, drop = FALSE]
  
  cat(
    "Predictors remaining:",
    ncol(X),
    "\n"
  )
}

# 6D. Set random seed
set.seed(20260810)

# 6E. 10-fold CV LASSO logistic regression
#
# alpha = 1 -> LASSO
# family = binomial -> Tumor prediction
# type.measure = deviance
cat("\n===== RUNNING LASSO CROSS-VALIDATION =====\n")

cv_lasso <- cv.glmnet(
  
  x = X,
  y = y,
  
  family = "binomial",
  
  alpha = 1,
  
  nfolds = 10,
  
  type.measure = "deviance",
  
  standardize = TRUE
)

cat("\nLASSO cross-validation complete.\n")

# 6F. Lambda values
lambda_min <- cv_lasso$lambda.min

lambda_1se <- cv_lasso$lambda.1se

cat("\n===== OPTIMAL LAMBDA =====\n")

cat(
  "Lambda.min:",
  lambda_min,
  "\n"
)

cat(
  "Lambda.1se:",
  lambda_1se,
  "\n"
)

# 6G. Extract coefficients at lambda.min
coef_min <- coef(
  cv_lasso,
  s = "lambda.min"
)

coef_min_df <- data.frame(
  
  ASV_ID = rownames(coef_min),
  
  Coefficient = as.numeric(coef_min),
  
  stringsAsFactors = FALSE
)

selected_min <- coef_min_df %>%
  
  filter(
    ASV_ID != "(Intercept)",
    Coefficient != 0
  ) %>%
  
  arrange(
    desc(abs(Coefficient))
  )

cat("\n========================================\n")
cat("FEATURES SELECTED AT LAMBDA.MIN\n")
cat("========================================\n")

cat(
  "Number selected:",
  nrow(selected_min),
  "\n"
)

print(
  as.data.frame(selected_min)
)

# 6H. Extract coefficients at lambda.1se
coef_1se <- coef(
  cv_lasso,
  s = "lambda.1se"
)

coef_1se_df <- data.frame(
  
  ASV_ID = rownames(coef_1se),
  
  Coefficient = as.numeric(coef_1se),
  
  stringsAsFactors = FALSE
)

selected_1se <- coef_1se_df %>%
  
  filter(
    ASV_ID != "(Intercept)",
    Coefficient != 0
  ) %>%
  
  arrange(
    desc(abs(Coefficient))
  )

cat("\n========================================\n")
cat("FEATURES SELECTED AT LAMBDA.1SE\n")
cat("========================================\n")

cat(
  "Number selected:",
  nrow(selected_1se),
  "\n"
)

print(
  as.data.frame(selected_1se)
)

# 6I. Add taxonomy + abundance information
selected_min_tax <- selected_min %>%
  
  left_join(
    
    top5_asvs %>%
      
      select(
        ASV_ID,
        Rank,
        Mean_Abundance,
        Genus_clean,
        Species_clean
      ),
    
    by = "ASV_ID"
    
  ) %>%
  
  select(
    ASV_ID,
    Rank,
    Mean_Abundance,
    Genus_clean,
    Species_clean,
    Coefficient
  )

selected_1se_tax <- selected_1se %>%
  
  left_join(
    
    top5_asvs %>%
      
      select(
        ASV_ID,
        Rank,
        Mean_Abundance,
        Genus_clean,
        Species_clean
      ),
    
    by = "ASV_ID"
    
  ) %>%
  
  select(
    ASV_ID,
    Rank,
    Mean_Abundance,
    Genus_clean,
    Species_clean,
    Coefficient
  )

# 6J. Print lambda.min selected taxa
cat("\n========================================\n")
cat("LAMBDA.MIN SELECTED ASVs + TAXONOMY\n")
cat("========================================\n")

print(
  as.data.frame(selected_min_tax)
)

# 6K. Print lambda.1se selected taxa
cat("\n========================================\n")
cat("LAMBDA.1SE SELECTED ASVs + TAXONOMY\n")
cat("========================================\n")

print(
  as.data.frame(selected_1se_tax)
)

# 6L. Save IDs for later prediction models
amp_lasso_min_ids <- selected_min$ASV_ID

amp_lasso_1se_ids <- selected_1se$ASV_ID

cat("\n===== FINAL FEATURE COUNTS =====\n")

cat(
  "Candidate ASVs before LASSO:",
  length(amp_candidate_ids),
  "\n"
)

cat(
  "Selected using lambda.min:",
  length(amp_lasso_min_ids),
  "\n"
)

cat(
  "Selected using lambda.1se:",
  length(amp_lasso_1se_ids),
  "\n"
)

# 6M. Plot CV curve
plot(cv_lasso)

title(
  "AMP / 16S LASSO Cross-Validation",
  line = 2.5
)

# 6N. Save objects
amp_cv_lasso <- cv_lasso

amp_lasso_selected_min <- selected_min_tax

amp_lasso_selected_1se <- selected_1se_tax

cat("\n========================================\n")
cat("STEP 6 COMPLETE\n")
cat("========================================\n")

# STEP 7: REPEATED 4-FOLD CROSS-VALIDATION
# AMP / 16S PREDICTION MODEL
library(glmnet)
library(pROC)
library(caret)
library(dplyr)

set.seed(20260810)

# 7A. Prepare data
X_all <- as.matrix(
  amp_analysis[, amp_candidate_ids]
)

storage.mode(X_all) <- "numeric"

y_all <- amp_analysis$Tumor

cat("\n===== NESTED CV DATA =====\n")
cat("Samples:", nrow(X_all), "\n")
cat("Candidate ASVs:", ncol(X_all), "\n")
print(table(y_all))

# 7B. Settings
n_repeats <- 10
n_folds   <- 4

# Store out-of-fold predictions
all_predictions <- data.frame()

# Store selected features
feature_selection <- data.frame()

# STEP 7C: REPEATED 4-FOLD CV
all_predictions <- data.frame()
feature_selection <- data.frame()

for (rep in 1:n_repeats) {
  
  cat("\n========================================\n")
  cat("REPETITION:", rep, "\n")
  cat("========================================\n")
  
  set.seed(20260810 + rep)
  
  folds <- createFolds(
    y_all,
    k = n_folds,
    list = TRUE,
    returnTrain = FALSE
  )
  
  for (fold in 1:n_folds) {
    
    cat("  Fold:", fold, "\n")
    
    test_index <- folds[[fold]]
    
    train_index <- setdiff(
      seq_len(nrow(X_all)),
      test_index
    )
    
    X_train <- X_all[train_index, , drop = FALSE]
    y_train <- y_all[train_index]
    
    X_test <- X_all[test_index, , drop = FALSE]
    y_test <- y_all[test_index]

    # --------------------------------------------------------
    # Remove zero-variance predictors using TRAINING data only
    # --------------------------------------------------------
    
    train_variance <- apply(
      X_train,
      2,
      var,
      na.rm = TRUE
    )
    
    keep_vars <- train_variance > 0 &
      !is.na(train_variance)
    
    X_train <- X_train[, keep_vars, drop = FALSE]
    X_test  <- X_test[, keep_vars, drop = FALSE]

    # --------------------------------------------------------
    # Inner 10-fold CV LASSO
    # --------------------------------------------------------
    
    set.seed(
      20260810 +
        rep * 100 +
        fold
    )
    
    inner_cv <- cv.glmnet(
      x = X_train,
      y = y_train,
      family = "binomial",
      alpha = 1,
      nfolds = 10,
      type.measure = "deviance",
      standardize = TRUE
    )

    # --------------------------------------------------------
    # Use lambda.1se
    # --------------------------------------------------------
    
    selected_lambda <- inner_cv$lambda.1se

    # --------------------------------------------------------
    # Extract selected features
    # --------------------------------------------------------
    
    coef_fold <- coef(
      inner_cv,
      s = selected_lambda
    )
    
    selected_names <- rownames(coef_fold)[
      as.numeric(coef_fold) != 0
    ]
    
    selected_names <- setdiff(
      selected_names,
      "(Intercept)"
    )

    cat(
      "    Selected ASVs:",
      length(selected_names),
      "\n"
    )

    # --------------------------------------------------------
    # IMPORTANT FIX:
    # Only append feature-selection rows if >=1 ASV selected
    # --------------------------------------------------------
    
    if (length(selected_names) > 0) {
      
      feature_selection <- rbind(
        feature_selection,
        
        data.frame(
          Rep = rep,
          Fold = fold,
          ASV_ID = selected_names,
          stringsAsFactors = FALSE
        )
      )
    }

    # --------------------------------------------------------
    # Predict unseen TEST fold
    #
    # This still works even when zero predictors have
    # non-zero coefficients: glmnet gives intercept-only
    # predictions.
    # --------------------------------------------------------
    
    test_prob <- as.numeric(
      predict(
        inner_cv,
        newx = X_test,
        s = selected_lambda,
        type = "response"
      )
    )

    # --------------------------------------------------------
    # Store predictions
    # --------------------------------------------------------
    
    fold_predictions <- data.frame(
      Rep = rep,
      Fold = fold,
      Sample_Index = test_index,
      Actual = y_test,
      Predicted_Probability = test_prob
    )
    
    all_predictions <- rbind(
      all_predictions,
      fold_predictions
    )
  }
}

cat("\n========================================\n")
cat("NESTED CROSS-VALIDATION COMPLETE\n")
cat("========================================\n")

# STEP 7D: CHECK PREDICTIONS
cat("\nTotal prediction rows:\n")
print(nrow(all_predictions))

cat("\nExpected rows:\n")
print(
  nrow(amp_analysis) *
    n_repeats
)

cat("\nPredicted probability range:\n")
print(
  range(
    all_predictions$Predicted_Probability,
    na.rm = TRUE
  )
)

# STEP 7E: AUC FOR EACH REPETITION
rep_results <- data.frame()

for (rep in 1:n_repeats) {
  
  temp <- all_predictions[
    all_predictions$Rep == rep,
  ]
  
  roc_rep <- roc(
    
    response = temp$Actual,
    
    predictor = temp$Predicted_Probability,
    
    quiet = TRUE
  )

  auc_rep <- as.numeric(
    auc(roc_rep)
  )

  # ----------------------------------------------------------
  # Find Youden optimal cutoff
  # ----------------------------------------------------------
  
  best_coord <- coords(
    
    roc_rep,
    
    x = "best",
    
    best.method = "youden",
    
    ret = c(
      "threshold",
      "sensitivity",
      "specificity"
    ),
    
    transpose = FALSE
  )

  cutoff <- as.numeric(
    best_coord$threshold
  )

  # ----------------------------------------------------------
  # Classification
  # ----------------------------------------------------------
  
  predicted_class <- ifelse(
    
    temp$Predicted_Probability >= cutoff,
    
    1,
    
    0
  )

  TP <- sum(
    predicted_class == 1 &
      temp$Actual == 1
  )
  
  TN <- sum(
    predicted_class == 0 &
      temp$Actual == 0
  )
  
  FP <- sum(
    predicted_class == 1 &
      temp$Actual == 0
  )
  
  FN <- sum(
    predicted_class == 0 &
      temp$Actual == 1
  )

  sensitivity <- TP / (TP + FN)
  
  specificity <- TN / (TN + FP)
  
  accuracy <- (TP + TN) /
    (TP + TN + FP + FN)
  
  PPV <- TP / (TP + FP)
  
  NPV <- TN / (TN + FN)
  
  youden <- sensitivity +
    specificity - 1

  rep_results <- rbind(
    
    rep_results,
    
    data.frame(
      
      Rep = rep,
      
      AUC = auc_rep,
      
      Cutoff = cutoff,
      
      Sensitivity = sensitivity,
      
      Specificity = specificity,
      
      Accuracy = accuracy,
      
      PPV = PPV,
      
      NPV = NPV,
      
      Youden = youden
    )
  )
}

# STEP 7F: PRINT RESULTS BY REPETITION
cat("\n========================================\n")
cat("AMP CROSS-VALIDATED AUC BY REPETITION\n")
cat("========================================\n")

print(
  rep_results[, c(
    "Rep",
    "AUC"
  )]
)

cat("\n========================================\n")
cat("AMP PREDICTION PERFORMANCE BY REPETITION\n")
cat("========================================\n")

performance_display <- rep_results

performance_display$Sensitivity <-
  round(
    performance_display$Sensitivity * 100,
    2
  )

performance_display$Specificity <-
  round(
    performance_display$Specificity * 100,
    2
  )

performance_display$Accuracy <-
  round(
    performance_display$Accuracy * 100,
    2
  )

performance_display$PPV <-
  round(
    performance_display$PPV * 100,
    2
  )

performance_display$NPV <-
  round(
    performance_display$NPV * 100,
    2
  )

print(
  as.data.frame(
    performance_display
  )
)

# STEP 7G: FINAL SUMMARY
final_summary <- data.frame(
  
  Mean_CV_AUC =
    mean(rep_results$AUC),
  
  SD_AUC =
    sd(rep_results$AUC),
  
  Mean_Optimal_Cutoff =
    mean(rep_results$Cutoff),
  
  SD_Cutoff =
    sd(rep_results$Cutoff),
  
  Mean_Sensitivity =
    mean(rep_results$Sensitivity),
  
  SD_Sensitivity =
    sd(rep_results$Sensitivity),
  
  Mean_Specificity =
    mean(rep_results$Specificity),
  
  SD_Specificity =
    sd(rep_results$Specificity),
  
  Mean_Accuracy =
    mean(rep_results$Accuracy),
  
  SD_Accuracy =
    sd(rep_results$Accuracy),
  
  Mean_PPV =
    mean(rep_results$PPV),
  
  SD_PPV =
    sd(rep_results$PPV),
  
  Mean_NPV =
    mean(rep_results$NPV),
  
  SD_NPV =
    sd(rep_results$NPV),
  
  Mean_Youden =
    mean(rep_results$Youden),
  
  SD_Youden =
    sd(rep_results$Youden)
)

cat("\n========================================\n")
cat("FINAL AMP REPEATED CROSS-VALIDATION PERFORMANCE\n")
cat("========================================\n")

print(
  as.data.frame(
    final_summary
  )
)

# STEP 7H: FEATURE SELECTION STABILITY
feature_stability <- feature_selection %>%
  
  count(
    ASV_ID,
    name = "Times_Selected"
  ) %>%
  
  mutate(
    
    Selection_Percent =
      
      Times_Selected /
      (n_repeats * n_folds) *
      100
  ) %>%
  
  arrange(
    desc(Times_Selected)
  )

# Add taxonomy
feature_stability_tax <- feature_stability %>%
  
  left_join(
    
    top5_asvs %>%
      
      select(
        
        ASV_ID,
        Rank,
        Mean_Abundance,
        Genus_clean,
        Species_clean
      ),
    
    by = "ASV_ID"
  )

cat("\n========================================\n")
cat("AMP FEATURE SELECTION STABILITY\n")
cat("========================================\n")

print(
  as.data.frame(
    head(
      feature_stability_tax,
      50
    )
  )
)

# STEP 7I: MOST STABLE FEATURES
stable_features <- feature_stability_tax %>%
  
  filter(
    Selection_Percent >= 80
  )

cat("\n========================================\n")
cat("ASVs SELECTED IN >=80% OF CV MODELS\n")
cat("========================================\n")

cat(
  "Number of stable ASVs:",
  nrow(stable_features),
  "\n"
)

print(
  as.data.frame(
    stable_features
  )
)

cat("\n========================================\n")
cat("STEP 7 COMPLETE\n")
cat("========================================\n")
