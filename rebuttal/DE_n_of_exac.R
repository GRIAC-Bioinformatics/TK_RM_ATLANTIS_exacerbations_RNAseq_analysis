library(dplyr)
library(edgeR)
library(ggplot2)
library(GSVA)
library(pROC)
library(ggrepel)
library(stringr)
library(here)
library(org.Hs.eg.db)
library(AnnotationDbi)


source(here("config.R"))
knitr::opts_knit$set(root.dir = ROOT_DIR)

atlantis_exacerbations <- read.csv(PATHS$metadata) %>%
  dplyr::select(-X) %>%
  filter(QC_check == 'YES') %>%
  mutate(
    gender                = as.factor(gender),
    smoking.status        = as.factor(smoking.status),
    exacerbation          = as.factor(exacerbation),
    exacerbation_f = factor(if_else(exacerbation == TRUE, "Yes", "No"), levels = c("Yes", "No")),
    time_to_exacerbation  = as.numeric(time_to_exacerbation),
    follow_up             = as.numeric(follow_up),
    Ex_freq               = as.factor(if_else(NUM_EX_D > 1, 'freq', 'not_freq'))
  )

# Filter out samples with follow-up < 250 days
atlantis_exacerbations_decreased <- atlantis_exacerbations %>%
  filter(follow_up >= 250)

# Add expression data
expression.data <- read.csv(PATHS$expression, header = TRUE) %>%
  tibble::column_to_rownames("Gene") %>%
  dplyr::select(all_of(atlantis_exacerbations_decreased$GenomeScan_ID)) %>%
  as.matrix()

all(colnames(expression.data) == atlantis_exacerbations_decreased$GenomeScan_ID)

# DE: N of exacerbations
design <- model.matrix(
  ~NUM_EX_D + age + gender + smoking.status,
  data = atlantis_exacerbations_decreased
)

DGEL_exac <- edgeR::DGEList(expression.data)
keep <- edgeR::filterByExpr(DGEL_exac, design)
DGEL_exac  <- DGEL_exac[keep, , keep.lib.sizes = FALSE]
DGEL_exac  <- edgeR::calcNormFactors(DGEL_exac, method = "TMM")

TMM_expr <- cpm(DGEL_exac, normalized.lib.sizes = TRUE, log = TRUE)

DGEL_exac  <- edgeR::estimateDisp(DGEL_exac, design)
fit_exac   <- edgeR::glmQLFit(DGEL_exac, design, legacy = TRUE)
qlf_exac <- edgeR::glmQLFTest(fit_exac, coef = 2)
summary(decideTests(qlf_exac))

de.results.exac.n <- edgeR::topTags(qlf_exac, n = nrow(DGEL_exac))$table %>%
  tibble::rownames_to_column("Gene")


# Add gene names
symbols <- mapIds(org.Hs.eg.db,
                  keys      = de.results.exac.n$Gene,
                  column    = "SYMBOL",     
                  keytype   = "ENSEMBL",
                  multiVals = "first") 
symbols_df <- data.frame(ensemblID = names(symbols),
                         gene_symbol = symbols)

de.results.exac.n <- de.results.exac.n %>%
  left_join(symbols_df, by = c("Gene" = "ensemblID"))

## Compare this genes with DE genes contrast exacerbations vs no exacerbations
# DE: N of exacerbations
design <- model.matrix(
  ~ 0 + exacerbation + age + gender + smoking.status,
  data = atlantis_exacerbations_decreased
)

DGEL_exac <- edgeR::DGEList(expression.data)
keep <- edgeR::filterByExpr(DGEL_exac, design)
DGEL_exac  <- DGEL_exac[keep, , keep.lib.sizes = FALSE]
DGEL_exac  <- edgeR::calcNormFactors(DGEL_exac, method = "TMM")

TMM_expr <- cpm(DGEL_exac, normalized.lib.sizes = TRUE, log = TRUE)

DGEL_exac  <- edgeR::estimateDisp(DGEL_exac, design)
fit_exac   <- edgeR::glmQLFit(DGEL_exac, design, legacy = TRUE)
contrasts  <- limma::makeContrasts(
  EX_binary = exacerbationTRUE - exacerbationFALSE,
  levels    = design
)
qlf_exac <- edgeR::glmQLFTest(fit_exac, contrast = contrasts[, "EX_binary"])

summary(decideTests(qlf_exac))

de.results.exac <- edgeR::topTags(qlf_exac, n = nrow(DGEL_exac))$table %>%
  tibble::rownames_to_column("Gene")

# overlap 
combined_df <- de.results.exac %>%
  rename_with(~ paste0("binary_", .x), .cols = -(Gene)) %>%
  left_join(de.results.exac.n %>%
              rename_with(~ paste0("n_exac_", .x), .cols = -(Gene)), by = c("Gene" = "Gene"))

### Check how the DE changes if the sibjects with 3+ exacerbations are combined in one group 
atlantis_exacerbations_decreased$NUM_EX_cap <- pmin(atlantis_exacerbations_decreased$NUM_EX, 3)

design <- model.matrix(
  ~ 0 + NUM_EX_cap + age + gender + smoking.status,
  data = atlantis_exacerbations_decreased
)

DGEL_exac <- edgeR::DGEList(expression.data)
keep <- edgeR::filterByExpr(DGEL_exac, design)
DGEL_exac  <- DGEL_exac[keep, , keep.lib.sizes = FALSE]
DGEL_exac  <- edgeR::calcNormFactors(DGEL_exac, method = "TMM")

TMM_expr <- cpm(DGEL_exac, normalized.lib.sizes = TRUE, log = TRUE)

DGEL_exac  <- edgeR::estimateDisp(DGEL_exac, design)
fit_exac   <- edgeR::glmQLFit(DGEL_exac, design, legacy = TRUE)
qlf_exac <- edgeR::glmQLFTest(fit_exac, coef = 1)

summary(decideTests(qlf_exac))

de.results.exac.capped <- edgeR::topTags(qlf_exac, n = nrow(DGEL_exac))$table %>%
  tibble::rownames_to_column("Gene")

combined_df <- combined_df %>%
  left_join(de.results.exac.capped %>%
              rename_with(~ paste0("capped_", .x), .cols = -(Gene)))

