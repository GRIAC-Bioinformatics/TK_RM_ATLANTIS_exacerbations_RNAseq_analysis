
library(dplyr)
library(edgeR)
library(ggplot2)
library(biomaRt)
library(ggrepel)
library(stringr)
library(here)

source(here("config.R"))
knitr::opts_knit$set(root.dir = ROOT_DIR)

# Source the cross-validation helper functions
source(here("R/cv_functions.R"))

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

# add ICS info:

big_master_table <-  read.csv(PATHS$clinical, header =TRUE, na.strings=c("","NA"))

clinical_table <- big_master_table[,c('PT', 'VISIT_n', 'NUM_EX',
                                      'ICS', 'ICS_LABA', 'ICS_MEAN_DOSE',
                                      'ICS_DDOSE_EQ','ICS_LABA_DDOSE_EQ', 'GINA')]

clinical_table <- clinical_table %>% 
  filter(VISIT_n == 1)

atlantis_exacerbations_decreased <- atlantis_exacerbations_decreased %>%
  left_join(clinical_table, by = c('PT'='PT')) %>%
  mutate(Ex_last_y = if_else(NUM_EX > 0, 'YES', 'NO')) %>%
  mutate(any_ICS = if_else(ICS == "No" & ICS_LABA == "No", "No", "Yes")) %>%
  mutate(ICS_dose_sum = if_else(is.na(ICS_DDOSE_EQ) & is.na(ICS_LABA_DDOSE_EQ), NA,
                                coalesce(ICS_DDOSE_EQ,0) + coalesce(ICS_LABA_DDOSE_EQ,0))) %>%
  mutate(GINA_mild_severe = if_else(GINA %in% c('1','2','3'), 'mild', 'severe'))%>%
  mutate(smoking = if_else (smoking.status %in% c('Non.smoker'), 'never', 'ex_cur_smoker'))



## Add expression data and perform differential gene expression analysis

expression.data <- read.csv(PATHS$expression, header = TRUE) %>%
  tibble::column_to_rownames("Gene") %>%
  dplyr::select(all_of(atlantis_exacerbations_decreased$GenomeScan_ID)) %>%
  as.matrix()

all(colnames(expression.data) == atlantis_exacerbations_decreased$GenomeScan_ID)

# DE: yes/no exacerbations
design <- model.matrix(
  ~0 + exacerbation + age + gender + smoking.status + any_ICS,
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

## Add gene names via biomaRt

ensembl38  <- useEnsembl(biomart = "genes", dataset = "hsapiens_gene_ensembl", version = 105)
dataprobes <- getBM(
  filters    = "ensembl_gene_id",
  attributes = c("ensembl_gene_id", "external_gene_name"),
  values     = de.results.exac$Gene,
  mart       = ensembl38
)

de.results.exac <- de.results.exac %>%
  dplyr::left_join(dataprobes, by = c("Gene" = "ensembl_gene_id"))



