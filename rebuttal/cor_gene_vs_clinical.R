
library(dplyr)
library(edgeR)
library(ggplot2)
library(ggpubr)
library(here)

source(here("config.R"))
knitr::opts_knit$set(root.dir = ROOT_DIR)

atlantis_exacerbations <- read.csv(PATHS$metadata) 
atlantis_exacerbations <- atlantis_exacerbations%>%
  dplyr::select(-X)%>%
  filter (QC_check == 'YES')%>%
  mutate(gender = as.factor(gender),
         smoking.status = as.factor(smoking.status),
         exacerbation = as.factor (exacerbation),
         time_to_exacerbation = as.numeric(time_to_exacerbation),
         follow_up = as.numeric(follow_up),
         Ex_freq = as.factor(if_else(NUM_EX_D>1, 'freq', 'not_freq')))

# filter out samples with follow-up less than 250 days
atlantis_exacerbations_decreased <- atlantis_exacerbations%>%
  filter(follow_up >= 250)

### add extra data 
clinical_table <-  read.csv(PATHS$clinical, header =TRUE, na.strings=c("","NA")) %>%
  dplyr::select(c("PT", "VISIT_n", "WA", "Pi10", "WA_TA100", "BMI")) %>%
  filter(VISIT_n == 1) 

atlantis_exacerbations_decreased <- atlantis_exacerbations_decreased %>%
  left_join(clinical_table, by = c('PT'='PT'))

## load normalized expression and DE results

log_cpm_expr <-  read.csv(OUTPUTS$tmm_expr) %>%
  tibble::column_to_rownames("X")
de.results.exac <- read.csv(OUTPUTS$de_results)


## function to correlate and plot
plot_gene_correlation <- function(gene_x, variable_of_interest, save_plot = TRUE) {
  atlantis_exacerbations_decreased_gene <- atlantis_exacerbations_decreased %>%
    left_join(log_cpm_expr[c(gene_x),] %>%
                t() %>%
                as.data.frame() %>%
                tibble::rownames_to_column("Sample"), 
              by = c("GenomeScan_ID" = "Sample"))
  
  x_vals <- atlantis_exacerbations_decreased_gene[[gene_x]]
  y_vals <- atlantis_exacerbations_decreased_gene[[variable_of_interest]]
  
  test <- cor.test(x_vals, y_vals, method = "pearson")
  
  x_sym <- rlang::sym(gene_x)
  y_sym <- rlang::sym(variable_of_interest)
  
  x_gene_name <-de.results.exac[de.results.exac$Gene == gene_x, "external_gene_name"]
  
  scatter_plot <- ggplot(atlantis_exacerbations_decreased_gene, aes(x = !!x_sym, y = !!y_sym)) +
    geom_point(aes(color = exacerbation), size = 3) +
    geom_smooth(method = "lm", se = TRUE, color = "red", linetype = "dashed") +
    scale_color_manual(values = c(
      "FALSE" = "#B7E5CD",
      "TRUE"     = "#758A93" 
    )) +
    stat_cor(
      method = "pearson") + # Use Pearson correlation
    labs(
      x = paste0(gene_x, " - ", x_gene_name),
      y = paste0(y_sym)
    ) +
    theme(axis.text = element_text(size=15),
          axis.title = element_text(size=15, face="plain"),
          legend.position = "bottom",
          panel.grid.major =  element_line(colour = "grey70", size = 0.1), panel.grid.minor = element_blank(),
          panel.background = element_blank(), axis.line = element_line(colour = "black", linewidth =0.6),
          legend.text = element_text(size = 12),
          legend.key = element_rect(fill = "white"),
          plot.title = element_text(hjust = 0.5, size = 15))  
  if (save_plot) {
    ggsave(paste0(ROOT_DIR, "/Exacerbations/cor_", x_gene_name, "_",
                  variable_of_interest, ".png"),
           scatter_plot, width = 8, height = 6.67, dpi = 150)  # = 1200 x 1000 px
  }
  
  # Return several things as a named list
  list(
    plot  = scatter_plot,
    test  = test,
    stats = tibble::tibble(
      gene      = gene_x,
      gene_name = x_gene_name,
      variable  = variable_of_interest,
      R         = round(unname(test$estimate), 2),
      p         = round(test$p.value, 2),
      n         = sum(complete.cases(x_vals, y_vals))
    )
  )
}


##### 1. correlate TNFAIP6 vs 3 ct parameters 
ct_parameters <- c("WA", "Pi10", "WA_TA100")

for (ct_parameter in ct_parameters) {
  gene_x <- de.results.exac[de.results.exac$external_gene_name == "TNFAIP6", "Gene"]
  variable_of_interest <- ct_parameter
  plot_gene_correlation(gene_x, variable_of_interest)
}


##### 2. Correlate genes with BMI
 
de_genes <- de.results.exac %>%
  filter(FDR < 0.05) %>%
  pull(Gene)
variable_of_interest <- "BMI"

results <- vector("list", length(de_genes))   # empty list, one slot per gene
names(results) <- de_genes

# save the cor result into a list
for (gene in de_genes) {
  results[[gene]]  <- plot_gene_correlation(gene, variable_of_interest)
}

# Stack all $stats into one table
cor_table <- results %>%
  purrr::map("stats") %>%
  dplyr::bind_rows() %>%
  dplyr::mutate(p_adj = round(p.adjust(p, method = "BH"), 2)) %>%
  dplyr::arrange(p)

write.csv(cor_table, OUTPUTS$correlations_BMI_vs_genes)

