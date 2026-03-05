#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(ggplot2)
  library(pheatmap)
  library(readr)
  library(tidyr)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  args[idx + 1]
}

config_path <- get_arg("--config", "config/paths.yml")
analysis_path <- get_arg("--analysis", "config/analysis.yml")
naive_model <- get_arg("--naive-model", "A2")
robust_model <- get_arg("--robust-model", "A_S2")
out_subdir <- get_arg("--out-subdir", "co-ex/A_S2")
if (!file.exists(config_path)) stop("Missing config file: ", config_path)
if (!file.exists(analysis_path)) stop("Missing analysis file: ", analysis_path)

cfg <- yaml::read_yaml(config_path)
ana <- yaml::read_yaml(analysis_path)
out_root <- cfg$output_root
out_dir <- file.path(out_root, out_subdir)

naive_path <- file.path(out_root, paste0("results_list_ct_", naive_model, "_scrope.rds"))
robust_path <- file.path(out_root, paste0("results_list_ct_", robust_model, "_scrope.rds"))

if (!file.exists(naive_path)) stop("Missing: ", naive_path)
if (!file.exists(robust_path)) stop("Missing: ", robust_path)

results_list_ct_t1 <- readRDS(naive_path)
results_list_ct_S1 <- readRDS(robust_path)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cf_modifier_genes <- if (!is.null(ana$targets$cf_modifier_genes) && length(ana$targets$cf_modifier_genes) > 0) {
  unlist(ana$targets$cf_modifier_genes)
} else {
  c(
    "ANO1", "APIP", "ATP12A", "EHF", "MUC5AC", "MUC5B",
    "SLC26A4", "SLC26A9", "SLC6A14", "SLC9A3",
    "NHERF1", "NHERF2", "EZR", "CFTR"
  )
}

target_celltypes <- if (!is.null(ana$targets$target_celltypes) && length(ana$targets$target_celltypes) > 0) {
  unlist(ana$targets$target_celltypes)
} else {
  c(
    "ciliated columnar cell of tracheobronchial tree",
    "respiratory basal cell",
    "epithelial cell of lower respiratory tract",
    "club cell",
    "nasal mucosa goblet cell",
    "pulmonary alveolar type 2 cell",
    "multi-ciliated epithelial cell",
    "pulmonary alveolar type 1 cell",
    "epithelial cell of alveolus of lung",
    "ionocyte"
  )
}

celltype_display <- function(x) {
  dplyr::case_when(
    x == "ciliated columnar cell of tracheobronchial tree" ~ "Ciliated columnar",
    x == "respiratory basal cell" ~ "Basal cell",
    x == "epithelial cell of lower respiratory tract" ~ "Lower respiratory epithelial",
    x == "club cell" ~ "Club cell",
    x == "nasal mucosa goblet cell" ~ "Goblet cell",
    x == "pulmonary alveolar type 2 cell" ~ "Alveolar type 2",
    x == "multi-ciliated epithelial cell" ~ "Multi-ciliated epithelial",
    x == "pulmonary alveolar type 1 cell" ~ "Alveolar type 1",
    x == "epithelial cell of alveolus of lung" ~ "Alveolar epithelial",
    x == "ionocyte" ~ "Ionocyte",
    TRUE ~ x
  )
}

celltype_plot_label <- function(x) {
  dplyr::case_when(
    x == "ciliated columnar cell of tracheobronchial tree" ~ "Ciliated\ncolumnar",
    x == "respiratory basal cell" ~ "Basal cell",
    x == "epithelial cell of lower respiratory tract" ~ "Lower resp.\nepithelial",
    x == "club cell" ~ "Club cell",
    x == "nasal mucosa goblet cell" ~ "Goblet cell",
    x == "pulmonary alveolar type 2 cell" ~ "Alveolar\ntype 2",
    x == "multi-ciliated epithelial cell" ~ "Multi-ciliated\nepithelial",
    x == "pulmonary alveolar type 1 cell" ~ "Alveolar\ntype 1",
    x == "epithelial cell of alveolus of lung" ~ "Alveolar\nepithelial",
    x == "ionocyte" ~ "Ionocyte",
    TRUE ~ x
  )
}

fmt_num <- function(x, digits = 3) {
  ifelse(is.na(x), NA, round(x, digits))
}

to_superscript_int <- function(n) {
  s <- as.character(n)
  map <- c(
    "0" = "\u2070", "1" = "\u00b9", "2" = "\u00b2", "3" = "\u00b3",
    "4" = "\u2074", "5" = "\u2075", "6" = "\u2076", "7" = "\u2077",
    "8" = "\u2078", "9" = "\u2079", "-" = "\u207b"
  )
  paste0(unname(map[strsplit(s, "", fixed = TRUE)[[1]]]), collapse = "")
}

fmt_sci_unicode <- function(x, digits = 3) {
  s <- format(signif(x, digits), scientific = TRUE, trim = TRUE)
  parts <- strsplit(s, "e", fixed = TRUE)[[1]]
  if (length(parts) != 2) return(s)
  mant <- parts[[1]]
  expn <- as.integer(parts[[2]])
  paste0(mant, "\u00d710", to_superscript_int(expn))
}

fmt_p <- function(x, digits = 3, tiny_cutoff = 1e-16) {
  out <- rep(NA_character_, length(x))
  idx <- !is.na(x)
  if (!any(idx)) return(out)
  x2 <- x[idx]
  cutoff_label <- paste0("<1\u00d710", to_superscript_int(as.integer(log10(tiny_cutoff))))
  out[idx] <- vapply(x2, function(v) {
    if (!is.finite(v) || v <= 0 || v < tiny_cutoff) return(cutoff_label)
    fmt_sci_unicode(v, digits = digits)
  }, character(1))
  out
}

extract_tidy_results <- function(results_list_ct, model_label) {
  df_list <- list()
  for (celltype in target_celltypes) {
    res <- results_list_ct[[celltype]]
    if (is.null(res) || !("re_obj" %in% names(res))) next
    summ <- res$re_obj$summary
    if (!is.data.frame(summ)) next

    summ$model <- model_label
    summ$celltype <- celltype
    summ$n_cells <- res$n_cells
    summ$n_donors <- res$n_donors

    if ("convergence" %in% names(res$re_obj)) {
      summ$convergence_code <- res$re_obj$convergence
    }

    if (!is.null(res$re_obj$overdispersion)) {
      od <- res$re_obj$overdispersion
      if (nrow(od) == nrow(summ)) {
        summ$overdisp_Subject <- as.numeric(od[, "Subject"])
        summ$overdisp_Cell <- as.numeric(od[, "Cell"])
      }
    }

    df_list[[celltype]] <- summ
  }
  bind_rows(df_list)
}

extract_cftr_pct_by_celltype <- function(results_list_ct, target_celltypes) {
  tibble(celltype = target_celltypes) %>%
    rowwise() %>%
    mutate(
      pct_cftr_nonzero = {
        res <- results_list_ct[[celltype]]
        if (!is.null(res) && !is.null(res$cftr_pct_express) && is.finite(res$cftr_pct_express)) {
          as.numeric(res$cftr_pct_express)
        } else {
          NA_real_
        }
      }
    ) %>%
    ungroup() %>%
    distinct(celltype, .keep_all = TRUE)
}

df_naive_raw <- extract_tidy_results(results_list_ct_t1, "A2_covariates")
df_robust_raw <- extract_tidy_results(results_list_ct_S1, "A_S2_covariates_robust")

first_existing <- function(df, candidates, default = NA_real_) {
  hit <- candidates[candidates %in% names(df)]
  if (length(hit) == 0) return(rep(default, nrow(df)))
  df[[hit[[1]]]]
}

df_naive_raw <- df_naive_raw %>%
  mutate(
    p_naive_cftr_centered = first_existing(., c("p_naive_CFTR_centered", "p_CFTR_centered")),
    adj_p_naive_cftr_centered = first_existing(., c("adj_p_cftr_centered", "adj_p_CFTR_centered")),
    se_naive_CFTR_centered = first_existing(., c("se_CFTR_centered")),
    logFC_naive_CFTR_centered = first_existing(., c("logFC_CFTR_centered")),
    pct_cells_nonzero_naive = first_existing(., c("pct_cells_nonzero")),
    n_cells_naive = first_existing(., c("n_cells")),
    n_donors_naive = first_existing(., c("n_donors")),
    convergence_code_naive = first_existing(., c("convergence_code")),
    overdisp_Subject_naive = first_existing(., c("overdisp_Subject")),
    overdisp_Cell_naive = first_existing(., c("overdisp_Cell"))
  )

df_robust_raw <- df_robust_raw %>%
  mutate(
    p_robust_cftr_centered = first_existing(., c("p_robust_CFTR_centered", "p_CFTR_centered")),
    adj_p_robust_cftr_centered = first_existing(., c("adj_p_cftr_centered", "adj_p_CFTR_centered")),
    se_robust_CFTR_centered = first_existing(., c("se_robust_CFTR_centered")),
    logFC_robust_CFTR_centered = first_existing(., c("logFC_CFTR_centered")),
    robust_adj_factor = first_existing(., c("adj_factor")),
    convergence_code_robust = first_existing(., c("convergence_code"))
  )

df_naive <- df_naive_raw %>%
  filter(feature_name %in% cf_modifier_genes) %>%
  filter(!is.na(adj_p_naive_cftr_centered)) %>%
  mutate(
    neg_log10_adj_p_naive = -log10(pmax(adj_p_naive_cftr_centered, 1e-300)),
    neg_log10_p_naive = -log10(pmax(p_naive_cftr_centered, 1e-300))
  ) %>%
  select(
    feature_name, celltype,
    p_naive_cftr_centered, adj_p_naive_cftr_centered,
    se_naive_CFTR_centered, logFC_naive_CFTR_centered,
    pct_cells_nonzero_naive, n_cells_naive, n_donors_naive,
    convergence_code_naive, overdisp_Subject_naive, overdisp_Cell_naive,
    neg_log10_adj_p_naive, neg_log10_p_naive
  )

df_robust <- df_robust_raw %>%
  filter(feature_name %in% cf_modifier_genes) %>%
  mutate(
    neg_log10_adj_p_robust = ifelse(!is.na(adj_p_robust_cftr_centered), -log10(pmax(adj_p_robust_cftr_centered, 1e-300)), NA_real_),
    neg_log10_p_robust = ifelse(!is.na(p_robust_cftr_centered), -log10(pmax(p_robust_cftr_centered, 1e-300)), NA_real_)
  ) %>%
  select(
    feature_name, celltype,
    p_robust_cftr_centered, adj_p_robust_cftr_centered,
    se_robust_CFTR_centered, logFC_robust_CFTR_centered,
    robust_adj_factor, convergence_code_robust,
    neg_log10_adj_p_robust, neg_log10_p_robust
  )

df_cftr_pct <- extract_cftr_pct_by_celltype(results_list_ct_t1, target_celltypes)

# Fallback for legacy result objects that do not store cftr_pct_express.
if (any(is.na(df_cftr_pct$pct_cftr_nonzero))) {
  df_cftr_pct_from_summary <- df_naive_raw %>%
    filter(feature_name == "CFTR") %>%
    select(celltype, pct_cftr_nonzero_summary = pct_cells_nonzero) %>%
    distinct()
  df_cftr_pct <- df_cftr_pct %>%
    left_join(df_cftr_pct_from_summary, by = "celltype") %>%
    mutate(pct_cftr_nonzero = coalesce(pct_cftr_nonzero, pct_cftr_nonzero_summary)) %>%
    select(celltype, pct_cftr_nonzero)
}

df_combined <- df_naive %>%
  left_join(df_robust, by = c("feature_name", "celltype")) %>%
  left_join(df_cftr_pct, by = "celltype") %>%
  filter(feature_name != "CFTR", pct_cells_nonzero_naive > 5, pct_cftr_nonzero > 5) %>%
  mutate(
    naive_sig = adj_p_naive_cftr_centered < 0.05,
    robust_sig = !is.na(adj_p_robust_cftr_centered) & adj_p_robust_cftr_centered < 0.05,
    any_sig = naive_sig | robust_sig
  )

manuscript_celltype_priority <- c(
  "Basal cell",
  "Club cell",
  "Alveolar type 2",
  "Lower respiratory epithelial"
)

all_celltypes_short_in_targets <- unique(celltype_display(target_celltypes))
manuscript_celltype_order <- c(
  manuscript_celltype_priority[manuscript_celltype_priority %in% all_celltypes_short_in_targets],
  setdiff(all_celltypes_short_in_targets, manuscript_celltype_priority)
)

significance_priority <- c("Both", "Robust only", "Naive only", "Non-significant")

main_table_ranked <- df_combined %>%
  filter(any_sig) %>%
  mutate(
    celltype_short = celltype_display(celltype),
    significance = case_when(
      naive_sig & robust_sig ~ "Both",
      naive_sig & !robust_sig ~ "Naive only",
      !naive_sig & robust_sig ~ "Robust only",
      TRUE ~ "Non-significant"
    ),
    celltype_rank = match(celltype_short, manuscript_celltype_order),
    sig_rank = match(significance, significance_priority),
    robust_fdr_sort = ifelse(is.na(adj_p_robust_cftr_centered), Inf, adj_p_robust_cftr_centered),
    abs_logFC = abs(logFC_robust_CFTR_centered)
  ) %>%
  arrange(celltype_rank, sig_rank, robust_fdr_sort, desc(abs_logFC), feature_name)

main_table <- main_table_ranked %>%
  transmute(
    `Cell Type` = celltype_short,
    `Modifier Gene` = feature_name,
    `n Donors` = n_donors_naive,
    `n Cells` = n_cells_naive,
    `logFC (beta)` = fmt_num(logFC_robust_CFTR_centered, 3),
    `SE (Naive)` = fmt_num(se_naive_CFTR_centered, 3),
    `SE (Robust)` = fmt_num(se_robust_CFTR_centered, 3),
    `FDR (Robust, BH)` = fmt_p(adj_p_robust_cftr_centered, 3),
    `Significance Class` = significance
  ) %>%
  identity()

table1_pair_order <- main_table_ranked %>%
  transmute(celltype, feature_name) %>%
  distinct()

table1_gene_order <- main_table_ranked %>%
  pull(feature_name) %>%
  unique()

table1_celltype_order_full <- main_table_ranked %>%
  pull(celltype) %>%
  unique()

supp_table_full <- df_naive %>%
  left_join(df_robust, by = c("feature_name", "celltype")) %>%
  left_join(df_cftr_pct, by = "celltype") %>%
  filter(feature_name != "CFTR") %>%
  mutate(
    naive_sig = adj_p_naive_cftr_centered < 0.05,
    robust_sig = !is.na(adj_p_robust_cftr_centered) & adj_p_robust_cftr_centered < 0.05,
    significance = case_when(
      naive_sig & robust_sig ~ "Both",
      naive_sig & !robust_sig ~ "Naive only",
      !naive_sig & robust_sig ~ "Robust only",
      TRUE ~ "Non-significant"
    ),
    passes_filter = (pct_cells_nonzero_naive > 5) & (pct_cftr_nonzero > 5),
    filter_status = case_when(
      is.na(passes_filter) ~ "Missing CFTR pct",
      passes_filter ~ "Included in main analysis",
      TRUE ~ "Excluded (low expression)"
    ),
    celltype_short = celltype_display(celltype),
    celltype_order = factor(celltype, levels = target_celltypes),
    filter_included = dplyr::case_when(
      filter_status == "Included in main analysis" ~ "Yes",
      filter_status == "Excluded (low expression)" ~ "No",
      TRUE ~ NA_character_
    ),
    se_ratio_rn = ifelse(
      is.na(se_naive_CFTR_centered) | se_naive_CFTR_centered == 0,
      NA_real_,
      se_robust_CFTR_centered / se_naive_CFTR_centered
    )
  ) %>%
  arrange(celltype_order, feature_name) %>%
  transmute(
    `Cell Type` = celltype_short,
    `Cell Type (HLCA)` = celltype,
    `Modifier Gene` = feature_name,
    `Included in Main Analysis` = filter_included,
    `Filter Status` = filter_status,
    `n Donors` = n_donors_naive,
    `n Cells` = n_cells_naive,
    `Gene % nonzero` = fmt_num(pct_cells_nonzero_naive, 3),
    `CFTR % nonzero` = fmt_num(pct_cftr_nonzero, 3),
    `logFC (beta)` = fmt_num(logFC_robust_CFTR_centered, 3),
    `SE (Naive)` = fmt_num(se_naive_CFTR_centered, 3),
    `P (Naive)` = fmt_p(p_naive_cftr_centered, 3),
    `FDR (Naive, BH)` = fmt_p(adj_p_naive_cftr_centered, 3),
    `SE (Robust)` = fmt_num(se_robust_CFTR_centered, 3),
    `P (Robust)` = fmt_p(p_robust_cftr_centered, 3),
    `FDR (Robust, BH)` = fmt_p(adj_p_robust_cftr_centered, 3),
    `SE Ratio (R/N)` = fmt_num(se_ratio_rn, 3),
    `Overdisp Subject` = fmt_num(overdisp_Subject_naive, 3),
    `Overdisp Cell` = fmt_num(overdisp_Cell_naive, 3),
    `Convergence (Naive)` = convergence_code_naive,
    `Convergence (Robust)` = convergence_code_robust,
    `Robust Adj Factor` = fmt_num(robust_adj_factor, 3),
    `Significance Class` = significance
  )

write_csv(main_table, file.path(out_dir, "main_table_coexpression_results.csv"))
write_csv(supp_table_full, file.path(out_dir, "supplementary_table_coexpression_complete.csv"))

filter_summary <- supp_table_full %>%
  group_by(`Filter Status`, `Significance Class`) %>%
  summarise(
    n_rows = n(),
    mean_gene_pct = mean(`Gene % nonzero`, na.rm = TRUE),
    mean_cftr_pct = mean(`CFTR % nonzero`, na.rm = TRUE),
    .groups = "drop"
  )

write_csv(filter_summary, file.path(out_dir, "filtering_summary.csv"))

heatmap_data <- df_combined %>%
  filter(any_sig) %>%
  select(feature_name, celltype, logFC_robust_CFTR_centered) %>%
  mutate(
    celltype_short = celltype_plot_label(celltype)
  )

heatmap_matrix <- heatmap_data %>%
  select(feature_name, celltype_short, logFC_robust_CFTR_centered) %>%
  tidyr::pivot_wider(names_from = celltype_short, values_from = logFC_robust_CFTR_centered) %>%
  column_to_rownames("feature_name") %>%
  as.matrix()

heatmap_matrix[is.na(heatmap_matrix)] <- 0

heat_abs_max <- max(abs(heatmap_matrix), na.rm = TRUE)
if (!is.finite(heat_abs_max) || heat_abs_max == 0) heat_abs_max <- 1

pdf(file.path(out_dir, "figure1_coexpression_heatmap.pdf"), width = 12, height = 8)
heatmap_breaks <- seq(-heat_abs_max, heat_abs_max, length.out = 101)
heatmap_legend_breaks <- c(-heat_abs_max, 0, heat_abs_max)
heatmap_legend_labels <- c(
  format(round(-heat_abs_max, 2), trim = TRUE),
  "0",
  format(round(heat_abs_max, 2), trim = TRUE)
)
ph <- pheatmap(
  heatmap_matrix,
  color = colorRampPalette(c("blue", "white", "red"))(100),
  breaks = heatmap_breaks,
  legend_breaks = heatmap_legend_breaks,
  legend_labels = heatmap_legend_labels,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  scale = "none",
  main = NA,
  fontsize = 11,
  fontsize_row = 10,
  fontsize_col = 10,
  angle_col = 45,
  silent = TRUE
)
grid::grid.newpage()
grid::grid.draw(ph$gtable)
grid::grid.text(
  "logFC (CFTR slope)",
  x = grid::unit(0.89, "npc"),
  y = grid::unit(0.98, "npc"),
  rot = 0,
  just = c("left", "top"),
  gp = grid::gpar(fontsize = 10)
)
dev.off()

dotplot_data <- df_combined %>%
  filter(any_sig) %>%
  mutate(
    celltype_short = celltype_plot_label(celltype),
    celltype_short = factor(
      celltype_short,
      levels = rev(celltype_plot_label(table1_celltype_order_full))
    ),
    feature_name = factor(feature_name, levels = table1_gene_order),
    dot_size = pct_cells_nonzero_naive,
    dot_color = logFC_robust_CFTR_centered,
    significance_shape = case_when(
      naive_sig & robust_sig ~ "Both",
      naive_sig & !robust_sig ~ "Naive only",
      !naive_sig & robust_sig ~ "Robust only",
      TRUE ~ "Non-significant"
    )
  )

dot_abs_max <- max(abs(dotplot_data$dot_color), na.rm = TRUE)
if (!is.finite(dot_abs_max) || dot_abs_max == 0) dot_abs_max <- 1

dotplot_data$significance_shape <- factor(
  dotplot_data$significance_shape,
  levels = c("Both", "Robust only", "Naive only")
)

p <- ggplot(dotplot_data, aes(x = feature_name, y = celltype_short)) +
  geom_point(aes(size = dot_size, color = dot_color, shape = significance_shape), alpha = 0.9) +
  scale_size_continuous(
    name = "Detection rate\n(% cells, modifier gene > 0)",
    range = c(3, 10),
    breaks = c(10, 30, 50, 70, 90)
  ) +
  scale_color_gradient2(
    name = "logFC (CFTR slope)",
    low = "darkblue",
    mid = "lightgray",
    high = "darkred",
    midpoint = 0,
    limits = c(-dot_abs_max, dot_abs_max),
    breaks = scales::pretty_breaks(n = 5),
    labels = scales::number_format(accuracy = 0.1)
  ) +
  scale_shape_manual(
    name = "Significance class\n(BH-FDR < 0.05)",
    values = c(
      "Both" = 16,
      "Naive only" = 17,
      "Robust only" = 15
    ),
    drop = TRUE
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 12, face = "bold"),
    legend.title = element_text(size = 10, face = "bold"),
    legend.text = element_text(size = 9),
    plot.title = element_blank(),
    plot.subtitle = element_blank(),
    panel.grid.major = element_line(color = "grey90", linewidth = 0.5),
    panel.grid.minor = element_line(color = "grey95", linewidth = 0.25),
    legend.position = "bottom"
  ) +
  labs(
    title = NULL,
    subtitle = NULL,
    x = "Modifier gene",
    y = "Cell type"
  ) +
  guides(
    color = guide_colorbar(title.position = "top", title.hjust = 0.5),
    size = guide_legend(title.position = "top", title.hjust = 0.5),
    shape = guide_legend(title.position = "top", title.hjust = 0.5)
  )

ggsave(file.path(out_dir, "figure2_coexpression_dotplot.pdf"), p, width = 14, height = 8, dpi = 300, bg = "white")

write_lines(
  c(
    paste0("naive_model,", naive_model),
    paste0("robust_model,", robust_model),
    paste0("naive_rds,", naive_path),
    paste0("robust_rds,", robust_path)
  ),
  file.path(out_dir, "model_manifest.csv")
)

message("Manuscript output generation complete.")
message("Wrote: ", file.path(out_dir, "main_table_coexpression_results.csv"))
message("Wrote: ", file.path(out_dir, "supplementary_table_coexpression_complete.csv"))
message("Wrote: ", file.path(out_dir, "figure1_coexpression_heatmap.pdf"))
message("Wrote: ", file.path(out_dir, "figure2_coexpression_dotplot.pdf"))
