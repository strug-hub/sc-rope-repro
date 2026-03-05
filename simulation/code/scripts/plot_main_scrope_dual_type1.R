get_script_path <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  idx <- grep(file_arg, args)
  if (length(idx)) {
    return(normalizePath(sub(file_arg, "", args[idx[1]])))
  }
  if (!is.null(sys.frames()[[1]]$ofile)) {
    return(normalizePath(sys.frames()[[1]]$ofile))
  }
  NULL
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(ggplot2)
  library(purrr)
})

script_path <- get_script_path()
project_root <- if (!is.null(script_path)) {
  normalizePath(file.path(dirname(script_path), "..", ".."))
} else {
  getwd()
}

scenario_configs <- list(
  base = list(title = "Base scRoPE", figs_subdir = file.path("figs", "dual", "base")),
  od1 = list(title = "od1 scRoPE", figs_subdir = file.path("figs", "dual", "od1")),
  od2 = list(title = "od2 scRoPE", figs_subdir = file.path("figs", "dual", "od2")),
  od3 = list(title = "od3 scRoPE", figs_subdir = file.path("figs", "dual", "od3")),
  od4 = list(title = "od4 scRoPE", figs_subdir = file.path("figs", "dual", "od4")),
  od5 = list(title = "od5 scRoPE", figs_subdir = file.path("figs", "dual", "od5"))
)

method_keep <- c("Nebula_LN", "Nebula_HL", "scRoPE_LN_Wald", "scRoPE_HL_Wald")
method_labels <- c(
  Nebula_LN = "Nebula-LN",
  Nebula_HL = "Nebula-HL",
  scRoPE_LN_Wald = "scRoPE-LN Wald",
  scRoPE_HL_Wald = "scRoPE-HL Wald"
)
method_palette <- c(
  "Nebula-LN" = "#1b9e77",
  "Nebula-HL" = "#d95f02",
  "scRoPE-LN Wald" = "#7570b3",
  "scRoPE-HL Wald" = "#e7298a"
)

find_condition_dirs <- function(lambda_dir) {
  candidates <- c(lambda_dir, list.dirs(lambda_dir, recursive = FALSE, full.names = TRUE))
  Filter(function(dir) file.exists(file.path(dir, "type1_conditional_with_success.csv")), candidates)
}

ensure_main_dir <- function(cond_dir) {
  main_dir <- file.path(cond_dir, "main")
  dir.create(main_dir, showWarnings = FALSE)
  main_dir
}

plot_main_type1 <- function(df, predictor_code, alpha_line) {
  ng_levels <- c("30", "50", "100", "200")
  plot_df <- df %>%
    filter(predictor == predictor_code, method %in% method_keep) %>%
    mutate(
      method_label = factor(method_labels[method], levels = method_labels[method_keep]),
      ng_display = factor(as.character(ng), levels = ng_levels)
    )
  if (!nrow(plot_df)) {
    return(NULL)
  }
  ggplot(plot_df, aes(x = ng_display, y = conditional_t1e, colour = method_label, group = method_label)) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 2.2) +
    facet_grid(sig2_label ~ phi_label) +
    scale_colour_manual(values = method_palette, drop = FALSE) +
    scale_x_discrete(drop = FALSE, limits = ng_levels) +
    geom_hline(yintercept = alpha_line, linetype = "dashed", colour = "grey40") +
    labs(
      x = "Number of subjects",
      y = "Type I error",
      colour = "Method"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      strip.text.x = element_text(size = 12),
      strip.text.y = element_text(size = 12)
    )
}

for (scenario in names(scenario_configs)) {
  cfg <- scenario_configs[[scenario]]
  combined_dir <- file.path(project_root, cfg$figs_subdir, "combined")
  if (!dir.exists(combined_dir)) {
    message("Skipping ", scenario, " (missing combined directory).")
    next
  }
  lambda_dirs <- list.dirs(combined_dir, recursive = FALSE, full.names = TRUE)
  lambda_dirs <- lambda_dirs[str_detect(basename(lambda_dirs), "^lambda_")]
  if (!length(lambda_dirs)) {
    message("Skipping ", scenario, " (no lambda directories).")
    next
  }
  for (lam_dir in lambda_dirs) {
    condition_dirs <- find_condition_dirs(lam_dir)
    for (cond_dir in condition_dirs) {
      csv_path <- file.path(cond_dir, "type1_conditional_with_success.csv")
      cond_data <- read_csv(csv_path, show_col_types = FALSE)
      alpha_line <- cond_data %>%
        distinct(p_cutoff) %>%
        pull(p_cutoff) %>%
        .[1] %||% 0.05
      for (pred in c("x", "z")) {
        plot_obj <- plot_main_type1(cond_data, pred, alpha_line)
        if (!is.null(plot_obj)) {
          main_dir <- ensure_main_dir(cond_dir)
          out_file_pdf <- file.path(main_dir, sprintf("type1_conditional_main_predictor_%s.pdf", pred))
          ggsave(
            filename = out_file_pdf,
            plot = plot_obj,
            width = 18,
            height = 10,
            units = "in",
            device = cairo_pdf,
            bg = "white"
          )
          # out_file_tiff <- sub("\\.pdf$", ".tiff", out_file_pdf)
          # ggsave(
          #   filename = out_file_tiff,
          #   plot = plot_obj,
          #   width = 18,
          #   height = 10,
          #   units = "in",
          #   dpi = 600,
          #   compression = "lzw",
          #   type = "cairo"
          # )
        }
      }
    }
  }
}

message("Main-method plots generated (Nebula LN/HL + scRoPE Walds).")
