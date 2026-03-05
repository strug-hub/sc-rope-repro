suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(stringr)
  library(readr)
  library(ggplot2)
})

scenario_title_prefix <- "od3 scRoPE"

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

format_number <- function(x) {
  vapply(
    x,
    function(val) {
      if (is.na(val)) {
        return(NA_character_)
      }
      if (abs(val) >= 1) {
        sprintf("%.2f", val)
      } else {
        formatC(val, format = "fg", digits = 2)
      }
    },
    character(1),
    USE.NAMES = FALSE
  )
}

format_ng_levels <- function(df) {
  if (!"ng" %in% names(df) || !nrow(df)) {
    return(df)
  }
  levels <- sort(unique(df$ng))
  df %>% mutate(ng_label = factor(as.character(ng), levels = as.character(levels)))
}

format_num_id <- function(x) {
  gsub("-", "neg", gsub("\\.", "p", as.character(x)))
}

near_equal <- function(a, b, tol = 1e-10) {
  abs(a - b) < tol
}

add_condition_cols <- function(df) {
  if (!nrow(df) || !"sig2_min" %in% names(df) || !"phi_min" %in% names(df)) {
    return(df)
  }
  df %>%
    mutate(
      sig2_fixed = near_equal(sig2_min, sig2_max),
      phi_fixed = near_equal(phi_min, phi_max),
      condition_id = case_when(
        !sig2_fixed & phi_fixed ~ "vary_sig2",
        sig2_fixed & !phi_fixed ~ "vary_phi",
        TRUE ~ "vary_both"
      ),
      condition_label = case_when(
        condition_id == "vary_sig2" ~ "vary σ² (φ fixed)",
        condition_id == "vary_phi" ~ "vary φ (σ² fixed)",
        TRUE ~ "vary σ² & φ"
      )
    ) %>%
    select(-sig2_fixed, -phi_fixed)
}

ensure_od3_ranges <- function(df) {
  if (!nrow(df)) {
    return(df)
  }
  df %>%
    mutate(
      sig2_min = if ("sig2_min" %in% names(.)) sig2_min else sig2,
      sig2_max = if ("sig2_max" %in% names(.)) sig2_max else sig2,
      phi_min = if ("phi_min" %in% names(.)) phi_min else phi,
      phi_max = if ("phi_max" %in% names(.)) phi_max else phi
    )
}

make_scenario_id <- function(row) {
  paste(
    sprintf("sig2min_%s", format_num_id(row$sig2_min)),
    sprintf("sig2max_%s", format_num_id(row$sig2_max)),
    sprintf("phimin_%s", format_num_id(row$phi_min)),
    sprintf("phimax_%s", format_num_id(row$phi_max)),
    sprintf("lambda_%s", format_num_id(row$lambda_s)),
    sprintf("pcutoff_%s", format_num_id(row$p_cutoff)),
    sprintf("CPS_%s", format_num_id(row$CPS)),
    sprintf("effcell_%s", format_num_id(row$effcell)),
    sprintf("effsub_%s", format_num_id(row$effsub)),
    sep = "_"
  )
}

make_scenario_label <- function(row, prefix = "od3 scRoPE dual") {
  meta <- c(
    sprintf("σ²∈[%s,%s]", format_number(row$sig2_min), format_number(row$sig2_max)),
    sprintf("φ∈[%s,%s]", format_number(row$phi_min), format_number(row$phi_max)),
    sprintf("λ=%s", format_number(row$lambda_s)),
    sprintf("α=%s", format_number(row$p_cutoff))
  )
  paste0(prefix, " (", paste(meta, collapse = ", "), ")")
}

add_scenario_facets <- function(df) {
  if (!nrow(df)) {
    return(df)
  }
  df %>%
    mutate(
      sig2_label = paste0(
        "σ² ∈ [",
        format_number(sig2_min),
        ", ",
        format_number(sig2_max),
        "]"
      ),
      phi_label = paste0(
        "φ ∈ [",
        format_number(phi_min),
        ", ",
        format_number(phi_max),
        "]"
      ),
      scenario_panel = paste(sig2_label, phi_label, sep = "\n")
    )
}

write_csv_if_any <- function(df, path) {
  if (!is.null(df) && nrow(df) > 0) {
    readr::write_csv(df, path)
  }
}

save_plot_if_any <- function(plot_obj, path, width = 10, height = 4) {
  if (is.null(plot_obj)) {
    return(invisible(FALSE))
  }
  plot_obj <- plot_obj +
    labs(title = NULL, subtitle = NULL) +
    theme(
      legend.title = element_text(size = 14),
      legend.text = element_text(size = 14),
      axis.title = element_text(size = 14),
      axis.text = element_text(size = 12),
      strip.text.x = element_text(size = 12),
      strip.text.y = element_text(size = 12)
    )
  path_pdf <- sub("\\.[^\\.]+$", ".pdf", path)
  ggsave(path_pdf, plot_obj, width = width, height = height, units = "in", device = cairo_pdf, bg = "white")
  # path_tiff <- sub("\\.pdf$", ".tiff", path_pdf)
  # ggsave(path_tiff, plot_obj, width = width, height = height, units = "in", dpi = 600, compression = "lzw", type = "cairo")
  TRUE
}


append_scenario_info <- function(df) {
  if (!nrow(df)) {
    return(df)
  }
  meta <- df %>%
    select(sig2_min, sig2_max, phi_min, phi_max, CPS, effcell, effsub, p_cutoff, lambda_s) %>%
    slice(1)
  scenario_id <- make_scenario_id(meta)
  scenario_label <- make_scenario_label(meta)
  df %>% mutate(scenario_id = scenario_id, scenario_label = scenario_label)
}

build_tests_long <- function(sim_df) {
  if (!nrow(sim_df)) {
    return(tibble())
  }
  df <- sim_df %>% mutate(row_id = dplyr::row_number())
  meta_cols <- df %>%
    select(
      row_id,
      replicate,
      ng,
      ng_label,
      CPS,
      sig2,
      phi,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel
    )
  nebula_long <- df %>%
    select(row_id, matches("^p_nebula_(LN|HL)_[xz]$")) %>%
    pivot_longer(
      cols = starts_with("p_nebula_"),
      names_to = c("method_raw", "predictor"),
      names_pattern = "^p_(nebula_(?:LN|HL))_([xz])$",
      values_to = "p_value"
    ) %>%
    mutate(
      method = recode(method_raw,
        nebula_LN = "Nebula_LN",
        nebula_HL = "Nebula_HL",
        .default = method_raw
      ),
      success = TRUE,
      predictor = if_else(predictor == "x", "x", "z")
    ) %>%
    select(-method_raw)
  gather_scrope <- function(prefix, label) {
    p_pattern <- paste0("^p_scrope_", prefix, "_(wald|score|lrt)_([xz])$")
    success_pattern <- paste0("^scrope_", prefix, "_(wald|score|lrt)_success_([xz])$")
    p_long <- df %>%
      select(row_id, matches(p_pattern)) %>%
      pivot_longer(
        cols = matches(p_pattern),
        names_to = c("test", "predictor"),
        names_pattern = p_pattern,
        values_to = "p_value"
      )
    success_long <- df %>%
      select(row_id, matches(success_pattern)) %>%
      pivot_longer(
        cols = matches(success_pattern),
        names_to = c("test", "predictor"),
        names_pattern = success_pattern,
        values_to = "success"
      )
    p_long %>%
      left_join(success_long, by = c("row_id", "test", "predictor")) %>%
      mutate(
        test_label = if_else(test == "lrt", "LRT", str_to_title(test)),
        method = paste0("scRoPE_", label, "_", test_label),
        success = if_else(is.na(success), NA, success != 0),
        predictor = if_else(predictor == "x", "x", "z")
      )
  }
  sc_ln <- gather_scrope("ln", "LN")
  sc_hl <- gather_scrope("hl", "HL")
  bind_rows(nebula_long, sc_ln, sc_hl) %>% left_join(meta_cols, by = "row_id")
}

compute_conditional_stats <- function(tests_long) {
  if (!nrow(tests_long)) {
    return(tibble())
  }
  tests_long %>%
    group_by(
      method,
      predictor,
      ng,
      ng_label,
      CPS,
      sig2,
      phi,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel
    ) %>%
    summarise(
      success_rate = mean(success, na.rm = TRUE),
      conditional_t1e = if_else(
        success_rate > 0,
        mean(reject[success], na.rm = TRUE),
        NA_real_
      ),
      unconditional_t1e = mean(reject, na.rm = TRUE),
      .groups = "drop"
    )
}

build_fallback_summary <- function(tests_long) {
  if (!nrow(tests_long)) {
    return(tibble())
  }
  join_cols <- c(
    "replicate", "predictor", "ng", "ng_label", "CPS",
    "sig2", "phi", "effcell", "effsub", "p_cutoff", "lambda_s",
    "sig2_label", "phi_label", "scenario_panel"
  )
  make_fallback <- function(prefix) {
    wald <- tests_long %>%
      filter(method == paste0("scRoPE_", prefix, "_Wald")) %>%
      select(all_of(join_cols), reject_wald = reject)
    score <- tests_long %>%
      filter(method == paste0("scRoPE_", prefix, "_Score")) %>%
      select(all_of(join_cols), success_score = success, reject_score = reject)
    lrt <- tests_long %>%
      filter(method == paste0("scRoPE_", prefix, "_LRT")) %>%
      select(all_of(join_cols), success_lrt = success, reject_lrt = reject)
    score_fb <- score %>%
      left_join(wald, by = join_cols) %>%
      mutate(
        success_score = tidyr::replace_na(success_score, FALSE),
        method = paste0("scRoPE_", prefix, "_Score∨Wald"),
        fallback_reject = if_else(success_score, reject_score, reject_wald)
      )
    lrt_fb <- lrt %>%
      left_join(wald, by = join_cols) %>%
      mutate(
        success_lrt = tidyr::replace_na(success_lrt, FALSE),
        method = paste0("scRoPE_", prefix, "_LRT∨Wald"),
        fallback_reject = if_else(success_lrt, reject_lrt, reject_wald)
      )
    wald_fb <- wald %>%
      mutate(
        method = paste0("scRoPE_", prefix, "_Wald"),
        fallback_reject = reject_wald
      ) %>%
      select(all_of(join_cols), method, fallback_reject)
    bind_rows(score_fb, lrt_fb, wald_fb)
  }
  nebula <- tests_long %>%
    filter(method %in% c("Nebula_LN", "Nebula_HL")) %>%
    mutate(fallback_reject = reject) %>%
    select(all_of(join_cols), method, fallback_reject)
  bind_rows(
    nebula,
    make_fallback("LN"),
    make_fallback("HL")
  ) %>%
    group_by(
      method,
      predictor,
      ng,
      ng_label,
      CPS,
      sig2,
      phi,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel
    ) %>%
    summarise(
      unconditional_t1e = mean(fallback_reject, na.rm = TRUE),
      .groups = "drop"
    )
}

build_bounds_df <- function(cond_stats) {
  if (!nrow(cond_stats)) {
    return(tibble())
  }
  cond_stats %>%
    filter(method %in% c("scRoPE_LN_Score", "scRoPE_LN_LRT", "scRoPE_HL_Score", "scRoPE_HL_LRT")) %>%
    mutate(
      lower_bound = pmax(0, success_rate * conditional_t1e),
      upper_bound = pmin(1, success_rate * conditional_t1e + (1 - success_rate))
    )
}

collect_overdisp <- function(sim_df) {
  cols <- grep("^overdisp_", names(sim_df), value = TRUE)
  if (!length(cols)) {
    return(tibble())
  }
  sim_df %>%
    mutate(sim_id = paste0("sim_", row_number())) %>%
    select(
      sim_id,
      sig2,
      phi,
      CPS,
      ng,
      ng_label,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel,
      scenario_id,
      scenario_label,
      all_of(cols)
    ) %>%
    pivot_longer(
      cols = all_of(cols),
      names_to = "term",
      values_to = "estimate"
    ) %>%
    mutate(
      parsed = stringr::str_match(term, "^overdisp_(.+)_(Subject|Cell)$"),
      method_raw = parsed[, 2],
      component = parsed[, 3]
    ) %>%
    filter(!is.na(method_raw), !is.na(component)) %>%
    mutate(
      method = recode(tolower(method_raw),
        "scrope_ln" = "scRoPE_LN",
        "scrope_hl" = "scRoPE_HL",
        "nebula_ln" = "Nebula_LN",
        "nebula_hl" = "Nebula_HL",
        .default = method_raw
      ),
      truth = if_else(component == "Subject", sig2, phi)
    ) %>%
    select(-parsed)
}

summarise_overdisp <- function(overdisp_estimates) {
  if (!nrow(overdisp_estimates)) {
    return(tibble())
  }
  overdisp_estimates %>%
    group_by(
      method,
      component,
      ng,
      CPS,
      sig2,
      phi,
      effcell,
      effsub,
      p_cutoff,
      lambda_s
    ) %>%
    summarise(
      simulations = dplyr::n(),
      mean_estimate = mean(estimate, na.rm = TRUE),
      median_estimate = median(estimate, na.rm = TRUE),
      sd_estimate = sd(estimate, na.rm = TRUE),
      bias = mean_estimate - dplyr::first(truth),
      rmse = sqrt(mean((estimate - truth) ^ 2, na.rm = TRUE)),
      q05 = quantile(estimate, 0.05, na.rm = TRUE),
      q95 = quantile(estimate, 0.95, na.rm = TRUE),
      .groups = "drop"
    )
}

collect_beta <- function(sim_df) {
  cols <- grep("^beta_", names(sim_df), value = TRUE)
  if (!length(cols)) {
    return(tibble())
  }
  sim_df %>%
    mutate(sim_id = paste0("sim_", row_number())) %>%
    select(
      sim_id,
      sig2,
      phi,
      CPS,
      ng,
      ng_label,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel,
      scenario_id,
      scenario_label,
      all_of(cols)
    ) %>%
    pivot_longer(
      cols = all_of(cols),
      names_to = "term",
      values_to = "estimate"
    ) %>%
    mutate(
      parsed = stringr::str_match(term, "^beta_(.+)_([xz])$"),
      method_raw = parsed[, 2],
      predictor = parsed[, 3]
    ) %>%
    filter(!is.na(method_raw), !is.na(predictor)) %>%
    mutate(
      method = recode(tolower(method_raw),
        "nebula_ln" = "Nebula_LN",
        "nebula_hl" = "Nebula_HL",
        "scrope_ln" = "scRoPE_LN_Wald",
        "scrope_hl" = "scRoPE_HL_Wald",
        .default = method_raw
      ),
      predictor = if_else(predictor == "x", "x", "z"),
      truth = if_else(predictor == "x", effcell, effsub)
    ) %>%
    select(-parsed)
}

summarise_beta <- function(beta_estimates) {
  if (!nrow(beta_estimates)) {
    return(tibble())
  }
  beta_estimates %>%
    group_by(
      method,
      predictor,
      ng,
      CPS,
      sig2,
      phi,
      effcell,
      effsub,
      p_cutoff,
      lambda_s
    ) %>%
    summarise(
      simulations = dplyr::n(),
      mean_estimate = mean(estimate, na.rm = TRUE),
      median_estimate = median(estimate, na.rm = TRUE),
      sd_estimate = sd(estimate, na.rm = TRUE),
      bias = mean_estimate - dplyr::first(truth),
      rmse = sqrt(mean((estimate - truth) ^ 2, na.rm = TRUE)),
      q05 = quantile(estimate, 0.05, na.rm = TRUE),
      q95 = quantile(estimate, 0.95, na.rm = TRUE),
      .groups = "drop"
    )
}

collect_lrt_metric <- function(sim_df, suffix) {
  cols <- grep(paste0("^scrope_(ln|hl)_lrt_", suffix, "_[xz]$"), names(sim_df), value = TRUE)
  if (!length(cols)) {
    return(tibble())
  }
  sim_df %>%
    mutate(sim_id = paste0("sim_", row_number())) %>%
    select(
      sim_id,
      sig2,
      phi,
      CPS,
      ng,
      ng_label,
      effcell,
      effsub,
      p_cutoff,
      lambda_s,
      sig2_label,
      phi_label,
      scenario_panel,
      scenario_id,
      scenario_label,
      all_of(cols)
    ) %>%
    pivot_longer(
      cols = all_of(cols),
      names_to = "term",
      values_to = "estimate"
    ) %>%
    mutate(
      parsed = stringr::str_match(term, paste0("^scrope_(ln|hl)_lrt_", suffix, "_([xz])$")),
      flavor = parsed[, 2],
      predictor = parsed[, 3],
      method = paste0("scRoPE_", toupper(flavor), "_LRT"),
      predictor = if_else(predictor == "x", "x", "z"),
      predictor_label = recode(predictor,
        x = "x (cell-level effect)",
        z = "z (subject-level effect)",
        .default = predictor
      )
    ) %>%
    filter(!is.na(method)) %>%
    select(-parsed)
}

collect_lrt_scale <- function(sim_df) collect_lrt_metric(sim_df, "scale")
collect_lrt_stat <- function(sim_df) collect_lrt_metric(sim_df, "stat")

method_palette <- c(
  Nebula_LN = "#F8766D",
  Nebula_HL = "#B79F00",
  scRoPE_LN_Wald = "#00BA38",
  scRoPE_LN_Score = "#00BFC4",
  scRoPE_LN_LRT = "#C77CFF",
  scRoPE_HL_Wald = "#7CAE00",
  scRoPE_HL_Score = "#619CFF",
  scRoPE_HL_LRT = "#F564E3"
)

fallback_palette <- c(
  Nebula_LN = "#F8766D",
  Nebula_HL = "#B79F00",
  scRoPE_LN_Wald = "#00BA38",
  `scRoPE_LN_Score∨Wald` = "#619CFF",
  `scRoPE_LN_LRT∨Wald` = "#C77CFF",
  scRoPE_HL_Wald = "#7CAE00",
  `scRoPE_HL_Score∨Wald` = "#5C77FF",
  `scRoPE_HL_LRT∨Wald` = "#F97CC1"
)

method_labels <- c(
  Nebula_LN = "Nebula-LN",
  Nebula_HL = "Nebula-HL",
  scRoPE_LN_Wald = "scRoPE-LN Wald",
  scRoPE_LN_Score = "scRoPE-LN Score",
  scRoPE_LN_LRT = "scRoPE-LN LRT",
  scRoPE_HL_Wald = "scRoPE-HL Wald",
  scRoPE_HL_Score = "scRoPE-HL Score",
  scRoPE_HL_LRT = "scRoPE-HL LRT"
)

fallback_labels <- c(
  Nebula_LN = "Nebula-LN",
  Nebula_HL = "Nebula-HL",
  scRoPE_LN_Wald = "scRoPE-LN Wald",
  `scRoPE_LN_Score∨Wald` = "scRoPE-LN Score∨Wald",
  `scRoPE_LN_LRT∨Wald` = "scRoPE-LN LRT∨Wald",
  scRoPE_HL_Wald = "scRoPE-HL Wald",
  `scRoPE_HL_Score∨Wald` = "scRoPE-HL Score∨Wald",
  `scRoPE_HL_LRT∨Wald` = "scRoPE-HL LRT∨Wald"
)

type1_family_specs <- list(
  list(
    id = "nebula",
    methods = c("Nebula_LN", "Nebula_HL")
  ),
  list(
    id = "scrope_ln",
    methods = c("Nebula_LN", "scRoPE_LN_Wald", "scRoPE_LN_Score", "scRoPE_LN_LRT")
  ),
  list(
    id = "scrope_hl",
    methods = c("Nebula_HL", "scRoPE_HL_Wald", "scRoPE_HL_Score", "scRoPE_HL_LRT")
  )
)

fallback_family_specs <- list(
  list(id = "scrope_ln", methods = c("Nebula_LN", "scRoPE_LN_Wald", "scRoPE_LN_Score∨Wald", "scRoPE_LN_LRT∨Wald")),
  list(id = "scrope_hl", methods = c("Nebula_HL", "scRoPE_HL_Wald", "scRoPE_HL_Score∨Wald", "scRoPE_HL_LRT∨Wald"))
)

remove_lrt_methods <- function(methods) {
  methods[!grepl("LRT", methods, fixed = TRUE)]
}

plot_overdisp_component <- function(overdisp_estimates, component_name, scenario_label) {
  comp_df <- overdisp_estimates %>%
    # Over-dispersion estimates are shared across Nebula/scRoPE fits; show LN/HL once.
    filter(component == component_name, method %in% c("Nebula_LN", "Nebula_HL")) %>%
    mutate(
      method_family = recode(method,
        Nebula_LN = "LN",
        Nebula_HL = "HL",
        .default = method
      ),
      method_family = factor(method_family, levels = c("LN", "HL"))
    )
  if (!nrow(comp_df)) {
    return(NULL)
  }
  truth_df <- comp_df %>% distinct(ng_label, truth)
  ggplot(comp_df, aes(x = method_family, y = estimate, fill = method_family)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3) +
    facet_wrap(~ng_label, nrow = 1, scales = "fixed") +
    geom_hline(data = truth_df, aes(yintercept = truth), linetype = "dashed") +
    scale_fill_manual(
      values = c(
        LN = unname(method_palette["Nebula_LN"]),
        HL = unname(method_palette["Nebula_HL"])
      ),
      drop = FALSE
    ) +
    labs(
      title = paste0(scenario_label, " – Over-dispersion estimates (", component_name, ")"),
      x = "Method",
      y = "Estimate",
      fill = "Method"
    ) +
    theme_bw() +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5))
}

plot_beta <- function(beta_estimates, predictor_code, scenario_label) {
  beta_df <- beta_estimates %>% filter(predictor == predictor_code)
  if (!nrow(beta_df)) {
    return(NULL)
  }
  truth_df <- beta_df %>% distinct(ng_label, truth)
  label <- if_else(predictor_code == "x", "Cell-level effect", "Subject-level effect")
  ggplot(beta_df, aes(x = method, y = estimate, fill = method)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3) +
    facet_wrap(~ng_label, nrow = 1, scales = "fixed") +
    geom_hline(data = truth_df, aes(yintercept = truth), linetype = "dashed") +
    scale_fill_manual(values = method_palette, drop = FALSE) +
    labs(
      title = paste0(scenario_label, " – Beta estimates (", label, ")"),
      x = "Method",
      y = "Estimate",
      fill = "Method"
    ) +
    theme_bw() +
    theme(legend.position = "bottom", plot.title = element_text(hjust = 0.5))
}

plot_lrt_metric <- function(df, title, ylab) {
  if (!nrow(df)) {
    return(NULL)
  }
  ggplot(df, aes(x = ng_label, y = estimate, fill = ng_label)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3) +
    facet_wrap(~predictor_label, nrow = 1, scales = "fixed") +
    labs(title = title, x = "Number of subjects", y = ylab) +
    theme_bw() +
    theme(legend.position = "none", plot.title = element_text(hjust = 0.5))
}

run_analysis <- function(type1_df, sim_df, output_dir, scenario_label, facet_mode = c("ng", "scenario")) {
  facet_mode <- match.arg(facet_mode)
  if (!nrow(type1_df) || !nrow(sim_df)) {
    message("No data for ", scenario_label)
    return(invisible(NULL))
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  type1_df <- type1_df %>% format_ng_levels() %>% add_scenario_facets()
  sim_df <- sim_df %>% format_ng_levels() %>% add_scenario_facets()
  tests_long <- build_tests_long(sim_df)
  if (!nrow(tests_long)) {
    message("No per-replicate tests for ", scenario_label)
    return(invisible(NULL))
  }
  tests_long <- tests_long %>%
    mutate(
      success = dplyr::case_when(
        is.na(success) ~ TRUE,
        TRUE ~ as.logical(success)
      ),
      reject = if_else(!is.na(p_value) & !is.na(p_cutoff), p_value < p_cutoff, NA)
    )
  cond_stats <- compute_conditional_stats(tests_long)
  fallback_summary <- build_fallback_summary(tests_long)
  bounds_df <- build_bounds_df(cond_stats)
  overdisp_estimates <- collect_overdisp(sim_df)
  overdisp_summary <- summarise_overdisp(overdisp_estimates)
  beta_estimates <- collect_beta(sim_df)
  beta_summary <- summarise_beta(beta_estimates)
  lrt_scale_long <- collect_lrt_scale(sim_df)
  lrt_stat_long <- collect_lrt_stat(sim_df)
  write_csv_if_any(type1_df, file.path(output_dir, "type1_error_rates_long.csv"))
  write_csv_if_any(cond_stats, file.path(output_dir, "type1_conditional_with_success.csv"))
  write_csv_if_any(fallback_summary, file.path(output_dir, "type1_fallback_unconditional.csv"))
  write_csv_if_any(bounds_df, file.path(output_dir, "type1_effective_bounds.csv"))
  write_csv_if_any(overdisp_estimates, file.path(output_dir, "overdisp_estimates_long.csv"))
  write_csv_if_any(overdisp_summary, file.path(output_dir, "overdisp_summary.csv"))
  write_csv_if_any(beta_estimates, file.path(output_dir, "beta_estimates_long.csv"))
  write_csv_if_any(beta_summary, file.path(output_dir, "beta_summary.csv"))
  write_csv_if_any(lrt_scale_long, file.path(output_dir, "lrt_scale_long.csv"))
  write_csv_if_any(lrt_stat_long, file.path(output_dir, "lrt_stat_long.csv"))

  alpha_line <- unique(type1_df$p_cutoff)
  alpha_line <- alpha_line[!is.na(alpha_line)]
  alpha_line <- if (length(alpha_line)) alpha_line[1] else 0.05

  type1_plot_df <- cond_stats %>%
    mutate(
      method = factor(method, levels = names(method_palette)),
      predictor_label = recode(predictor,
        x = "Cell-level effect",
        z = "Subject-level effect",
        .default = predictor
      ),
      label_text = if_else(
        method %in% c("scRoPE_LN_Score", "scRoPE_LN_LRT", "scRoPE_HL_Score", "scRoPE_HL_LRT"),
        sprintf("%.3f (s=%.2f)%s", conditional_t1e, success_rate, if_else(success_rate < 0.95, "\u2020", "")),
        NA_character_
      )
    )

  type1_facets <- if (facet_mode == "ng") {
    facet_grid(predictor_label ~ ng_label)
  } else {
    facet_grid(predictor_label ~ scenario_panel)
  }

  type1_plot <- NULL
  if (nrow(type1_plot_df)) {
    type1_plot <- ggplot(type1_plot_df, aes(x = method, y = conditional_t1e, fill = method)) +
      geom_col(width = 0.7) +
      geom_text(
        data = type1_plot_df %>% filter(!is.na(label_text)),
        aes(label = label_text),
        vjust = -0.5,
        size = 3
      ) +
      geom_hline(yintercept = alpha_line, linetype = "dashed", colour = "black") +
      type1_facets +
      scale_fill_manual(values = method_palette, drop = FALSE) +
      labs(
        title = paste0(scenario_label, " – Type I error rates"),
        x = "Method",
        y = "Conditional type I error"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
  }
  save_plot_if_any(type1_plot, file.path(output_dir, "type1_conditional_with_success.png"), width = 12, height = 6)

  fallback_plot <- NULL
  if (nrow(fallback_summary)) {
    fallback_plot <- ggplot(fallback_summary, aes(x = method, y = unconditional_t1e, fill = method)) +
      geom_col(width = 0.7) +
      geom_hline(yintercept = alpha_line, linetype = "dashed", colour = "black") +
      {
        if (facet_mode == "ng") facet_grid(predictor ~ ng_label) else facet_grid(predictor ~ scenario_panel)
      } +
      scale_fill_manual(values = fallback_palette, drop = FALSE) +
      labs(
        title = paste0(scenario_label, " – Unconditional type I error with Wald fallback"),
        x = "Procedure",
        y = "Unconditional type I error"
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
  }
  save_plot_if_any(fallback_plot, file.path(output_dir, "type1_fallback_unconditional.png"), width = 12, height = 6)

  bounds_plot <- NULL
  if (nrow(bounds_df)) {
    bounds_plot <- ggplot(bounds_df, aes(x = method, y = conditional_t1e, colour = method)) +
      geom_point(position = position_dodge(width = 0.4)) +
      geom_errorbar(
        aes(ymin = lower_bound, ymax = upper_bound),
        width = 0.2,
        position = position_dodge(width = 0.4)
      ) +
      {
        if (facet_mode == "ng") facet_grid(predictor ~ ng_label) else facet_grid(predictor ~ scenario_panel)
      } +
      labs(
        title = paste0(scenario_label, " – Conditional type I error bounds"),
        x = "Method",
        y = "Conditional type I error",
        caption = "Bounds assume failures never reject (lower) or always reject (upper)."
      ) +
      theme_bw() +
      theme(
        legend.position = "bottom",
        plot.title = element_text(hjust = 0.5),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
  }
  save_plot_if_any(bounds_plot, file.path(output_dir, "type1_effective_bounds.png"), width = 12, height = 6)

  cell_plot <- plot_overdisp_component(overdisp_estimates, "Cell", scenario_label)
  subj_plot <- plot_overdisp_component(overdisp_estimates, "Subject", scenario_label)
  save_plot_if_any(cell_plot, file.path(output_dir, "overdisp_boxplots_cell.png"), width = 10, height = 4)
  save_plot_if_any(subj_plot, file.path(output_dir, "overdisp_boxplots_subject.png"), width = 10, height = 4)

  beta_cell <- plot_beta(beta_estimates, "x", scenario_label)
  beta_subj <- plot_beta(beta_estimates, "z", scenario_label)
  save_plot_if_any(beta_cell, file.path(output_dir, "beta_boxplots_cell.png"), width = 10, height = 4)
  save_plot_if_any(beta_subj, file.path(output_dir, "beta_boxplots_subject.png"), width = 10, height = 4)

  save_plot_if_any(
    plot_lrt_metric(lrt_scale_long, paste0(scenario_label, " – LRT scale factors"), "Scale"),
    file.path(output_dir, "lrt_scale_boxplots.png")
  )
  save_plot_if_any(
    plot_lrt_metric(lrt_stat_long, paste0(scenario_label, " – LRT statistics"), "Statistic"),
    file.path(output_dir, "lrt_stat_boxplots.png")
  )
}

plot_type1_line <- function(df, predictor_code, lambda_label, y_col, y_label, palette, label_map,
                            alpha_line = NULL, method_subset = NULL, zoom_limits = NULL,
                            title_prefix = scenario_title_prefix) {
  plot_df <- df %>%
    filter(predictor == predictor_code) %>%
    { if (!is.null(method_subset)) dplyr::filter(., method %in% method_subset) else . } %>%
    mutate(method_label = label_map[method]) %>%
    filter(!is.na(method_label))
  if (!nrow(plot_df)) {
    return(NULL)
  }

  ng_levels <- levels(plot_df$ng_label)
  plot_df <- plot_df %>%
    mutate(ng_label = factor(ng_label, levels = ng_levels))

  methods_present <- intersect(names(palette), unique(plot_df$method))
  if (!length(methods_present)) {
    return(NULL)
  }
  palette_named <- palette[methods_present]
  label_subset <- label_map[methods_present]
  names(palette_named) <- label_subset
  plot_df <- plot_df %>%
    mutate(method_label = factor(method_label, levels = label_subset))

  pred_label <- if_else(predictor_code == "x", "cell level", "subject level")
  base_plot <- ggplot(plot_df, aes(x = ng_label, y = .data[[y_col]], colour = method_label, group = method_label)) +
    geom_line(linewidth = 1.0) +
    geom_point(size = 2.2) +
    facet_grid(sig2_label ~ phi_label) +
    scale_colour_manual(values = palette_named, drop = FALSE) +
    scale_x_discrete(drop = FALSE) +
    labs(
      title = paste0(title_prefix, ": ", y_label, " (", pred_label, ") – λ = ", lambda_label),
      x = "Number of subjects",
      y = y_label,
      colour = "Method"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  if (!is.null(alpha_line)) {
    base_plot <- base_plot +
      geom_hline(yintercept = alpha_line, linetype = "dashed", colour = "grey40")
  }
  if (!is.null(zoom_limits)) {
    base_plot <- base_plot + coord_cartesian(ylim = zoom_limits)
  }
  base_plot
}

plot_lrt_metric_combined <- function(df, predictor_code, lambda_label, metric_label,
                                     title_prefix = scenario_title_prefix) {
  plot_df <- df %>% filter(predictor == predictor_code)
  if (!nrow(plot_df)) {
    return(NULL)
  }
  ggplot(plot_df, aes(x = ng_label, y = estimate, fill = method)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3, position = position_dodge(width = 0.75)) +
    facet_grid(sig2_label ~ phi_label) +
    scale_fill_manual(values = method_palette, drop = FALSE) +
    labs(
      title = paste0(title_prefix, ": ", metric_label, " (", if_else(predictor_code == "x", "cell", "subject"),
        ") – λ = ", lambda_label),
      x = "Number of subjects",
      y = metric_label,
      fill = "Method"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plot_overdisp_combined <- function(overdisp_estimates, component_name, lambda_label,
                                   title_prefix = scenario_title_prefix) {
  plot_df <- overdisp_estimates %>%
    # Over-dispersion estimates are shared across Nebula/scRoPE fits; show LN/HL once.
    filter(component == component_name, method %in% c("Nebula_LN", "Nebula_HL")) %>%
    mutate(
      delta = estimate - truth,
      method_family = recode(method,
        Nebula_LN = "LN",
        Nebula_HL = "HL",
        .default = method
      ),
      method_family = factor(method_family, levels = c("LN", "HL"))
    )
  if (!nrow(plot_df)) {
    return(NULL)
  }
  ggplot(plot_df, aes(x = ng_label, y = delta, fill = method_family)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.3, position = position_dodge(width = 0.75)) +
    facet_grid(sig2_label ~ phi_label) +
    scale_fill_manual(
      values = c(
        LN = unname(method_palette["Nebula_LN"]),
        HL = unname(method_palette["Nebula_HL"])
      ),
      drop = FALSE
    ) +
    labs(
      title = paste0(title_prefix, ": Dispersion bias (", tolower(component_name), ") – λ = ", lambda_label),
      x = "Number of subjects",
      y = "Estimate - truth",
      fill = "Method"
    ) +
    theme_bw() +
    theme(
      legend.position = "bottom",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

plot_bounds_combined <- function(bounds_df, predictor_code, lambda_label, family_id, alpha_line,
                                 title_prefix = scenario_title_prefix) {
  plot_df <- bounds_df %>% filter(predictor == predictor_code)
  if (!nrow(plot_df)) {
    return(NULL)
  }
  ggplot(plot_df, aes(x = method, y = conditional_t1e, colour = method)) +
    geom_point(position = position_dodge(width = 0.4)) +
    geom_errorbar(
      aes(ymin = lower_bound, ymax = upper_bound),
      width = 0.2,
      position = position_dodge(width = 0.4)
    ) +
    facet_grid(sig2_label ~ phi_label) +
    scale_colour_manual(values = method_palette, drop = FALSE) +
    geom_hline(yintercept = alpha_line, linetype = "dashed", colour = "grey40") +
    labs(
      title = paste0(title_prefix, ": Conditional type I error bounds (", family_id, ", ",
        predictor_code, ", λ = ", lambda_label, ")"),
      x = "Method",
      y = "Conditional type I error"
    ) +
    theme_bw() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}

format_condition_dir <- function(condition_id) paste0("condition_", condition_id)

run_combined_outputs <- function(type1_df, sim_df, output_dir) {
  lam_values <- sort(unique(type1_df$lambda_s))
  for (lam in lam_values) {
    lam_label <- format_number(lam)
    lam_id <- format_num_id(lam)
    lam_dir <- file.path(output_dir, paste0("lambda_", lam_id))
    dir.create(lam_dir, recursive = TRUE, showWarnings = FALSE)

    lam_type1 <- type1_df %>% filter(lambda_s == lam)
    lam_sim <- sim_df %>% filter(lambda_s == lam)
    if (!nrow(lam_type1) || !nrow(lam_sim)) {
      next
    }

    condition_tbl <- lam_type1 %>%
      distinct(condition_id, condition_label) %>%
      filter(!is.na(condition_id))

    for (i in seq_len(nrow(condition_tbl))) {
      cond_id <- condition_tbl$condition_id[i]
      cond_label <- condition_tbl$condition_label[i]
      subset_type1 <- lam_type1 %>% filter(condition_id == cond_id)
      subset_sim <- lam_sim %>% filter(condition_id == cond_id)
      if (!nrow(subset_type1) || !nrow(subset_sim)) {
        next
      }

      cond_dir <- file.path(lam_dir, format_condition_dir(cond_id))
      dir.create(cond_dir, recursive = TRUE, showWarnings = FALSE)

      lam_type1_fmt <- subset_type1 %>% format_ng_levels() %>% add_scenario_facets()
      lam_sim_fmt <- subset_sim %>% format_ng_levels() %>% add_scenario_facets()

      lam_tests <- build_tests_long(lam_sim_fmt) %>%
        mutate(
          success = dplyr::case_when(
            is.na(success) ~ TRUE,
            TRUE ~ as.logical(success)
          ),
          reject = if_else(!is.na(p_value) & !is.na(p_cutoff), p_value < p_cutoff, NA)
        )
      lam_cond_stats <- compute_conditional_stats(lam_tests)
      lam_overdisp <- collect_overdisp(lam_sim_fmt)
      lam_lrt_scale <- collect_lrt_scale(lam_sim_fmt)
      lam_lrt_stat <- collect_lrt_stat(lam_sim_fmt)
      lam_fallback <- build_fallback_summary(lam_tests)
      lam_bounds <- build_bounds_df(lam_cond_stats)

      write_csv_if_any(lam_type1_fmt, file.path(cond_dir, "type1_error_rates_long.csv"))
      write_csv_if_any(lam_cond_stats, file.path(cond_dir, "type1_conditional_with_success.csv"))
      write_csv_if_any(lam_overdisp, file.path(cond_dir, "overdisp_estimates_long.csv"))
      write_csv_if_any(lam_lrt_scale, file.path(cond_dir, "lrt_scale_long.csv"))
      write_csv_if_any(lam_lrt_stat, file.path(cond_dir, "lrt_stat_long.csv"))
      write_csv_if_any(lam_bounds, file.path(cond_dir, "type1_effective_bounds.csv"))
      write_csv_if_any(lam_fallback, file.path(cond_dir, "type1_fallback_unconditional.csv"))

      alpha_line <- unique(lam_type1_fmt$p_cutoff)
      alpha_line <- alpha_line[!is.na(alpha_line)]
      alpha_line <- if (length(alpha_line)) alpha_line[1] else 0.05

      condition_prefix <- paste0(scenario_title_prefix, " (", cond_label, ")")

      for (pred in c("x", "z")) {
        for (fam in type1_family_specs) {
          cond_methods <- fam$methods
          cond_plot <- plot_type1_line(
            lam_cond_stats,
            pred,
            lam_label,
            "conditional_t1e",
            "Conditional type I error",
            method_palette,
            method_labels,
            alpha_line,
            method_subset = cond_methods,
            title_prefix = condition_prefix
          )
          save_plot_if_any(
            cond_plot,
            file.path(cond_dir, sprintf("type1_conditional_%s_predictor_%s.png", fam$id, pred)),
            width = 18,
            height = 10
          )
          cond_methods_nolrt <- remove_lrt_methods(cond_methods)
          if (length(cond_methods_nolrt)) {
            cond_plot_nolrt <- plot_type1_line(
              lam_cond_stats,
              pred,
              lam_label,
              "conditional_t1e",
              "Conditional type I error (no LRT)",
              method_palette,
              method_labels,
              alpha_line,
              method_subset = cond_methods_nolrt,
              title_prefix = condition_prefix
            )
            save_plot_if_any(
              cond_plot_nolrt,
              file.path(cond_dir, sprintf("type1_conditional_%s_predictor_%s_nolrt.png", fam$id, pred)),
              width = 18,
              height = 10
            )
          }
          cond_zoom <- plot_type1_line(
            lam_cond_stats,
            pred,
            lam_label,
            "conditional_t1e",
            "Conditional type I error",
            method_palette,
            method_labels,
            alpha_line,
            method_subset = cond_methods,
            zoom_limits = c(0, 0.2),
            title_prefix = condition_prefix
          )
          save_plot_if_any(
            cond_zoom,
            file.path(cond_dir, sprintf("type1_conditional_%s_predictor_%s_zoom.png", fam$id, pred)),
            width = 18,
            height = 10
          )

          fb_idx <- which(sapply(fallback_family_specs, `[[`, "id") == fam$id)
          fb_methods <- if (length(fb_idx)) fallback_family_specs[[fb_idx]]$methods else NULL
          if (!is.null(fb_methods)) {
            fallback_plot <- plot_type1_line(
              lam_fallback,
              pred,
              lam_label,
              "unconditional_t1e",
              "Unconditional type I error (Wald fallback)",
              fallback_palette,
              fallback_labels,
              alpha_line,
              method_subset = fb_methods,
              title_prefix = condition_prefix
            )
            save_plot_if_any(
              fallback_plot,
              file.path(cond_dir, sprintf("type1_fallback_%s_predictor_%s.png", fam$id, pred)),
              width = 18,
              height = 10
            )
            fb_methods_nolrt <- remove_lrt_methods(fb_methods)
            if (length(fb_methods_nolrt)) {
              fallback_plot_nolrt <- plot_type1_line(
                lam_fallback,
                pred,
                lam_label,
                "unconditional_t1e",
                "Unconditional type I error (no LRT)",
                fallback_palette,
                fallback_labels,
                alpha_line,
                method_subset = fb_methods_nolrt,
                title_prefix = condition_prefix
              )
              save_plot_if_any(
                fallback_plot_nolrt,
                file.path(cond_dir, sprintf("type1_fallback_%s_predictor_%s_nolrt.png", fam$id, pred)),
                width = 18,
                height = 10
              )
            }
            fallback_zoom <- plot_type1_line(
              lam_fallback,
              pred,
              lam_label,
              "unconditional_t1e",
              "Unconditional type I error (Wald fallback)",
              fallback_palette,
              fallback_labels,
              alpha_line,
              method_subset = fb_methods,
              zoom_limits = c(0, 0.2),
              title_prefix = condition_prefix
            )
            save_plot_if_any(
              fallback_zoom,
              file.path(cond_dir, sprintf("type1_fallback_%s_predictor_%s_zoom.png", fam$id, pred)),
              width = 18,
              height = 10
            )
          }
          bounds_plot <- plot_bounds_combined(
            lam_bounds,
            pred,
            lam_label,
            fam$id,
            alpha_line,
            title_prefix = condition_prefix
          )
          save_plot_if_any(
            bounds_plot,
            file.path(cond_dir, sprintf("type1_bounds_%s_predictor_%s.png", fam$id, pred)),
            width = 18,
            height = 10
          )
        }

        scale_plot <- plot_lrt_metric_combined(
          lam_lrt_scale,
          pred,
          lam_label,
          "LRT scale factor",
          title_prefix = condition_prefix
        )
        save_plot_if_any(
          scale_plot,
          file.path(cond_dir, sprintf("lrt_scale_predictor_%s.png", pred)),
          width = 14,
          height = 8
        )

        stat_plot <- plot_lrt_metric_combined(
          lam_lrt_stat,
          pred,
          lam_label,
          "LRT statistic",
          title_prefix = condition_prefix
        )
        save_plot_if_any(
          stat_plot,
          file.path(cond_dir, sprintf("lrt_stat_predictor_%s.png", pred)),
          width = 14,
          height = 8
        )
      }

      subj_plot <- plot_overdisp_combined(lam_overdisp, "Subject", lam_label, title_prefix = condition_prefix)
      cell_plot <- plot_overdisp_combined(lam_overdisp, "Cell", lam_label, title_prefix = condition_prefix)
      save_plot_if_any(subj_plot, file.path(cond_dir, "overdisp_subject.png"), width = 20, height = 10)
      save_plot_if_any(cell_plot, file.path(cond_dir, "overdisp_cell.png"), width = 20, height = 10)
    }
  }
}
script_path <- get_script_path()
project_root <- if (!is.null(script_path)) {
  normalizePath(file.path(dirname(script_path), "..", ".."))
} else {
  getwd()
}

args <- commandArgs(trailingOnly = TRUE)
results_dir <- if (length(args) >= 1) args[1] else file.path(project_root, "out", "sim_disp_dual", "sim_od3_scrope_dual")
output_root <- if (length(args) >= 2) args[2] else file.path(project_root, "figs", "dual", "od3")

if (!dir.exists(results_dir)) {
  stop("Results directory not found: ", results_dir)
}

rds_files <- list.files(results_dir, pattern = "\\.rds$", full.names = TRUE)
if (!length(rds_files)) {
  stop("No .rds files found in ", results_dir)
}

dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
scenario_root <- file.path(output_root, "scenarios")
combined_root <- file.path(output_root, "combined")
dir.create(scenario_root, showWarnings = FALSE)
dir.create(combined_root, showWarnings = FALSE)

read_type1 <- function(path) {
  obj <- readRDS(path)
  df <- obj$type1_error_rates
  if (is.null(df)) {
    stop("File lacks type1_error_rates: ", path)
  }
  as_tibble(df) %>%
    ensure_od3_ranges() %>%
    mutate(
      sig2 = sig2_min,
      phi = phi_min
    ) %>%
    append_scenario_info() %>%
    add_condition_cols() %>%
    mutate(source_file = basename(path))
}

read_sim <- function(path) {
  obj <- readRDS(path)
  df <- obj$simulation_results
  if (is.null(df)) {
    stop("File lacks simulation_results: ", path)
  }
  df <- as_tibble(df)
  if ("status" %in% names(df)) {
    df <- df %>% filter(is.na(status) | status == "success")
  }
  df %>%
    ensure_od3_ranges() %>%
    mutate(
      sig2 = sig2_min,
      phi = phi_min
    ) %>%
    append_scenario_info() %>%
    add_condition_cols() %>%
    mutate(source_file = basename(path))
}

type1_all <- purrr::map_dfr(rds_files, read_type1)
sim_all <- purrr::map_dfr(rds_files, read_sim)

if (!nrow(type1_all) || !nrow(sim_all)) {
  stop("No data available after reading results.")
}

scenario_meta <- type1_all %>%
  select(scenario_id, scenario_label, sig2, phi, CPS, effcell, effsub, p_cutoff, lambda_s) %>%
  distinct()

for (sid in scenario_meta$scenario_id) {
  label <- scenario_meta %>% filter(scenario_id == sid) %>% pull(scenario_label)
  type1_slice <- type1_all %>% filter(scenario_id == sid)
  sim_slice <- sim_all %>% filter(scenario_id == sid)
  run_analysis(
    type1_slice,
    sim_slice,
    file.path(scenario_root, sid),
    label,
    facet_mode = "ng"
  )
}

run_combined_outputs(type1_all, sim_all, combined_root)

message("Analysis complete. Outputs written to ", output_root)
