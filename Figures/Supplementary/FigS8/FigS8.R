# Resolve the submission package root from this file. This lets the script be
# sourced in R/RStudio or launched with Rscript from any working directory.
local({
  candidates <- character()
  if (sys.nframe() > 0L) {
    for (i in rev(seq_len(sys.nframe()))) {
      ofile <- tryCatch(sys.frame(i)$ofile, error = function(e) NULL)
      if (!is.null(ofile) && length(ofile) == 1L && nzchar(ofile)) {
        candidates <- c(candidates, ofile)
        break
      }
    }
  }
  fa <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(fa)) candidates <- c(candidates, sub("^--file=", "", fa[1L]))
  if (!length(candidates)) {
    candidates <- tryCatch({
      if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable())
        as.character(rstudioapi::getSourceEditorContext()$path) else character()
    }, error = function(e) character())
  }
  candidates <- c(candidates, getwd())
  root <- NA_character_
  for (x in candidates) {
    d <- if (dir.exists(x)) normalizePath(x, mustWork = TRUE) else
      dirname(normalizePath(x, mustWork = FALSE))
    if (!dir.exists(d)) next
    repeat {
      if (file.exists(file.path(d, "CODE.R")) && dir.exists(file.path(d, "scripts"))) {
        root <- d
        break
      }
      p <- dirname(d)
      if (identical(p, d)) break
      d <- p
    }
    if (!is.na(root)) break
  }
  if (is.na(root)) {
    stop("Cannot locate the submission package root (the folder containing CODE.R). Open/source a script inside the package, or set the working directory to the package root.", call. = FALSE)
  }
  if (!identical(normalizePath(getwd(), mustWork = TRUE), root)) setwd(root)
})

# ============================================================
# Overall fungal alpha diversity with response-appropriate mixed models
#
# Data sources:
#   1. data/ASV_RA-146.xlsx
#   2. data/evn-146.xlsx
#
# Creates:
#   fig_overall_alpha
#
# This script does NOT save figures automatically.
# Run in R/RStudio:
#   source("analysis/FigS1_overall_alpha_diversity_significance_no_save.R")
# ============================================================

required <- c(
  "readxl", "dplyr", "stringr", "tibble",
  "ggplot2", "patchwork", "vegan", "lme4", "glmmTMB"
)
missing <- setdiff(required, rownames(installed.packages()))
if (length(missing) > 0) {
  stop(
    "Missing R packages: ", paste(missing, collapse = ", "),
    "\nInstall with: install.packages(c(",
    paste(sprintf('"%s"', missing), collapse = ", "),
    "))",
    call. = FALSE
  )
}

set.seed(42)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(patchwork)
  library(vegan)
  library(lme4)
  library(glmmTMB)
})

# -----------------------------
# 1. Input files and settings
# -----------------------------
paths <- list(
  asv = "data/ASV_RA-146.xlsx",
  env = "data/evn-146.xlsx"
)

missing_files <- paths[!file.exists(unlist(paths))]
if (length(missing_files) > 0) {
  stop(
    "These input files were not found:\n",
    paste(unlist(missing_files), collapse = "\n"),
    call. = FALSE
  )
}

selected_species <- c(
  "QUVE", "BEPA", "PRSE", "QURU", "ACRU",
  "CAOV", "BELE", "FRAM", "SAAL", "ACSA"
)

host_layer_levels <- c(
  "AM Organic", "ECM Organic", "AM Mineral", "ECM Mineral"
)

host_cols <- c(
  "AM" = "#D68142",
  "ECM" = "#4E88B7"
)

message("Input files used:")
message("  ASV table: ", normalizePath(paths$asv))
message("  Environmental metadata: ", normalizePath(paths$env))

# -----------------------------
# 2. Helper functions
# -----------------------------
p_statement <- function(p, prefix = "P") {
  ifelse(
    is.na(p), paste0(prefix, "=NA"),
    ifelse(
      p < 0.001,
      paste0(prefix, "<0.001"),
      paste0(prefix, "=", sprintf("%.3f", p))
    )
  )
}

lrt_p <- function(reduced, full) {
  comparison <- suppressWarnings(anova(reduced, full))
  comparison$`Pr(>Chisq)`[2]
}

fit_lmm_tests <- function(df, y_var, transform_fun = identity) {
  dat <- df %>%
    filter(!is.na(.data[[y_var]])) %>%
    mutate(y = transform_fun(.data[[y_var]]))

  if (
    nrow(dat) < 8 ||
      n_distinct(dat$host_strategy) < 2 ||
      n_distinct(dat$soil_layer) < 2 ||
      stats::sd(dat$y, na.rm = TRUE) == 0
  ) {
    return(tibble(
      model = "Gaussian LMM",
      strategy_p = NA_real_,
      layer_p = NA_real_,
      interaction_p = NA_real_
    ))
  }

  ctrl <- lmerControl(optimizer = "bobyqa")

  tryCatch({
    additive <- suppressWarnings(lmer(
      y ~ host_strategy + soil_layer + (1 | species) + (1 | tree_id),
      data = dat,
      REML = FALSE,
      control = ctrl
    ))

    no_strategy <- suppressWarnings(lmer(
      y ~ soil_layer + (1 | species) + (1 | tree_id),
      data = dat,
      REML = FALSE,
      control = ctrl
    ))

    no_layer <- suppressWarnings(lmer(
      y ~ host_strategy + (1 | species) + (1 | tree_id),
      data = dat,
      REML = FALSE,
      control = ctrl
    ))

    interaction <- suppressWarnings(lmer(
      y ~ host_strategy * soil_layer + (1 | species) + (1 | tree_id),
      data = dat,
      REML = FALSE,
      control = ctrl
    ))

    tibble(
      model = "Gaussian LMM",
      strategy_p = lrt_p(no_strategy, additive),
      layer_p = lrt_p(no_layer, additive),
      interaction_p = lrt_p(additive, interaction)
    )
  }, error = function(e) {
    warning("Model failed for ", y_var, ": ", conditionMessage(e))
    tibble(
      model = "Gaussian LMM",
      strategy_p = NA_real_,
      layer_p = NA_real_,
      interaction_p = NA_real_
    )
  })
}

# Observed richness is an overdispersed count. A negative-binomial GLMM avoids
# the mean-dependent residual spread produced by a Gaussian model while keeping
# the same fixed effects and sampling hierarchy used elsewhere in the study.
fit_richness_nb_tests <- function(df) {
  dat <- df %>%
    filter(!is.na(observed_richness)) %>%
    mutate(observed_richness = as.integer(round(observed_richness)))

  if (
    nrow(dat) < 8 ||
      n_distinct(dat$host_strategy) < 2 ||
      n_distinct(dat$soil_layer) < 2 ||
      stats::sd(dat$observed_richness, na.rm = TRUE) == 0
  ) {
    return(tibble(
      model = "Negative-binomial GLMM",
      strategy_p = NA_real_,
      layer_p = NA_real_,
      interaction_p = NA_real_
    ))
  }

  ctrl <- glmmTMBControl(
    optCtrl = list(iter.max = 10000, eval.max = 10000)
  )
  fit <- function(rhs) glmmTMB(
    as.formula(paste0(
      "observed_richness ~ ", rhs,
      " + (1 | species) + (1 | tree_id)"
    )),
    data = dat,
    family = nbinom2(link = "log"),
    control = ctrl
  )

  tryCatch({
    additive <- fit("host_strategy + soil_layer")
    no_strategy <- fit("soil_layer")
    no_layer <- fit("host_strategy")
    interaction <- fit("host_strategy * soil_layer")

    if (interaction$fit$convergence != 0 || !isTRUE(interaction$sdr$pdHess)) {
      stop("negative-binomial interaction model did not converge cleanly")
    }

    tibble(
      model = "Negative-binomial GLMM",
      strategy_p = lrt_p(no_strategy, additive),
      layer_p = lrt_p(no_layer, additive),
      interaction_p = lrt_p(additive, interaction)
    )
  }, error = function(e) {
    warning("Richness model failed: ", conditionMessage(e))
    tibble(
      model = "Negative-binomial GLMM",
      strategy_p = NA_real_,
      layer_p = NA_real_,
      interaction_p = NA_real_
    )
  })
}

make_test_label <- function(test_row) {
  paste0(
    "Host ", p_statement(test_row$strategy_p),
    "\nSoil ", p_statement(test_row$layer_p),
    "\nHost × Soil ", p_statement(test_row$interaction_p)
  )
}

theme_fe <- theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 12.5, hjust = 0.5),
    plot.subtitle = element_text(size = 9.5, colour = "#444444"),
    axis.title = element_text(size = 10.5),
    axis.text = element_text(size = 9.4, colour = "black"),
    axis.text.x = element_text(angle = 26, hjust = 1),
    legend.title = element_text(face = "bold"),
    legend.position = "bottom",
    plot.margin = margin(5, 7, 5, 7)
  )

# -----------------------------
# 3. Read and harmonise data
# -----------------------------
env <- read_excel(paths$env, sheet = "Sheet2") %>%
  transmute(
    sample = as.character(sample),
    tree_id = as.character(Species_abbreviation_tree_number),
    species = as.character(species),
    host_strategy = factor(toupper(as.character(type)), levels = c("AM", "ECM")),
    soil_layer = factor(as.character(core_type), levels = c("Organic", "Mineral"))
  ) %>%
  filter(species %in% selected_species) %>%
  mutate(
    host_layer = factor(
      paste(host_strategy, soil_layer),
      levels = host_layer_levels
    )
  )

asv_raw <- suppressWarnings(read_excel(paths$asv, sheet = 1)) %>%
  filter(!is.na(ASV), str_trim(as.character(ASV)) != "")
asv_raw$ASV_unique <- make.unique(as.character(asv_raw$ASV))

sample_cols <- intersect(env$sample, names(asv_raw))
if (length(sample_cols) != nrow(env)) {
  missing_samples <- setdiff(env$sample, names(asv_raw))
  stop(
    "Some environmental samples were not found in ASV_RA-146.xlsx: ",
    paste(missing_samples, collapse = ", "),
    call. = FALSE
  )
}

meta <- env %>%
  filter(sample %in% sample_cols) %>%
  arrange(match(sample, sample_cols))

asv <- as.matrix(asv_raw[, sample_cols])
storage.mode(asv) <- "numeric"
asv[is.na(asv)] <- 0
if (any(colSums(asv) <= 0)) {
  stop("At least one sample has a zero ASV total and cannot be analysed.", call. = FALSE)
}
asv <- t(asv)
rownames(asv) <- sample_cols
colnames(asv) <- asv_raw$ASV_unique
asv <- asv[meta$sample, , drop = FALSE]

stopifnot(identical(meta$sample, rownames(asv)))

message("Data checks passed:")
message("  Matched samples: ", nrow(meta))
message("  Matched ASVs: ", ncol(asv))
message("  Tree species: ", paste(sort(unique(meta$species)), collapse = ", "))
message("  Host-layer groups: ", paste(host_layer_levels, as.vector(table(meta$host_layer)), sep = " n=", collapse = "; "))

# -----------------------------
# 4. Overall alpha diversity
# -----------------------------
alpha_df <- meta %>%
  mutate(
    observed_richness = rowSums(asv > 0),
    shannon = vegan::diversity(asv, index = "shannon")
  )

overall_tests <- bind_rows(
  fit_richness_nb_tests(alpha_df) %>%
    mutate(metric = "Observed fungal ASV richness"),
  fit_lmm_tests(alpha_df, "shannon", identity) %>%
    mutate(metric = "Shannon diversity")
) %>%
  mutate(label = vapply(seq_len(n()), function(i) make_test_label(.[i, ]), character(1)))

message("Overall alpha-diversity tests:")
print(overall_tests %>% select(metric, model, strategy_p, layer_p, interaction_p))

# -----------------------------
# 5. Plot
# -----------------------------
make_alpha_panel <- function(df, y_var, panel_title, y_label, test_label) {
  ggplot(df, aes(x = host_layer, y = .data[[y_var]], fill = host_strategy)) +
    geom_boxplot(
      width = 0.58,
      outlier.shape = NA,
      alpha = 0.78,
      linewidth = 0.70,
      colour = "#333333"
    ) +
    geom_jitter(
      aes(colour = host_strategy),
      width = 0.10,
      height = 0,
      size = 1.35,
      alpha = 0.40,
      show.legend = FALSE
    ) +
    annotate(
      "text",
      x = 1,
      y = Inf,
      label = test_label,
      hjust = 0,
      vjust = 1.05,
      size = 3.05,
      lineheight = 1.08
    ) +
    scale_fill_manual(values = host_cols, name = "Host strategy") +
    scale_colour_manual(values = host_cols, guide = "none") +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.30))) +
    labs(
      title = panel_title,
      x = NULL,
      y = y_label
    ) +
    theme_fe
}

p_richness <- make_alpha_panel(
  df = alpha_df,
  y_var = "observed_richness",
  panel_title = "Observed fungal ASV richness",
  y_label = "Observed ASV richness",
  test_label = overall_tests %>%
    filter(metric == "Observed fungal ASV richness") %>%
    pull(label)
)

p_shannon <- make_alpha_panel(
  df = alpha_df,
  y_var = "shannon",
  panel_title = "Shannon diversity",
  y_label = "Shannon diversity",
  test_label = overall_tests %>%
    filter(metric == "Shannon diversity") %>%
    pull(label)
)

fig_overall_alpha <- p_richness + p_shannon +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "ASV richness and Shannon diversity",
    subtitle = "Alpha diversity by host mycorrhizal strategy and soil layer",
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 15, hjust = 0),
      plot.subtitle = element_text(face = "bold", size = 12, hjust = 0),
      plot.tag = element_text(face = "bold", size = 12)
    )
  ) &
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  )

if (interactive()) {
  print(fig_overall_alpha)
} else {
  message("Run this script with source(...) in R/RStudio to display the plot.")
}

message("Plot object created: fig_overall_alpha")
message("No files were saved automatically.")

