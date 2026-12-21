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


required_packages <- c("readxl", "dplyr", "tidyr", "ggplot2", "lme4", "glmmTMB")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages) > 0) {
  stop(
    "Missing package(s): ", paste(missing_packages, collapse = ", "),
    "\nInstall once with: install.packages(c(",
    paste(sprintf("\"%s\"", missing_packages), collapse = ", "), "))",
    call. = FALSE
  )
}

set.seed(42)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(lme4)
  library(glmmTMB)
})

source("scripts/analyses/model_checks.R", local = TRUE)

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "=NA", ifelse(p < 0.001, "<0.001", sprintf("=%.3f", p)))
}

theme_nature <- function(base_size = 7, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5),
      legend.title = element_text(size = base_size - 0.4),
      legend.text = element_text(size = base_size - 0.7),
      strip.background = element_blank(),
      strip.text = element_text(size = base_size - 0.2, face = "bold"),
      plot.title = element_text(size = base_size + 0.4, face = "bold"),
      panel.grid.major.y = element_line(linewidth = 0.15, colour = "#E8E8E8"),
      panel.grid.minor = element_blank()
    )
}

guild_label_map <- c(
  AMF = "AMF",
  EMF = "EMF",
  Plant_pathogens = "Plant pathogens",
  Saprotrophs = "Saprotrophs"
)
label_guild <- function(x) {
  out <- guild_label_map[as.character(x)]
  ifelse(is.na(out), as.character(x), unname(out))
}



env <- read_excel(env_file, sheet = "Sheet2") |> as.data.frame()
names(env) <- make.names(names(env), unique = TRUE)
asv <- read.csv(asv_file, check.names = FALSE, stringsAsFactors = FALSE)

selected_species <- c(
  "QUVE", "BEPA", "PRSE", "QURU", "ACRU",
  "CAOV", "BELE", "FRAM", "SAAL", "ACSA"
)
env <- env |> filter(species %in% selected_species)

all_sample_cols <- names(asv)[-(1:26)]
sample_cols <- all_sample_cols[all_sample_cols %in% as.character(env$sample)]
if (!all(env$sample %in% sample_cols)) {
  stop("Some environmental samples are absent from the ASV table.")
}

abund <- as.matrix(asv[, sample_cols, drop = FALSE])
storage.mode(abund) <- "numeric"
abund[is.na(abund)] <- 0

env <- env |>
  mutate(
    sample = as.character(sample),
    tree_id = as.character(Species_abbreviation_tree_number),
    myc_type = factor(toupper(type), levels = c("AM", "ECM")),
    layer = factor(core_type, levels = c("Mineral", "Organic")),
    species = factor(species)
  )

primary <- ifelse(is.na(asv$primary), "", as.character(asv$primary))
guild_idx <- list(
  AMF = primary == "arbuscular_mycorrhizal",
  EMF = primary == "ectomycorrhizal",
  Plant_pathogens = primary == "plant_pathogen",
  Saprotrophs = grepl("saprotroph", primary, ignore.case = TRUE)
)
guild_names <- names(guild_idx)

guild_abund <- as.data.frame(lapply(guild_idx, function(idx) {
  colSums(abund[idx, , drop = FALSE], na.rm = TRUE)
}))
guild_abund$sample <- rownames(guild_abund)
dat <- env |> left_join(guild_abund, by = "sample")

guild_long <- dat |>
  select(sample, tree_id, species, myc_type, layer, all_of(guild_names)) |>
  pivot_longer(all_of(guild_names), names_to = "guild", values_to = "ra") |>
  group_by(guild) |>
  mutate(
    eps = {
      nz <- ra[ra > 0]
      ifelse(length(nz) == 0, 1e-8, min(nz) / 2)
    },
    y_beta = pmin(pmax(ra, eps), 1 - eps),
    y_logit = qlogis(y_beta),
    ra_percent = 100 * ra
  ) |>
  ungroup() |>
  mutate(guild = factor(guild, levels = guild_names))


paired_tree_ids <- dat |>
  select(tree_id, layer) |>
  distinct() |>
  count(tree_id, name = "n_layers") |>
  filter(n_layers == 2) |>
  pull(tree_id)

amf_transition <- dat |>
  filter(tree_id %in% paired_tree_ids) |>
  select(tree_id, species, myc_type, layer, AMF) |>
  mutate(detected = AMF > 0) |>
  select(-AMF) |>
  pivot_wider(names_from = layer, values_from = detected, values_fill = FALSE)

n_organic_only <- sum(amf_transition$Organic & !amf_transition$Mineral)
n_mineral_only <- sum(!amf_transition$Organic & amf_transition$Mineral)
amf_layer_p <- binom.test(
  n_organic_only,
  n_organic_only + n_mineral_only,
  p = 0.5
)$p.value



lrt_p <- function(reduced, full) {
  checked_lrt_p(reduced, full)
}

continuous_tests <- bind_rows(lapply(
  c("EMF", "Plant_pathogens"),
  function(g) {
    d <- guild_long |>
      filter(guild == g) |>
      mutate(species = droplevels(species))
    ctrl <- lmerControl(check.conv.singular = "ignore")
    full <- lmer(
      y_logit ~ species + layer + (1 | tree_id),
      data = d, REML = FALSE, control = ctrl
    )
    no_species <- lmer(
      y_logit ~ layer + (1 | tree_id),
      data = d, REML = FALSE, control = ctrl
    )
    no_layer <- lmer(
      y_logit ~ species + (1 | tree_id),
      data = d, REML = FALSE, control = ctrl
    )
    tibble(
      guild = g,
      response = "logit relative abundance",
      p_species = lrt_p(no_species, full),
      p_layer = lrt_p(no_layer, full)
    )
  }
))

sapro_data <- guild_long |>
  filter(guild == "Saprotrophs") |>
  mutate(species = droplevels(species)) |>
  filter(
    is.finite(ra),
    !is.na(species),
    !is.na(layer),
    !is.na(tree_id)
  )

if (any(sapro_data$ra <= 0 | sapro_data$ra >= 1)) {
  stop(
    "Saprotroph beta-model data must be strictly between 0 and 1. " ,
    "Check the selected samples and abundance matrix; do not add a pseudocount silently."
  )
}

fit_sapro_beta <- function(d) {
  ctrl <- glmmTMBControl(
    optCtrl = list(iter.max = 10000, eval.max = 10000)
  )
  fit <- function(rhs) glmmTMB(
    as.formula(paste0("ra ~ ", rhs, " + (1 | tree_id)")),
    data = d,
    family = beta_family(link = "logit"),
    control = ctrl
  )

  full <- fit("species + layer")
  no_species <- fit("layer")
  no_layer <- fit("species")
  fits <- list(full = full, no_species = no_species, no_layer = no_layer)
  fit_ok <- vapply(
    fits,
    function(m) m$fit$convergence == 0 && isTRUE(m$sdr$pdHess),
    logical(1)
  )
  if (!all(fit_ok)) {
    stop(
      "At least one saprotroph beta model did not converge with a positive-definite Hessian. ",
      "Do not interpret its likelihood-ratio tests."
    )
  }

  tests <- tibble(
    guild = "Saprotrophs",
    response = "ordinary beta mixed model (logit link)",
    p_species = lrt_p(no_species, full),
    p_layer = lrt_p(no_layer, full)
  )
  list(full = full, tests = tests, fit_ok = fit_ok)
}

sapro_beta <- fit_sapro_beta(sapro_data)
sapro_data_check <- tibble(
  n_samples = nrow(sapro_data),
  n_trees = n_distinct(sapro_data$tree_id),
  n_positive = sum(sapro_data$ra > 0),
  n_zero = sum(sapro_data$ra == 0),
  minimum_relative_abundance = min(sapro_data$ra),
  maximum_relative_abundance = max(sapro_data$ra)
)

amf_tree <- dat |>
  group_by(tree_id, species, myc_type) |>
  summarise(detected = any(AMF > 0), .groups = "drop")
set.seed(42)
amf_species_p <- fisher.test(
  table(amf_tree$species, amf_tree$detected),
  simulate.p.value = TRUE,
  B = 9999
)$p.value

s4_tests <- bind_rows(
  tibble(
    guild = "AMF",
    response = "tree-level detection",
    p_species = amf_species_p,
    p_layer = amf_layer_p
  ),
  continuous_tests,
  sapro_beta$tests
)

s4_plot_data <- guild_long |>
  mutate(
    guild_display = factor(
      label_guild(guild),
      levels = c("AMF", "EMF", "Saprotrophs", "Plant pathogens")
    ),
    species = factor(species, levels = selected_species)
  )

s4_annotations <- s4_tests |>
  mutate(
    guild_display = factor(
      label_guild(guild),
      levels = c("AMF", "EMF", "Saprotrophs", "Plant pathogens")
    ),
    label = paste0(
      "Tree species P", format_p(p_species),
      "\nSoil P", format_p(p_layer)
    ),
    species = factor(selected_species[1], levels = selected_species),
    y = Inf
  )

figS4 <- ggplot(s4_plot_data, aes(species, ra_percent, colour = layer)) +
  geom_boxplot(
    aes(group = interaction(species, layer)),
    position = position_dodge(width = 0.66),
    width = 0.54,
    outlier.shape = NA,
    fill = "white",
    linewidth = 0.32
  ) +
  geom_point(
    position = position_jitterdodge(jitter.width = 0.10, dodge.width = 0.66),
    size = 0.55,
    alpha = 0.48
  ) +
  geom_text(
    data = s4_annotations,
    aes(species, y, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.05,
    size = 2.15
  ) +
  facet_wrap(~guild_display, scales = "free_y", ncol = 2) +
  scale_colour_manual(
    values = c(Organic = "#3B8D5A", Mineral = "#888888"),
    name = "Soil"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.22))) +
  labs(
    title = "Tree-species variation in fungal functional-guild abundance",
    x = NULL,
    y = "Relative abundance (%)"
  ) +
  theme_nature(base_size = 7) +
  theme(
    axis.text.x = element_text(angle = 36, hjust = 1),
    legend.position = "bottom"
  )

print(s4_tests)
print(sapro_data_check)
print(sapro_beta$fit_ok)
print(figS4)
