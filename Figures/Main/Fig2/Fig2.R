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


set.seed(42)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(glmmTMB)
  library(lme4)
  library(scales)
})

source("scripts/analyses/model_checks.R", local = TRUE)

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

p_to_stars <- function(p) {
  case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    p < 0.10 ~ ".",
    TRUE ~ ""
  )
}

theme_fe <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.42),
      axis.ticks = element_line(linewidth = 0.38),
      panel.grid.major.y = element_line(colour = "#E7E7E7", linewidth = 0.28),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size + 0.3),
      plot.title = element_text(face = "bold"),
      plot.tag = element_text(face = "bold", size = base_size + 1.5),
      legend.title = element_text(face = "bold")
    )
}

host_colours <- c(AM = "#2F9C95", ECM = "#C65A43")
effect_colours <- c(Positive = "#2B6CB0", Negative = "#B24745")
guild_order <- c("AMF", "EMF", "Plant_pathogens", "Saprotrophs")
guild_labels <- c(
  AMF = "AMF positive abundance",
  EMF = "EMF",
  Plant_pathogens = "Plant pathogens",
  Saprotrophs = "Saprotrophs"
)


env <- read_excel(env_file, sheet = "Sheet2") |> as.data.frame()
asv <- read.csv(asv_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_cols <- names(asv)[-(1:26)]

if (!setequal(env$sample, sample_cols)) {
  stop("Sample IDs differ between evn-146.xlsx and ASV_troph_RA-146.csv.")
}

abund <- t(as.matrix(asv[, sample_cols, drop = FALSE]))
storage.mode(abund) <- "numeric"
abund[is.na(abund)] <- 0
sample_totals <- rowSums(abund)
if (any(sample_totals <= 0)) stop("At least one sample has zero total abundance.")
abund <- abund / sample_totals

env <- env |>
  mutate(
    sample = as.character(sample),
    tree_id = factor(Species_abbreviation_tree_number),
    species = factor(species),
    myc_type = factor(toupper(type), levels = c("AM", "ECM")),
    layer = factor(core_type, levels = c("Mineral", "Organic"))
  ) |>
  slice(match(rownames(abund), sample))

primary <- ifelse(is.na(asv$primary), "", as.character(asv$primary))
guild_idx <- list(
  AMF = primary == "arbuscular_mycorrhizal",
  EMF = primary == "ectomycorrhizal",
  Plant_pathogens = primary == "plant_pathogen",
  Saprotrophs = grepl("saprotroph", primary, ignore.case = TRUE)
)

guild_ra <- as.data.frame(lapply(guild_idx, function(idx) {
  rowSums(abund[, idx, drop = FALSE])
}))
guild_ra$sample <- rownames(abund)
dat <- env |> left_join(guild_ra, by = "sample")

paired_ids <- dat |>
  distinct(tree_id, layer) |>
  count(tree_id, name = "n_layers") |>
  filter(n_layers == 2) |>
  pull(tree_id)

paired_dat <- dat |> filter(tree_id %in% paired_ids)
paired_long <- paired_dat |>
  select(sample, tree_id, species, myc_type, layer, all_of(guild_order)) |>
  pivot_longer(all_of(guild_order), names_to = "guild", values_to = "ra") |>
  mutate(guild = factor(guild, levels = guild_order))


lrt_p <- function(reduced, full) {
  checked_lrt_p(reduced, full)
}

fit_positive_beta <- function(d, guild) {
  d <- d |>
    filter(ra > 0) |>
    mutate(ra_model = pmin(ra, 1 - 1e-8))
  ctrl <- glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))
  fit <- function(rhs) glmmTMB(
    as.formula(paste0("ra_model ~ ", rhs, " + (1|species) + (1|tree_id)")),
    data = d, family = beta_family(link = "logit"), control = ctrl
  )
  full <- fit("myc_type * layer")
  additive <- fit("myc_type + layer")
  no_host <- fit("layer")
  no_soil <- fit("myc_type")
  list(
    guild = guild,
    data = d,
    full = full,
    tests = tibble(
      guild = guild,
      component = "Positive-only abundance",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_host_soil = lrt_p(additive, full)
    )
  )
}

fit_zero_inflated_beta <- function(d, guild) {
  d <- d |> mutate(ra_model = pmin(ra, 1 - 1e-8))
  ctrl <- glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))
  fit <- function(rhs) glmmTMB(
    as.formula(paste0("ra_model ~ ", rhs, " + (1|species) + (1|tree_id)")),
    ziformula = as.formula(paste0("~", rhs)),
    data = d, family = beta_family(link = "logit"), control = ctrl
  )
  full <- fit("myc_type * layer")
  additive <- fit("myc_type + layer")
  no_host <- fit("layer")
  no_soil <- fit("myc_type")
  list(
    guild = guild,
    data = d,
    full = full,
    tests = tibble(
      guild = guild,
      component = "Zero-inflated abundance distribution",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_host_soil = lrt_p(additive, full)
    )
  )
}

fit_ordinary_beta <- function(d, guild) {
  if (any(d$ra <= 0, na.rm = TRUE)) {
    stop("Ordinary beta model requires positive saprotroph proportions.")
  }
  d <- d |> mutate(ra_model = pmin(ra, 1 - 1e-8))
  ctrl <- glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))
  fit <- function(rhs) glmmTMB(
    as.formula(paste0("ra_model ~ ", rhs, " + (1|species) + (1|tree_id)")),
    data = d, family = beta_family(link = "logit"), control = ctrl
  )
  full <- fit("myc_type * layer")
  additive <- fit("myc_type + layer")
  no_host <- fit("layer")
  no_soil <- fit("myc_type")
  list(
    guild = guild,
    data = d,
    full = full,
    tests = tibble(
      guild = guild,
      component = "Ordinary beta abundance distribution",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_host_soil = lrt_p(additive, full)
    )
  )
}

conditional_contrasts <- function(model, guild) {
  cells <- tibble(
    myc_type = factor(c("AM", "AM", "ECM", "ECM"), levels = c("AM", "ECM")),
    layer = factor(c("Mineral", "Organic", "Mineral", "Organic"),
                   levels = c("Mineral", "Organic")),
    cell = c("AM_Mineral", "AM_Organic", "ECM_Mineral", "ECM_Organic")
  )
  X <- model.matrix(~ myc_type * layer, data = cells)
  beta <- fixef(model)$cond
  V <- as.matrix(vcov(model)$cond)
  X <- X[, names(beta), drop = FALSE]
  rownames(X) <- cells$cell

  definitions <- list(
    "Organic-Mineral in AM" = X["AM_Organic", ] - X["AM_Mineral", ],
    "Organic-Mineral in ECM" = X["ECM_Organic", ] - X["ECM_Mineral", ],
    "Difference in layer shift" =
      (X["ECM_Organic", ] - X["ECM_Mineral", ]) -
      (X["AM_Organic", ] - X["AM_Mineral", ])
  )

  bind_rows(lapply(names(definitions), function(label) {
    L <- matrix(definitions[[label]], nrow = 1)
    estimate <- as.numeric(L %*% beta)
    se <- sqrt(as.numeric(L %*% V %*% t(L)))
    statistic <- estimate / se
    tibble(
      guild = guild,
      contrast = label,
      estimate = estimate,
      std_error = se,
      conf_low = estimate - 1.96 * se,
      conf_high = estimate + 1.96 * se,
      p_value = 2 * pnorm(abs(statistic), lower.tail = FALSE)
    )
  }))
}

# AMF abundance uses only trees positive in both horizons.
amf_pair_wide <- paired_dat |>
  select(tree_id, species, myc_type, layer, AMF) |>
  pivot_wider(names_from = layer, values_from = AMF) |>
  filter(Mineral > 0, Organic > 0)

amf_positive_long <- paired_dat |>
  filter(tree_id %in% amf_pair_wide$tree_id) |>
  transmute(tree_id, species, myc_type, layer, guild = "AMF", ra = AMF)

model_fits <- list()
model_fits$AMF <- fit_positive_beta(amf_positive_long, "AMF")
for (g in setdiff(guild_order, "AMF")) {
  d <- filter(paired_long, guild == g)
  model_fits[[g]] <- if (g == "Saprotrophs") {
    fit_ordinary_beta(d, g)
  } else {
    fit_zero_inflated_beta(d, g)
  }
}

model_tests <- bind_rows(lapply(model_fits, `[[`, "tests"))
contrast_table <- bind_rows(lapply(model_fits, function(x) {
  conditional_contrasts(x$full, x$guild)
})) |>
  mutate(
    guild = factor(guild, levels = guild_order),
    direction = ifelse(estimate >= 0, "Positive", "Negative"),
    significance = ifelse(p_value < 0.05, "Significant", "Not significant")
  )


amf_delta <- amf_pair_wide |>
  transmute(
    tree_id, species, myc_type, guild = "AMF",
    delta_percent = 100 * (Organic - Mineral)
  )

other_delta <- paired_dat |>
  select(tree_id, species, myc_type, layer, all_of(setdiff(guild_order, "AMF"))) |>
  pivot_longer(
    all_of(setdiff(guild_order, "AMF")),
    names_to = "guild", values_to = "ra"
  ) |>
  pivot_wider(names_from = layer, values_from = ra) |>
  mutate(delta_percent = 100 * (Organic - Mineral)) |>
  select(tree_id, species, myc_type, guild, delta_percent)

paired_shift <- bind_rows(amf_delta, other_delta) |>
  mutate(guild = factor(guild, levels = guild_order))

simple_effects <- contrast_table |>
  filter(contrast != "Difference in layer shift") |>
  mutate(
    myc_type = factor(
      ifelse(contrast == "Organic-Mineral in AM", "AM", "ECM"),
      levels = c("AM", "ECM")
    ),
    label = p_to_stars(p_value)
  )

star_positions <- paired_shift |>
  group_by(guild, myc_type) |>
  summarise(
    y_max = max(delta_percent, na.rm = TRUE),
    y_min = min(delta_percent, na.rm = TRUE),
    .groups = "drop"
  ) |>
  mutate(y = y_max + pmax(0.05, 0.08 * (y_max - y_min))) |>
  left_join(
    simple_effects |> select(guild, myc_type, label, p_value),
    by = c("guild", "myc_type")
  )

p2a <- ggplot(paired_shift, aes(myc_type, delta_percent, fill = myc_type)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "#777777") +
  geom_violin(width = 0.72, alpha = 0.22, colour = NA, trim = FALSE) +
  geom_boxplot(
    width = 0.22, outlier.shape = NA, linewidth = 0.35, alpha = 0.55
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0),
    size = 1.0, alpha = 0.58, colour = "#262626"
  ) +
  geom_text(
    data = star_positions,
    aes(myc_type, y, label = label),
    inherit.aes = FALSE, size = 2.2, colour = "#202020"
  ) +
  facet_wrap(
    ~guild, scales = "free_y", ncol = 2,
    labeller = labeller(guild = guild_labels)
  ) +
  scale_fill_manual(values = host_colours, name = "Tree strategy") +
  guides(fill = guide_legend(nrow = 1, byrow = TRUE)) +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.13))) +
  labs(x = NULL, y = "Organic - Mineral shift (% points)") +
  theme_fe(7) +
  theme(
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box.margin = margin(t = -3, r = 0, b = -3, l = 0)
  )


interaction_plot <- contrast_table |>
  filter(contrast == "Difference in layer shift") |>
  mutate(
    guild = factor(guild, levels = rev(guild_order)),
    p_label = paste0("P=", format_p(p_value))
  )

p2b <- ggplot(interaction_plot, aes(estimate, guild, colour = direction)) +
  geom_vline(xintercept = 0, linewidth = 0.3, colour = "#808080") +
  geom_errorbar(
    aes(xmin = conf_low, xmax = conf_high),
    orientation = "y", width = 0, linewidth = 0.5
  ) +
  geom_point(aes(shape = significance), size = 1.9, stroke = 0.65) +
  geom_text(
    aes(label = p_label), nudge_y = -0.18,
    size = 2.05, colour = "#333333"
  ) +
  scale_colour_manual(values = effect_colours, guide = "none") +
  scale_shape_manual(
    values = c(Significant = 16, `Not significant` = 1), name = "Point"
  ) +
  scale_y_discrete(labels = guild_labels) +
  scale_x_continuous(expand = expansion(mult = c(0.14, 0.16))) +
  labs(
    x = "ECM minus AM difference in layer shift\n(conditional logit scale)",
    y = NULL
  ) +
  theme_fe(7) +
  theme(legend.position = "right")


balance_source <- paired_long |>
  group_by(guild) |>
  mutate(
    eps = {
      positive <- ra[ra > 0]
      if (length(positive) == 0) 1e-8 else min(positive) / 2
    },
    logit_ra = qlogis(pmin(pmax(ra, eps), 1 - eps))
  ) |>
  ungroup() |>
  select(tree_id, species, myc_type, guild, layer, logit_ra) |>
  pivot_wider(names_from = layer, values_from = logit_ra) |>
  mutate(delta_logit = Organic - Mineral) |>
  select(tree_id, species, myc_type, guild, delta_logit) |>
  pivot_wider(names_from = guild, values_from = delta_logit)

balance_index <- balance_source |>
  mutate(
    pathogen_release_vs_EMF = Plant_pathogens - EMF,
    saprotroph_release_vs_EMF = Saprotrophs - EMF,
    pathogen_release_vs_AMF = Plant_pathogens - AMF,
    saprotroph_release_vs_AMF = Saprotrophs - AMF
  ) |>
  pivot_longer(
    c(
      pathogen_release_vs_EMF, saprotroph_release_vs_EMF,
      pathogen_release_vs_AMF, saprotroph_release_vs_AMF
    ),
    names_to = "index", values_to = "value"
  ) |>
  mutate(
    index = recode(
      index,
      pathogen_release_vs_EMF = "Pathogen release relative to EMF",
      saprotroph_release_vs_EMF = "Saprotrophs release relative to EMF",
      pathogen_release_vs_AMF = "Pathogen release relative to AMF",
      saprotroph_release_vs_AMF = "Saprotrophs release relative to AMF"
    ),
    index = factor(
      index,
      levels = c(
        "Pathogen release relative to EMF",
        "Saprotrophs release relative to EMF",
        "Pathogen release relative to AMF",
        "Saprotrophs release relative to AMF"
      )
    )
  )

fit_balance_host <- function(d) {
  ctrl <- lmerControl(optimizer = "bobyqa", check.conv.singular = "ignore")
  full <- try(
    lmer(value ~ myc_type + (1 | species), data = d, REML = FALSE, control = ctrl),
    silent = TRUE
  )
  reduced <- try(
    lmer(value ~ 1 + (1 | species), data = d, REML = FALSE, control = ctrl),
    silent = TRUE
  )
  if (!inherits(full, "try-error") && !inherits(reduced, "try-error")) {
    return(tibble(engine = "species-random LMM", p_value = lrt_p(reduced, full)))
  }
  warning('Species-random LMM failed; the host test is not estimable. No ordinary-LM fallback was used.')
  tibble(
    engine = "species-random LMM failed; not estimable",
    p_value = NA_real_
  )
}

balance_tests <- balance_index |>
  group_by(index) |>
  group_modify(~fit_balance_host(.x)) |>
  ungroup()

balance_ann <- balance_index |>
  group_by(index) |>
  summarise(
    y_max = max(value, na.rm = TRUE),
    y_min = min(value, na.rm = TRUE),
    .groups = "drop"
  ) |>
  left_join(balance_tests, by = "index") |>
  mutate(
    y_line = y_max + pmax(0.08, 0.08 * (y_max - y_min)),
    y_text = y_max + pmax(0.13, 0.14 * (y_max - y_min)),
    label = paste0("P=", format_p(p_value))
  )

p2c <- ggplot(balance_index, aes(myc_type, value, fill = myc_type)) +
  geom_hline(yintercept = 0, linewidth = 0.3, colour = "#777777") +
  geom_boxplot(
    width = 0.38, outlier.shape = NA, alpha = 0.58, linewidth = 0.35
  ) +
  geom_point(
    position = position_jitter(width = 0.08, height = 0),
    size = 1.0, alpha = 0.55, colour = "#262626"
  ) +
  geom_segment(
    data = balance_ann,
    aes(x = 1, xend = 2, y = y_line, yend = y_line),
    inherit.aes = FALSE, linewidth = 0.32, colour = "#303030"
  ) +
  geom_text(
    data = balance_ann,
    aes(x = 2, y = y_text, label = label),
    inherit.aes = FALSE, hjust = 1, size = 2.05, colour = "#303030"
  ) +
  facet_wrap(~index, scales = "free_y", ncol = 2) +
  scale_fill_manual(values = host_colours, guide = "none") +
  scale_y_continuous(expand = expansion(mult = c(0.07, 0.18))) +
  labs(x = "Tree strategy", y = "Organic - Mineral balance shift") +
  theme_fe(7)

# Three top-level plot objects produce exactly the original a-b-c layout.
top_row <- (p2a | p2b) + plot_layout(widths = c(1.35, 1))
figure2 <- top_row / p2c +
  plot_layout(heights = c(1.03, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 8.5))

print(figure2)
cat("\nFigure 2 abundance-model tests (raw P values):\n")
print(model_tests)
cat("\nFigure 2 simple Soil and Host x Soil contrasts (raw P values):\n")
print(contrast_table)
cat("\nFigure 2 functional-balance Host tests (raw P values):\n")
print(balance_tests)
