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
  library(scales)
})

source("scripts/analyses/model_checks.R", local = TRUE)

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "=NA", ifelse(p < 0.001, "<0.001", sprintf("=%.3f", p)))
}

theme_fe <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.45),
      axis.ticks = element_line(linewidth = 0.4),
      panel.grid.major.y = element_line(colour = "#E7E7E7", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size + 1),
      plot.title = element_text(face = "bold"),
      plot.tag = element_text(face = "bold", size = base_size + 2),
      legend.title = element_text(face = "bold")
    )
}

host_colours <- c(AM = "#2F9C95", ECM = "#C65A43")
guild_labels <- c(
  AMF = "AMF",
  EMF = "EMF",
  Saprotrophs = "Saprotrophs",
  Plant_pathogens = "Plant pathogens"
)



env <- read_excel(env_file, sheet = "Sheet2") |> as.data.frame()
asv <- read.csv(asv_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_cols <- names(asv)[-(1:26)]

if (!setequal(env$sample, sample_cols)) {
  stop("Sample IDs differ between evn-146.xlsx and ASV_troph_RA-146.csv.")
}

abund <- t(as.matrix(asv[sample_cols]))
storage.mode(abund) <- "numeric"
abund[is.na(abund)] <- 0
abund <- abund / rowSums(abund)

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
  Saprotrophs = grepl("saprotroph", primary, ignore.case = TRUE),
  Plant_pathogens = primary == "plant_pathogen"
)

guild_ra <- as.data.frame(lapply(guild_idx, function(idx) {
  rowSums(abund[seq_len(nrow(abund)), idx, drop = FALSE])
}))
guild_ra$sample <- rownames(abund)

dat <- env |> left_join(guild_ra, by = "sample")
guild_long <- dat |>
  select(sample, tree_id, species, myc_type, layer, all_of(names(guild_idx))) |>
  pivot_longer(all_of(names(guild_idx)), names_to = "guild", values_to = "ra") |>
  mutate(
    guild = factor(guild, levels = names(guild_idx)),
    detected = ra > 0
  )



lrt_p <- function(reduced, full) {
  checked_lrt_p(reduced, full)
}

fit_detection_models <- function(d) {
  ctrl <- glmmTMBControl(optCtrl = list(iter.max = 10000, eval.max = 10000))
  fit <- function(rhs) glmmTMB(
    as.formula(paste0("detected ~ ", rhs, " + (1|species) + (1|tree_id)")),
    data = d, family = binomial, control = ctrl
  )
  full <- fit("myc_type * layer")
  additive <- fit("myc_type + layer")
  no_host <- fit("layer")
  no_soil <- fit("myc_type")
  tibble(
    component = "Detection prevalence",
    p_host = lrt_p(no_host, additive),
    p_soil = lrt_p(no_soil, additive),
    p_interaction = lrt_p(additive, full)
  ) |> mutate(model = list(full))
}

fit_positive_beta_models <- function(d) {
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
    data = d,
    full = full,
    tests = tibble(
      component = "Positive-only abundance",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_interaction = lrt_p(additive, full)
    )
  )
}

fit_zero_inflated_beta <- function(d) {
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
    data = d,
    full = full,
    tests = tibble(
      component = "Zero-inflated abundance distribution",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_interaction = lrt_p(additive, full)
    )
  )
}

fit_saprotroph_beta <- function(d) {
  if (any(d$ra <= 0 | d$ra >= 1, na.rm = TRUE)) {
    stop("Saprotroph beta model requires all observations to be strictly between 0 and 1.")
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
    data = d,
    full = full,
    tests = tibble(
      component = "Beta abundance distribution",
      p_host = lrt_p(no_host, additive),
      p_soil = lrt_p(no_soil, additive),
      p_interaction = lrt_p(additive, full)
    )
  )
}

prediction_grid <- function(model, model_data, guild, component) {
  newdat <- expand.grid(
    myc_type = factor(c("AM", "ECM"), levels = c("AM", "ECM")),
    layer = factor(c("Mineral", "Organic"), levels = c("Mineral", "Organic"))
  )
  newdat$species <- factor(levels(model_data$species)[1], levels = levels(model_data$species))
  newdat$tree_id <- factor(levels(model_data$tree_id)[1], levels = levels(model_data$tree_id))
  # Beta-model predictions use the logit scale directly; zero-inflated
  # predictions use the marginal response scale.
  if (component %in% c("Positive-only abundance", "Beta abundance distribution")) {
    pr_link <- predict(
      model, newdata = newdat, type = "link", se.fit = TRUE,
      re.form = NA, allow.new.levels = TRUE
    )
    estimate <- plogis(pr_link$fit)
    low <- plogis(pr_link$fit - 1.96 * pr_link$se.fit)
    high <- plogis(pr_link$fit + 1.96 * pr_link$se.fit)
  } else {
    pr <- predict(
      model, newdata = newdat, type = "response", se.fit = TRUE,
      re.form = NA, allow.new.levels = TRUE
    )
    estimate <- pmin(pmax(pr$fit, 1e-8), 1 - 1e-8)
    eta <- qlogis(estimate)
    se_eta <- pr$se.fit / (estimate * (1 - estimate))
    low <- plogis(eta - 1.96 * se_eta)
    high <- plogis(eta + 1.96 * se_eta)
  }
  newdat |>
    mutate(
      guild = guild,
      component = component,
      estimate = estimate,
      low = low,
      high = high
    )
}


conditional_contrasts <- function(model, guild) {
  newdat <- tibble(
    myc_type = factor(c("AM", "AM", "ECM", "ECM"), levels = c("AM", "ECM")),
    layer = factor(c("Mineral", "Organic", "Mineral", "Organic"),
                   levels = c("Mineral", "Organic")),
    cell = c("AM_Mineral", "AM_Organic", "ECM_Mineral", "ECM_Organic")
  )
  X <- model.matrix(~ myc_type * layer, data = newdat)
  beta <- fixef(model)$cond
  V <- as.matrix(vcov(model)$cond)
  X <- X[seq_len(nrow(X)), names(beta), drop = FALSE]
  rownames(X) <- newdat$cell
  definitions <- list(
    "ECM-AM in Mineral" = X["ECM_Mineral", ] - X["AM_Mineral", ],
    "ECM-AM in Organic" = X["ECM_Organic", ] - X["AM_Organic", ],
    "Organic-Mineral in AM" = X["AM_Organic", ] - X["AM_Mineral", ],
    "Organic-Mineral in ECM" = X["ECM_Organic", ] - X["ECM_Mineral", ],
    "Difference in layer shift" =
      (X["ECM_Organic", ] - X["ECM_Mineral", ]) -
      (X["AM_Organic", ] - X["AM_Mineral", ])
  )
  bind_rows(lapply(names(definitions), function(contrast_name) {
    L <- matrix(definitions[[contrast_name]], nrow = 1)
    estimate <- as.numeric(L %*% beta)
    se <- sqrt(as.numeric(L %*% V %*% t(L)))
    statistic <- estimate / se
    tibble(
      guild = guild,
      contrast = contrast_name,
      estimate = estimate,
      std_error = se,
      conf_low = estimate - 1.96 * se,
      conf_high = estimate + 1.96 * se,
      p_value = 2 * pnorm(abs(statistic), lower.tail = FALSE)
    )
  }))
}



amf_dat <- guild_long |> filter(guild == "AMF")
amf_detection <- fit_detection_models(amf_dat)
amf_positive <- fit_positive_beta_models(amf_dat)

model_results <- list(AMF = amf_positive)
for (g in setdiff(names(guild_idx), "AMF")) {
  d <- guild_long |> filter(guild == g)
  model_results[[g]] <- if (g == "Saprotrophs") {
    fit_saprotroph_beta(d)
  } else {
    fit_zero_inflated_beta(d)
  }
}

test_table <- bind_rows(
  amf_detection |> select(-model),
  amf_positive$tests,
  bind_rows(lapply(setdiff(names(guild_idx), "AMF"), function(g) {
    model_results[[g]]$tests |> mutate(guild = g, .before = 1)
  }))
) |>
  mutate(guild = ifelse(is.na(guild), "AMF", guild)) |>
  select(guild, component, p_host, p_soil, p_interaction)

prediction_table <- bind_rows(
  prediction_grid(
    amf_positive$full, amf_positive$data, "AMF", "Positive-only abundance"
  ),
  bind_rows(lapply(setdiff(names(guild_idx), "AMF"), function(g) {
    prediction_grid(
      model_results[[g]]$full, model_results[[g]]$data, g,
      model_results[[g]]$tests$component[[1]]
    )
  }))
) |>
  mutate(guild = factor(guild, levels = names(guild_idx)))

contrast_table <- bind_rows(
  conditional_contrasts(amf_positive$full, "AMF"),
  bind_rows(lapply(setdiff(names(guild_idx), "AMF"), function(g) {
    conditional_contrasts(model_results[[g]]$full, g)
  }))
) |>
  mutate(
    guild = factor(
      guild,
      levels = c("AMF", "EMF", "Plant_pathogens", "Saprotrophs")
    ),
    contrast = factor(
      contrast,
      levels = c(
        "ECM-AM in Mineral",
        "ECM-AM in Organic",
        "Organic-Mineral in AM",
        "Organic-Mineral in ECM",
        "Difference in layer shift"
      )
    ),
    direction = ifelse(estimate >= 0, "Positive", "Negative"),
    significance = ifelse(p_value < 0.05, "Significant", "Not significant")
  )



p_contrasts <- ggplot(
  contrast_table,
  aes(estimate, factor(guild, levels = rev(levels(guild))), colour = direction)
) +
  geom_vline(xintercept = 0, colour = "#8A8A8A", linewidth = 0.35) +
  geom_errorbar(
    aes(xmin = conf_low, xmax = conf_high),
    orientation = "y", width = 0, linewidth = 0.42
  ) +
  geom_point(aes(shape = significance), size = 1.9, stroke = 0.65) +
  facet_wrap(~contrast, ncol = 1, scales = "free_x") +
  scale_colour_manual(
    values = c(Positive = "#2B6CB0", Negative = "#B24745"),
    name = "Contrast direction",
    breaks = c("Positive", "Negative")
  ) +
  scale_shape_manual(
    values = c(Significant = 16, `Not significant` = 1), name = "Point"
  ) +
  guides(colour = guide_legend(
    override.aes = list(shape = 16, linetype = 0)
  )) +
  scale_y_discrete(labels = guild_labels) +
  labs(
    x = "Conditional fixed effect (logit scale)", y = NULL,
    title = "Planned Host and Soil contrasts"
  ) +
  theme_fe(7.0) +
  theme(
    legend.position = "right",
    panel.spacing.y = grid::unit(0.35, "lines"),
    strip.text = element_text(face = "bold", size = 6.8)
  )



annotation_table <- bind_rows(lapply(names(guild_idx), function(g) {
  rows <- filter(test_table, guild == g)
  label <- if (g == "AMF") {
    pos <- filter(rows, component == "Positive-only abundance")
    paste0(
      "Host P", format_p(pos$p_host),
      "\nSoil P", format_p(pos$p_soil),
      "\nHost × Soil P", format_p(pos$p_interaction)
    )
  } else {
    z <- slice(rows, 1)
    paste0(
      "Host P", format_p(z$p_host),
      "\nSoil P", format_p(z$p_soil),
      "\nHost × Soil P", format_p(z$p_interaction)
    )
  }
  tibble(guild = g, label = label)
}))

make_abundance_panel <- function(g) {
  label <- filter(annotation_table, guild == g)$label
  ggplot(
    filter(prediction_table, guild == g),
    aes(layer, estimate, colour = myc_type, group = myc_type)
  ) +
    geom_line(linewidth = 0.50) +
    geom_errorbar(aes(ymin = low, ymax = high), width = 0.05, linewidth = 0.32) +
    geom_point(size = 1.8) +
    scale_colour_manual(
      values = host_colours, name = "Tree strategy",
      guide = guide_legend(override.aes = list(shape = 16, linetype = 0))
    ) +
    scale_y_continuous(
      labels = percent_format(accuracy = if (g == "AMF") 0.01 else 0.1),
      breaks = breaks_pretty(n = 3),
      expand = expansion(mult = c(0.05, 0.16))
    ) +
    labs(
      x = "Soil horizon", y = "Modelled relative abundance",
      title = ifelse(g == "AMF", "AMF positive abundance", guild_labels[g]),
      subtitle = label
    ) +
    theme_fe(6.8) +
    theme(plot.subtitle = element_text(size = 5.3, lineheight = 0.92))
}

abundance_grid <- wrap_plots(
  lapply(names(guild_idx), make_abundance_panel),
  ncol = 2, guides = "collect"
) & theme(legend.position = "right")

panel_a <- p_contrasts
panel_b <- wrap_elements(full = abundance_grid)
figure1_bc <- (panel_a | panel_b) +
  plot_layout(widths = c(1, 1.25)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(face = "bold", size = 9.5))

print(figure1_bc)
cat("\nFigure 1 statistical tests (raw P values):\n")
print(test_table)
cat("\nFigure 1 planned conditional contrasts (raw P values):\n")
print(contrast_table)

