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
  library(scales)
  library(stringr)
  library(grid)
  library(glmmTMB)
})

fct_rev <- function(f) {
  f <- factor(f)
  factor(f, levels = rev(levels(f)))
}

fct_reorder <- function(f, x, .fun = median, ...) {
  f_chr <- as.character(f)
  stats <- tapply(x, f_chr, function(z) .fun(z, na.rm = TRUE), simplify = TRUE)
  ordered_levels <- names(sort(stats, na.last = TRUE))
  factor(f_chr, levels = ordered_levels)
}



env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"

stopifnot(file.exists(env_file), file.exists(asv_file))

palette_main <- c(
  AM = "#2F9C95",
  ECM = "#C05A45",
  Mineral = "#637D99",
  Organic = "#9B7A3A",
  positive = "#2B6CB0",
  negative = "#B24745",
  neutral = "#7A7A7A"
)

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
      plot.subtitle = element_text(size = base_size - 0.3),
      panel.grid.major.y = element_line(linewidth = 0.15, colour = "#E8E8E8"),
      panel.grid.minor = element_blank()
    )
}
theme_set(theme_nature())


inv_logit <- function(x) 1 / (1 + exp(-x))
safe_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
safe_chr <- function(x) ifelse(is.na(x), "", as.character(x))

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

p_to_stars <- function(p, show_ns = FALSE) {
  out <- case_when(
    is.na(p) ~ "",
    p < 0.001 ~ "***",
    p < 0.01 ~ "**",
    p < 0.05 ~ "*",
    p < 0.1 ~ ".",
    show_ns ~ "ns",
    TRUE ~ ""
  )
  out
}

clean_tax_label <- function(x) {
  x <- ifelse(is.na(x) | x == "", "unclassified", x)
  x <- gsub("^[a-z]__", "", x)
  x <- gsub("_", " ", x)
  x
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



env <- read_excel(env_file, sheet = "Sheet2") |>
  as.data.frame()
names(env) <- make.names(names(env), unique = TRUE)

asv <- read.csv(asv_file, check.names = FALSE, stringsAsFactors = FALSE)
meta_cols <- names(asv)[1:26]
sample_cols <- names(asv)[-(1:26)]

if (!all(env$sample %in% sample_cols)) {
  stop("Some environmental samples are absent from the ASV table.")
}
if (!all(sample_cols %in% env$sample)) {
  stop("Some ASV sample columns are absent from the environmental table.")
}

abund <- as.matrix(asv[, sample_cols])
storage.mode(abund) <- "numeric"
abund[is.na(abund)] <- 0

env <- env |>
  mutate(
    tree_id = Species_abbreviation_tree_number,
    myc_type = factor(toupper(type), levels = c("AM", "ECM")),
    layer = factor(core_type, levels = c("Mineral", "Organic")),
    species = factor(species)
  )

primary <- safe_chr(asv$primary)
plant_capacity <- safe_chr(asv$Plant_pathogenic_capacity_template)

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

dat <- env |>
  left_join(guild_abund, by = "sample")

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
  mutate(
    guild = factor(guild, levels = guild_names),
    group = factor(paste(myc_type, layer, sep = " - "),
                   levels = c("AM - Mineral", "AM - Organic",
                              "ECM - Mineral", "ECM - Organic"))
  )

sample_design <- dat |>
  count(myc_type, layer, name = "n_samples")

guild_counts <- tibble(
  guild = guild_names,
  n_asv = vapply(guild_idx, sum, numeric(1)),
  mean_percent = vapply(guild_names, function(g) mean(dat[[g]]) * 100, numeric(1))
)


group_summary <- guild_long |>
  group_by(guild, myc_type, layer) |>
  summarise(
    n = n(),
    mean_percent = mean(ra_percent),
    median_percent = median(ra_percent),
    se_percent = sd(ra_percent) / sqrt(n()),
    .groups = "drop"
  )


exclude_env <- c("sample", "Species_abbreviation_tree_number", "core_type",
                 "species", "type", "material", "tree_id", "myc_type", "layer",
                 guild_names)
candidate_env <- setdiff(names(dat), exclude_env)
env_numeric <- as.data.frame(lapply(dat[candidate_env], safe_num))
miss_rate <- vapply(env_numeric, function(x) mean(is.na(x)), numeric(1))

selected_patterns <- c(
  "^mean_vwc$", "^mean_orp$", "^mean_st$",
  "mcra_probe_loose", "mmox_loose", "pmoa_loose",
  "X16S_per_ul", "ITS_per_ul",
  "CH4_int", "CO2_int", "N2O_int", "O2_int"
)
selected_env <- unique(unlist(lapply(selected_patterns, grep, names(env_numeric),
                                     value = TRUE)))
selected_env <- selected_env[miss_rate[selected_env] < 0.35]
selected_env <- selected_env[vapply(env_numeric[selected_env], function(x) {
  length(unique(x[!is.na(x)])) >= 5
}, logical(1))]

dat[selected_env] <- env_numeric[selected_env]

pretty_env_label <- function(v) {
  case_when(
    v == "mean_vwc" ~ "Water content",
    v == "mean_orp" ~ "Redox potential",
    v == "mean_st" ~ "Soil temperature",
    grepl("mcra_probe_loose", v) ~ "mcrA abundance",
    grepl("mmox_loose", v) ~ "mmoX abundance",
    grepl("pmoa_loose", v) ~ "pmoA abundance",
    grepl("X16S_per_ul", v) ~ "16S abundance",
    grepl("ITS_per_ul", v) ~ "ITS abundance",
    grepl("CH4_int", v) ~ "Internal CH4",
    grepl("CO2_int", v) ~ "Internal CO2",
    grepl("N2O_int", v) ~ "Internal N2O",
    grepl("O2_int", v) ~ "Internal O2",
    TRUE ~ v
  )
}

env_for_join <- dat |>
  select(sample, all_of(selected_env))

for (v in selected_env) {
  x <- env_for_join[[v]]
  if (!grepl("^mean_", v) && min(x, na.rm = TRUE) >= 0) {
    env_for_join[[v]] <- log10(x + 1)
  }
}

env_long <- guild_long |>
  select(sample, tree_id, species, myc_type, layer, guild, ra) |>
  mutate(detected = ra > 0) |>
  left_join(env_for_join, by = "sample")

lrt_result <- function(reduced, full) {
  cmp <- suppressWarnings(anova(reduced, full))
  p_col <- grep("Pr\\(>Chisq\\)", names(cmp), value = TRUE)
  p <- if (length(p_col) == 0 || nrow(cmp) < 2) NA_real_ else cmp[[p_col[1]]][2]
  lr <- 2 * (as.numeric(logLik(full)) - as.numeric(logLik(reduced)))
  list(p = as.numeric(p), lr = max(lr, 0))
}

model_control <- glmmTMBControl(
  optCtrl = list(iter.max = 10000, eval.max = 10000)
)
environment_diagnostics <- list()
record_environment_fit <- function(fit, guild, component, variables, stage) {
  environment_diagnostics[[length(environment_diagnostics) + 1L]] <<- data.frame(
    guild=guild, response=component, variables=paste(variables,collapse=';'), stage=stage,
    n=if(is.null(fit)) NA_integer_ else nobs(fit),
    convergence=if(is.null(fit)) NA_integer_ else fit$fit$convergence,
    pdHess=if(is.null(fit)) FALSE else isTRUE(fit$sdr$pdHess))
}


fit_environment_component <- function(d, guild, component, variables) {
  keep_cols <- c(
    "ra", "detected", "species", "tree_id", "myc_type", "layer", variables
  )
  d <- d |>
    select(all_of(keep_cols)) |>
    filter(if_all(all_of(variables), ~is.finite(.x) & !is.na(.x)))

  if (grepl("^AMF positive abundance", component)) d <- filter(d, ra > 0)
  if (nrow(d) < 20) return(NULL)

  for (v in variables) {
    if (length(unique(d[[v]])) < 5 || sd(d[[v]], na.rm = TRUE) == 0) return(NULL)
    d[[v]] <- as.numeric(scale(d[[v]]))
  }

  rhs_base <- "myc_type * layer"
  rhs_full <- paste(rhs_base, paste(variables, collapse = " + "), sep = " + ")
  random_rhs <- " + (1|species) + (1|tree_id)"

  if (grepl("^AMF detection", component)) {
    weak_prior <- data.frame(prior = "normal(0,2.5)", class = "fixef")
    fit_one <- function(rhs) glmmTMB(
      as.formula(paste0("detected ~ ", rhs, random_rhs)),
      data = d, family = binomial, control = model_control,
      priors = weak_prior
    )
  } else if (grepl("^AMF positive abundance", component)) {
    d <- mutate(d, ra_model = pmin(ra, 1 - 1e-8))
    weak_prior <- data.frame(prior = "normal(0,2.5)", class = "fixef")
    fit_one <- function(rhs) glmmTMB(
      as.formula(paste0("ra_model ~ ", rhs, random_rhs)),
      data = d, family = beta_family(link = "logit"), control = model_control,
      priors = weak_prior
    )
  } else if (guild == "Saprotrophs") {
    if (any(!is.finite(d$ra) | d$ra <= 0 | d$ra >= 1)) {
      stop("Saprotroph beta model requires proportions strictly between 0 and 1.")
    }
    d <- mutate(d, ra_model = pmin(ra, 1 - 1e-8))
    fit_one <- function(rhs) glmmTMB(
      as.formula(paste0("ra_model ~ ", rhs, random_rhs)),
      data = d, family = beta_family(link = "logit"), control = model_control
    )
  } else {
    d <- mutate(d, ra_model = pmin(ra, 1 - 1e-8))
    fit_one <- function(rhs) glmmTMB(
      as.formula(paste0("ra_model ~ ", rhs, random_rhs)),
      ziformula = as.formula(paste0("~", rhs)),
      data = d, family = beta_family(link = "logit"), control = model_control
    )
  }


  if (grepl("^AMF", component)) {
    base_fit <- suppressWarnings(tryCatch(fit_one(rhs_base), error = function(e) NULL))
    full_fit <- suppressWarnings(tryCatch(fit_one(rhs_full), error = function(e) NULL))
    record_environment_fit(base_fit, guild, component, variables, 'base')
    record_environment_fit(full_fit, guild, component, variables, 'full')
    if (is.null(base_fit) || is.null(full_fit) ||
        base_fit$fit$convergence != 0L || full_fit$fit$convergence != 0L ||
        !isTRUE(base_fit$sdr$pdHess) || !isTRUE(full_fit$sdr$pdHess)) {
      return(list(n=nrow(d),p=NA_real_,lr=NA_real_,likelihood_r2=NA_real_,
        coefficients=setNames(rep(NA_real_,length(variables)),variables),
        diagnostic_pass=FALSE))
    }
    lr <- max(
      2 * (as.numeric(logLik(full_fit)) - as.numeric(logLik(base_fit))),
      0
    )
    return(list(
      n = nrow(d), p = NA_real_, lr = lr,
      likelihood_r2 = 1 - exp(-lr / nrow(d)),
      coefficients = fixef(full_fit)$cond, diagnostic_pass=TRUE
    ))
  }

  base_fit <- suppressWarnings(tryCatch(fit_one(rhs_base), error = function(e) NULL))
  full_fit <- suppressWarnings(tryCatch(fit_one(rhs_full), error = function(e) NULL))
  record_environment_fit(base_fit, guild, component, variables, 'base')
  record_environment_fit(full_fit, guild, component, variables, 'full')
  if (is.null(base_fit) || is.null(full_fit)) return(NULL)
  if (base_fit$fit$convergence != 0 || full_fit$fit$convergence != 0 ||
      !isTRUE(base_fit$sdr$pdHess) || !isTRUE(full_fit$sdr$pdHess)) {
    stop(paste("Model failed convergence/Hessian checks:", guild, paste(variables, collapse = ", ")))
  }

  cmp <- lrt_result(base_fit, full_fit)
  list(
    n = nrow(d),
    p = cmp$p,
    lr = cmp$lr,
    likelihood_r2 = 1 - exp(-cmp$lr / nrow(d)),
    coefficients = fixef(full_fit)$cond, diagnostic_pass=TRUE
  )
}

response_spec <- bind_rows(
  tibble(
    guild = "AMF",
    response = c(
      "AMF detection (exploratory)",
      "AMF positive abundance (exploratory)"
    )
  ),
  tibble(
    guild = setdiff(guild_names, "AMF"),
    response = paste(label_guild(setdiff(guild_names, "AMF")), "relative ITS abundance")
  )
)

environment_effects <- bind_rows(lapply(seq_len(nrow(response_spec)), function(i) {
  g <- response_spec$guild[i]
  response_name <- response_spec$response[i]
  bind_rows(lapply(selected_env, function(v) {
    d <- env_long |> filter(guild == g)
    fit <- fit_environment_component(d, g, response_name, v)
    if (is.null(fit)) return(tibble())
    tibble(
      guild = g,
      response = response_name,
      variable = v,
      variable_label = pretty_env_label(v),
      n = fit$n,
      standardized_effect = unname(fit$coefficients[v]),
      p_value = fit$p,
      diagnostic_pass = fit$diagnostic_pass
    )
  }))
})) |>
  group_by(response) |>
  mutate(p_adj = p.adjust(p_value, method = "BH")) |>
  ungroup()


top_env_tbl <- environment_effects |>
  filter(response != "AMF positive abundance (exploratory)") |>
  group_by(variable_label) |>
  summarise(max_abs = max(abs(standardized_effect), na.rm = TRUE), .groups = "drop") |>
  arrange(desc(max_abs))
top_env <- top_env_tbl |>
  slice_head(n = min(10, nrow(top_env_tbl))) |>
  pull(variable_label)

cor_plot_dat <- environment_effects |>
 
  filter(response != "AMF positive abundance (exploratory)") |>
  filter(variable_label %in% top_env) |>
  mutate(
    variable_label = fct_reorder(variable_label, abs(standardized_effect), .fun = max),
    star = case_when(
      p_adj < 0.001 ~ "***",
      p_adj < 0.01 ~ "**",
      p_adj < 0.05 ~ "*",
      TRUE ~ ""
    )
  )

effect_limit <- max(abs(cor_plot_dat$standardized_effect), na.rm = TRUE)

p5a <- ggplot(
  cor_plot_dat,
  aes(response, fct_rev(variable_label), fill = standardized_effect)
) +
  geom_tile(colour = "white", linewidth = 0.25) +
  geom_text(aes(label = star), size = 2.5) +
  scale_fill_gradient2(low = "#37659B", mid = "white", high = "#B24745",
                       midpoint = 0, limits = c(-effect_limit, effect_limit),
                       oob = squish,
                       name = "Effect size") +
  labs(x = NULL, y = NULL) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))

env_domain_tbl <- tibble(variable = selected_env) |>
  mutate(
    variable_label = pretty_env_label(variable),
    domain = case_when(
      variable %in% c("mean_vwc", "mean_orp", "mean_st") ~ "Soil microclimate",
      grepl("mcra_probe_loose|mmox_loose|pmoa_loose", variable) ~ "Methane-cycle genes",
      grepl("X16S_per_ul|ITS_per_ul", variable) ~ "Microbial biomass",
      grepl("CH4_int|CO2_int|N2O_int|O2_int", variable) ~ "Gas environment",
      TRUE ~ "Other"
    )
  )

domain_r2 <- bind_rows(lapply(seq_len(nrow(response_spec)), function(i) {
  g <- response_spec$guild[i]
  response_name <- response_spec$response[i]
 
  if (g == "AMF" && grepl("positive abundance", response_name)) return(tibble())
  bind_rows(lapply(unique(env_domain_tbl$domain), function(dom) {
    vars <- env_domain_tbl |>
      filter(domain == dom) |>
      pull(variable)
    d <- env_long |> filter(guild == g)
    vars <- vars[vapply(d[vars], function(x) {
      length(unique(x[is.finite(x) & !is.na(x)])) >= 5
    }, logical(1))]
    if (length(vars) == 0) return(tibble())
    fit <- fit_environment_component(d, g, response_name, vars)
    if (is.null(fit)) return(tibble())
    tibble(
      guild = g,
      response = response_name,
      domain = dom,
      n = fit$n,
      n_variables = length(vars),
      incremental_likelihood_r2 = fit$likelihood_r2,
      p_value = fit$p,
      diagnostic_pass = fit$diagnostic_pass
    )
  }))
})) |>
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    significance = case_when(
      guild == "AMF" ~ "Exploratory",
      !is.na(p_adj) & p_adj < 0.05 ~ "Significant",
      TRUE ~ "Not significant"
    ),
    domain = factor(domain, levels = c("Soil microclimate", "Methane-cycle genes",
                                       "Microbial biomass", "Gas environment",
                                       "Other"))
  )


domain_r2_xmax <- max(domain_r2$incremental_likelihood_r2, na.rm = TRUE)

domain_plot_dat <- domain_r2 |>
  filter(is.finite(incremental_likelihood_r2))

p5b <- ggplot(domain_plot_dat,
              aes(incremental_likelihood_r2, fct_rev(response),
                  colour = domain)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "#A0A0A0") +
  geom_point(aes(shape = significance), size = 2.2, stroke = 0.65) +
  facet_wrap(
    ~domain, ncol = 2,
    labeller = as_labeller(c(
      "Soil microclimate" = "Soil\nmicroclimate",
      "Methane-cycle genes" = "Methane-cycle\ngenes",
      "Microbial biomass" = "Microbial\nbiomass",
      "Gas environment" = "Gas\nenvironment"
    ))
  ) +
  scale_colour_manual(values = c("Soil microclimate" = "#637D99",
                                 "Methane-cycle genes" = "#B24745",
                                 "Microbial biomass" = "#2F9C95",
                                 "Gas environment" = "#9B7A3A",
                                 "Other" = "#7A7A7A"),
                      guide = "none") +
  scale_shape_manual(
    values = c(Significant = 16, `Not significant` = 1, Exploratory = 17),
    breaks = c("Significant", "Not significant", "Exploratory"),
    name = "Evidence"
  ) +
  scale_x_continuous(labels = label_number(accuracy = 0.01),
                     breaks = pretty_breaks(n = 3),
                     limits = c(-0.006, domain_r2_xmax * 1.16),
                     expand = expansion(mult = c(0, 0.02))) +
  coord_cartesian(clip = "off") +
  labs(x = "Incremental likelihood R2", y = NULL) +
  theme(
    strip.text = element_text(size = 5.6, lineheight = 0.9),
    axis.text.x = element_text(size = 5.2)
  )

environment_model_diagnostics <- bind_rows(environment_diagnostics)

fig5 <- (p5a | p5b) +
  plot_layout(widths = c(1, 1.05)) +
  plot_annotation(
    tag_levels = "a",
    caption = paste(
      "AMF-detection estimates in both panels are weakly regularized and descriptive;",
      "no AMF P values are reported because detections are sparse.",
      "Fits failing convergence or Hessian checks are omitted."
    )
  ) &
  theme(plot.tag = element_text(size = 8, face = "bold"))

print(fig5)
