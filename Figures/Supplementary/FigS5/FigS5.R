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
})

# Lightweight replacements for the two forcats helpers used below.
# This avoids requiring the forcats package on your computer.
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


trait_abundance <- function(idx, trait, module, top_n = 8) {
  trait <- safe_chr(trait)
  idx2 <- idx & trait != "" & trait != "unknown"
  if (sum(idx2) == 0) return(tibble())
  traits <- sort(unique(trait[idx2]))
  overall <- vapply(traits, function(tv) {
    mean(colSums(abund[idx2 & trait == tv, , drop = FALSE])) * 100
  }, numeric(1))
  top_traits <- names(sort(overall, decreasing = TRUE))[seq_len(min(top_n, length(overall)))]
  mat <- do.call(cbind, lapply(top_traits, function(tv) {
    colSums(abund[idx2 & trait == tv, , drop = FALSE], na.rm = TRUE)
  }))
  colnames(mat) <- top_traits
  as.data.frame(mat) |>
    mutate(sample = sample_cols) |>
    pivot_longer(-sample, names_to = "trait", values_to = "ra") |>
    mutate(module = module)
}

sap_trait <- ifelse(grepl("saprotroph", primary, ignore.case = TRUE), primary, "")
amf_trait <- ifelse(primary == "arbuscular_mycorrhizal",
                    "arbuscular_mycorrhizal", "")
path_trait <- plant_capacity
path_trait[path_trait == "" & guild_idx$Plant_pathogens] <- "plant_pathogen_unclassified"

trait_long <- bind_rows(
  trait_abundance(guild_idx$AMF, amf_trait,
                  "AMF subtype", top_n = 1),
  trait_abundance(guild_idx$EMF, asv$Ectomycorrhiza_exploration_type_template,
                  "EMF exploration type", top_n = 7),
  trait_abundance(guild_idx$Saprotrophs, sap_trait,
                  "Saprotrophs lifestyles", top_n = 8),
  trait_abundance(guild_idx$Plant_pathogens, path_trait,
                  "Pathogen niche", top_n = 7)
) |>
  left_join(dat |> select(sample, tree_id, species, myc_type, layer), by = "sample") |>
  mutate(ra_percent = 100 * ra) |>
  group_by(module, trait) |>
  mutate(
    eps = {
      nz <- ra[ra > 0]
      ifelse(length(nz) == 0, 1e-8, min(nz) / 2)
    },
    y_logit = qlogis(pmin(pmax(ra, eps), 1 - eps))
  ) |>
  ungroup()

trait_paired <- trait_long |>
  select(module, trait, tree_id, species, myc_type, layer, ra_percent, y_logit) |>
  pivot_wider(names_from = layer, values_from = c(ra_percent, y_logit)) |>
  filter(!is.na(ra_percent_Mineral), !is.na(ra_percent_Organic)) |>
  mutate(
    delta_percent = ra_percent_Organic - ra_percent_Mineral,
    delta_logit = y_logit_Organic - y_logit_Mineral
  )


trait_species <- trait_paired |>
  group_by(module, trait, species, myc_type) |>
  summarise(
    n_tree_pairs = n(),
    delta_percent = mean(delta_percent, na.rm = TRUE),
    delta_logit = mean(delta_logit, na.rm = TRUE),
    overall_mean_percent = mean(
      (ra_percent_Mineral + ra_percent_Organic) / 2,
      na.rm = TRUE
    ),
    .groups = "drop"
  )

trait_shift <- trait_species |>
  group_by(module, trait, myc_type) |>
  summarise(
    n_pairs = sum(n_tree_pairs),
    n_species = n(),
    mean_delta_percent = mean(delta_percent),
    median_delta_percent = median(delta_percent),
    overall_mean_percent = mean(overall_mean_percent),
    .groups = "drop"
  )

exact_species_host_p <- function(delta, host) {
  ok <- is.finite(delta) & !is.na(host)
  delta <- delta[ok]
  host <- factor(host[ok], levels = c("AM", "ECM"))
  n_ecm <- sum(host == "ECM")
  if (length(delta) < 4 || n_ecm == 0 || n_ecm == length(delta)) {
    return(NA_real_)
  }
  observed <- mean(delta[host == "ECM"]) - mean(delta[host == "AM"])
  allocations <- combn(seq_along(delta), n_ecm)
  permuted <- apply(allocations, 2, function(ecm_index) {
    mean(delta[ecm_index]) - mean(delta[-ecm_index])
  })
  mean(abs(permuted) >= abs(observed) - sqrt(.Machine$double.eps))
}

trait_interaction <- trait_species |>
  group_by(module, trait) |>
  group_modify(~{
    if (length(unique(.x$myc_type)) < 2 || nrow(.x) < 8) {
      return(tibble(estimate = NA_real_, std_error = NA_real_, p_value = NA_real_))
    }
    fit <- lm(delta_logit ~ myc_type, data = .x)
    cf <- as.data.frame(coef(summary(fit)))
    cf$term <- rownames(cf)
    names(cf)[1:4] <- c("estimate", "std_error", "statistic", "p_value")
    cf <- cf |> filter(term == "myc_typeECM")
    tibble(
      estimate = cf$estimate,
      std_error = cf$std_error,
      p_value = exact_species_host_p(.x$delta_logit, .x$myc_type),
      conf_low = cf$estimate - qt(0.975, df.residual(fit)) * cf$std_error,
      conf_high = cf$estimate + qt(0.975, df.residual(fit)) * cf$std_error
    )
  }) |>
  ungroup() |>
  mutate(p_adj = p.adjust(p_value, method = "BH"))

trait_vertical_tests <- trait_species |>
  group_by(module, trait, myc_type) |>
  summarise(
    n_species = n(),
    mean_delta_logit = mean(delta_logit, na.rm = TRUE),
    p_value = ifelse(n() > 2, t.test(delta_logit, mu = 0)$p.value, NA_real_),
    .groups = "drop"
  ) |>
  mutate(
    p_adj = p.adjust(p_value, method = "BH"),
    vertical_star = p_to_stars(p_adj)
  )


trait_order <- trait_shift |>
  group_by(module, trait) |>
  summarise(overall = mean(overall_mean_percent), .groups = "drop") |>
  arrange(module, overall)

short_trait_label <- function(x) {
  x |>
    str_replace_all("medium-distance_", "med-") |>
    str_replace_all("short-distance_", "short-") |>
    str_replace_all("long-distance", "long") |>
    str_replace_all("_saprotroph", "") |>
    str_replace_all("_decomposer", " dec.") |>
    str_replace_all("unspecified", "unspec.") |>
    str_replace_all("leaf/fruit/seed_pathogen", "leaf/fruit/seed") |>
    str_replace_all("wood_pathogen", "wood") |>
    str_replace_all("root_pathogen", "root") |>
    str_replace_all("other_plant_pathogen", "other plant") |>
    str_replace_all("plant_pathogen", "plant") |>
    str_replace_all("arbuscular_mycorrhizal", "arbuscular") |>
    str_replace_all("_", " ")
}

trait_shift <- trait_shift |>
  left_join(trait_order, by = c("module", "trait")) |>
  left_join(trait_vertical_tests |> select(module, trait, myc_type, vertical_star),
            by = c("module", "trait", "myc_type")) |>
  mutate(
    trait_short = short_trait_label(trait),
    trait_plot = fct_reorder(trait_short, overall)
  )

p3a <- ggplot(trait_shift,
              aes(trait_plot, myc_type, fill = mean_delta_percent,
                  size = overall_mean_percent)) +
  geom_point(shape = 21, colour = "#5A5A5A", stroke = 0.18, alpha = 0.94) +
  geom_text(aes(label = vertical_star), size = 1.75, colour = "#202020",
            check_overlap = TRUE) +
  facet_wrap(~module, scales = "free_x", ncol = 1) +
  scale_fill_gradient2(low = "#37659B", mid = "white", high = "#B24745",
                       midpoint = 0, name = "Organic - Mineral\n(% points)") +
  scale_size_continuous(range = c(1.8, 5.6), name = "Mean abundance (%)") +
  labs(x = NULL, y = "Tree strategy") +
  theme(axis.text.x = element_text(angle = 32, hjust = 1, size = 5.6),
        plot.margin = margin(5.5, 5.5, 16, 5.5))

p3b_dat <- trait_interaction |>
  filter(!is.na(estimate)) |>
  mutate(
    trait_label = paste(module, short_trait_label(trait), sep = ": "),
    trait_label = fct_reorder(trait_label, estimate),
    evidence = case_when(
      !is.na(p_adj) & p_adj < 0.05 ~ "FDR-controlled P < 0.05",
      !is.na(p_value) & p_value < 0.05 ~ "Exploratory raw P < 0.05",
      TRUE ~ "Not significant"
    )
  )

p3b <- ggplot(p3b_dat,
              aes(estimate, trait_label,
                  colour = evidence)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "#888888") +
  geom_errorbar(aes(xmin = conf_low, xmax = conf_high), orientation = "y",
                width = 0, linewidth = 0.35) +
  geom_point(aes(shape = evidence), size = 1.9, stroke = 0.6) +
  scale_colour_manual(values = c(
    `FDR-controlled P < 0.05` = unname(palette_main["positive"]),
    `Exploratory raw P < 0.05` = "#B58A35",
    `Not significant` = unname(palette_main["neutral"])
  ), guide = "none") +
  scale_shape_manual(values = c(
    `FDR-controlled P < 0.05` = 16,
    `Exploratory raw P < 0.05` = 17,
    `Not significant` = 1
  ),
                     name = "Point") +
  scale_x_continuous(expand = expansion(mult = c(0.20, 0.18))) +
  scale_y_discrete(labels = function(x) stringr::str_wrap(x, width = 30)) +
  labs(x = "ECM minus AM difference in vertical shift", y = NULL)

figS5 <- (p3a | p3b) +
  plot_layout(widths = c(1.45, 1)) +
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))

print(figS5)

