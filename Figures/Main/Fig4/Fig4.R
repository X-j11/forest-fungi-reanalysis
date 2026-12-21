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
  library(vegan)
})

source("scripts/analyses/model_checks.R", local = TRUE)

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

theme_fe <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.45),
      axis.ticks = element_line(linewidth = 0.4),
      panel.grid.major.y = element_line(colour = "#E7E7E7", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(colour = "#444444", lineheight = 1.0),
      plot.tag = element_text(face = "bold", size = base_size + 2),
      legend.title = element_text(face = "bold")
    )
}

host_colours <- c(AM = "#D68142", ECM = "#4E88B7")
host_layer_levels <- c("AM Organic", "ECM Organic", "AM Mineral", "ECM Mineral")
guild_titles <- c(
  AMF = "AMF",
  EMF = "EMF",
  Saprotrophs = "Saprotrophs",
  Plant_pathogens = "Plant pathogens"
)


env <- read_excel(env_file, sheet = "Sheet2") |> as.data.frame()
asv <- read.csv(asv_file, check.names = FALSE, stringsAsFactors = FALSE)
sample_cols <- names(asv)[-(1:26)]
if (!setequal(env$sample, sample_cols)) stop("Sample IDs differ between input tables.")

abund <- t(as.matrix(asv[, sample_cols, drop = FALSE]))
storage.mode(abund) <- "numeric"
abund[is.na(abund)] <- 0
abund <- abund / rowSums(abund)

env <- env |>
  mutate(
    sample = as.character(sample),
    tree_id = factor(Species_abbreviation_tree_number),
    species = factor(species),
    myc_type = factor(toupper(type), levels = c("AM", "ECM")),
    layer = factor(core_type, levels = c("Mineral", "Organic")),
    host_layer = factor(paste(myc_type, layer), levels = host_layer_levels)
  ) |>
  slice(match(rownames(abund), sample))

primary <- ifelse(is.na(asv$primary), "", as.character(asv$primary))
guild_idx <- list(
  AMF = primary == "arbuscular_mycorrhizal",
  EMF = primary == "ectomycorrhizal",
  Saprotrophs = grepl("saprotroph", primary, ignore.case = TRUE),
  Plant_pathogens = primary == "plant_pathogen"
)

shannon_safe <- function(mat) {
  total <- rowSums(mat)
  result <- rep(0, nrow(mat))
  keep <- total > 0
  result[keep] <- diversity(mat[keep, , drop = FALSE], index = "shannon")
  result
}

alpha_data <- bind_rows(lapply(names(guild_idx), function(g) {
  mat <- abund[, guild_idx[[g]], drop = FALSE]
  env |>
    transmute(
      sample, tree_id, species, myc_type, layer, host_layer,
      guild = g,
      observed_richness = rowSums(mat > 0),
      detected = rowSums(mat) > 0,
      shannon = shannon_safe(mat)
    )
}))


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
    metric = "Detection prevalence",
    model = "Binomial GLMM nested-model LRT",
    p_host = lrt_p(no_host, additive),
    p_soil = lrt_p(no_soil, additive),
    p_interaction = lrt_p(additive, full)
  )
}

fit_shannon_lmm <- function(d, metric_name = "Shannon diversity") {
  ctrl <- lmerControl(optimizer = "bobyqa", check.conv.singular = "ignore")
  fit <- function(rhs) lmer(
    as.formula(paste0("shannon ~ ", rhs, " + (1|species) + (1|tree_id)")),
    data = d, REML = FALSE, control = ctrl
  )
  full <- fit("myc_type * layer")
  additive <- fit("myc_type + layer")
  no_host <- fit("layer")
  no_soil <- fit("myc_type")
  tibble(
    metric = metric_name,
    model = "LMM nested-model LRT",
    p_host = lrt_p(no_host, additive),
    p_soil = lrt_p(no_soil, additive),
    p_interaction = lrt_p(additive, full)
  )
}

# AMF two-part tests.
amf_all <- alpha_data |> filter(guild == "AMF")
amf_positive <- amf_all |> filter(detected)
amf_tests <- bind_rows(
  fit_detection_models(amf_all),
  fit_shannon_lmm(amf_positive, "Positive-only Shannon diversity")
) |> mutate(guild = "AMF", .before = 1)

# Other guilds retain their original Shannon-diversity question.
other_tests <- bind_rows(lapply(setdiff(names(guild_idx), "AMF"), function(g) {
  fit_shannon_lmm(filter(alpha_data, guild == g)) |>
    mutate(guild = g, .before = 1)
}))
alpha_tests <- bind_rows(amf_tests, other_tests)

annotation_for <- function(g) {
  if (g == "AMF") {
    pos <- alpha_tests |> filter(guild == g, metric == "Positive-only Shannon diversity")
    paste0(
      "Host P=", format_p(pos$p_host),
      "\nSoil P=", format_p(pos$p_soil),
      "\nHost × Soil P=", format_p(pos$p_interaction)
    )
  } else {
    z <- alpha_tests |> filter(guild == g)
    paste0(
      "Host P=", format_p(z$p_host),
      "\nSoil P=", format_p(z$p_soil),
      "\nHost × Soil P=", format_p(z$p_interaction)
    )
  }
}

make_alpha_panel <- function(g) {
  plot_data <- if (g == "AMF") amf_positive else filter(alpha_data, guild == g)
  ggplot(plot_data, aes(host_layer, shannon, fill = myc_type)) +
    geom_boxplot(width = 0.56, outlier.shape = NA, alpha = 0.68,
                 colour = "#333333", linewidth = 0.5) +
    geom_point(
      position = position_jitter(width = 0.11),
      size = 1.35, alpha = 0.52, aes(colour = myc_type)
    ) +
    scale_fill_manual(values = host_colours, guide = "none") +
    scale_colour_manual(values = host_colours, guide = "none") +
    labs(
      x = NULL,
      y = ifelse(g == "AMF", "Positive-only Shannon diversity", "Shannon diversity"),
      title = ifelse(g == "AMF", "AMF positive Shannon", guild_titles[g]),
      subtitle = annotation_for(g)
    ) +
    theme_fe(9) +
    theme(axis.text.x = element_text(angle = 28, hjust = 1))
}

figure4 <- (
  make_alpha_panel("AMF") | make_alpha_panel("EMF")
) / (
  make_alpha_panel("Saprotrophs") | make_alpha_panel("Plant_pathogens")
) +
  plot_annotation(
    title = "Functional-guild alpha diversity",
    subtitle = "The AMF panel shows positive-only Shannon diversity; detection prevalence is reported separately.",
    tag_levels = "A"
  )

print(figure4)
cat("\nFigure 4 alpha-diversity tests (raw P values):\n")
print(alpha_tests, n = Inf)
