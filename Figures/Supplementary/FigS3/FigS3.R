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


required <- c(
  "readxl", "dplyr", "tidyr", "stringr", "tibble",
  "ggplot2", "scales", "vegan"
)

missing <- setdiff(required, rownames(installed.packages()))
if (length(missing)) {
  stop("Missing R packages: ", paste(missing, collapse = ", "), call. = FALSE)
}

set.seed(42)
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(ggplot2)
  library(scales)
  library(vegan)
})

set.seed(20260616)

paths <- list(
  asv   = "data/ASV_RA-146.xlsx",
  troph = "data/ASV_troph_RA-146.csv",
  env   = "data/evn-146.xlsx"
)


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

species_lookup <- tribble(
  ~species, ~latin_name,
  "ACRU", "Acer rubrum",
  "ACSA", "Acer saccharum",
  "FRAM", "Fraxinus americana",
  "PRSE", "Prunus serotina",
  "SAAL", "Sassafras albidum",
  "BELE", "Betula lenta",
  "BEPA", "Betula papyrifera",
  "CAOV", "Carya ovata",
  "QURU", "Quercus rubra",
  "QUVE", "Quercus velutina"
)

amf_transition_colors <- c(
  "Detected in both" = "#2E6B3F",
  "Organic only" = "#6FAA7A",
  "Mineral only" = "#9DCBE6",
  "Not detected" = "#D3D3D3"
)

transition_stack_levels <- c(
  "Detected in both",
  "Organic only",
  "Mineral only",
  "Not detected"
)

transition_legend_levels <- c(
  "Detected in both",
  "Organic only",
  "Mineral only",
  "Not detected"
)

theme_fe <- theme_classic(base_size = 10.5) +
  theme(
    plot.title = element_text(face = "bold", size = 13),
    plot.subtitle = element_text(size = 9.5, color = "#444444"),
    legend.title = element_text(face = "bold"),
    axis.text = element_text(color = "#222222")
  )


env <- read_excel(paths$env, sheet = "Sheet2") |>
  transmute(
    sample = as.character(sample),
    tree_id = as.character(Species_abbreviation_tree_number),
    species = as.character(species),
    host_type = factor(toupper(as.character(type)), levels = c("AM", "ECM")),
    layer = factor(as.character(core_type), levels = c("Organic", "Mineral"))
  ) |>
  left_join(species_lookup, by = "species")

asv_raw <- suppressWarnings(read_excel(paths$asv, sheet = 1)) |>
  filter(!is.na(ASV), str_trim(as.character(ASV)) != "")

asv_raw$ASV_unique <- make.unique(as.character(asv_raw$ASV))

troph <- read.csv(
  paths$troph,
  check.names = FALSE,
  stringsAsFactors = FALSE
) |>
  filter(!is.na(ASV), str_trim(as.character(ASV)) != "") |>
  mutate(ASV_unique = make.unique(as.character(ASV)))

sample_cols <- intersect(env$sample, names(asv_raw))

meta <- env |>
  filter(sample %in% sample_cols) |>
  arrange(match(sample, sample_cols))

asv <- as.matrix(asv_raw[, sample_cols])
storage.mode(asv) <- "numeric"
asv[is.na(asv)] <- 0

asv <- t(asv)
rownames(asv) <- sample_cols
colnames(asv) <- asv_raw$ASV_unique

rs <- rowSums(asv)
if (any(rs == 0)) {
  stop("Some samples have zero total ASV abundance. Please check ASV table.")
}
asv <- asv / rs

annotation_match <- match(colnames(asv), troph$ASV_unique)
if (anyNA(annotation_match)) {
  stop("ASV annotation table does not fully match the abundance table.")
}

troph <- troph[annotation_match, , drop = FALSE]
stopifnot(identical(meta$sample, rownames(asv)))


primary <- str_to_lower(str_trim(replace_na(troph$primary, "")))
primary[primary == ""] <- "unclassified"

primary_guild <- case_when(
  primary == "arbuscular_mycorrhizal" ~ "AMF",
  primary == "ectomycorrhizal" ~ "EMF",
  str_detect(primary, "saprotroph") ~ "Saprotroph",
  primary == "plant_pathogen" ~ "Plant pathogen",
  TRUE ~ "Other"
)

guild_matrix <- sapply("AMF", function(guild) {
  rowSums(asv[, primary_guild == guild, drop = FALSE])
})

guild_sample <- bind_cols(
  meta,
  as.data.frame(guild_matrix, check.names = FALSE)
)


pair_status <- meta |>
  distinct(tree_id, layer) |>
  count(tree_id, name = "n_layers")

paired_ids <- pair_status |>
  filter(n_layers == 2) |>
  pull(tree_id)

if (length(paired_ids) < 2) {
  stop("Too few complete Organic/Mineral paired trees.")
}

paired_guild <- guild_sample |>
  filter(tree_id %in% paired_ids)


amf_paired_detection <- paired_guild |>
  group_by(tree_id, host_type, layer) |>
  summarise(detected = any(AMF > 0), .groups = "drop") |>
  pivot_wider(names_from = layer, values_from = detected)

if (!"Organic" %in% names(amf_paired_detection)) {
  amf_paired_detection$Organic <- FALSE
}
if (!"Mineral" %in% names(amf_paired_detection)) {
  amf_paired_detection$Mineral <- FALSE
}

amf_paired_detection <- amf_paired_detection |>
  mutate(
    Organic = ifelse(is.na(Organic), FALSE, Organic),
    Mineral = ifelse(is.na(Mineral), FALSE, Mineral),
    transition = case_when(
      Organic & Mineral ~ "Detected in both",
      Organic & !Mineral ~ "Organic only",
      !Organic & Mineral ~ "Mineral only",
      TRUE ~ "Not detected"
    ),
    transition = factor(transition, levels = transition_stack_levels)
  )


amf_discordant_organic <- sum(amf_paired_detection$Organic & !amf_paired_detection$Mineral)
amf_discordant_mineral <- sum(!amf_paired_detection$Organic & amf_paired_detection$Mineral)

amf_layer_p_exact <- if (
  amf_discordant_organic + amf_discordant_mineral > 0
) {
  binom.test(
    amf_discordant_organic,
    amf_discordant_organic + amf_discordant_mineral,
    p = 0.5
  )$p.value
} else {
  1
}


one_factor_permanova_stat <- function(distance, group) {
  D <- as.matrix(distance)
  n <- nrow(D)
  J <- diag(n) - matrix(1 / n, n, n)
  G <- -0.5 * J %*% (D^2) %*% J
  X <- model.matrix(~factor(group))
  Q <- qr.Q(qr(X))
  H <- Q %*% t(Q)
  ss_model <- sum(diag(H %*% G))
  ss_total <- sum(diag(G))
  df_model <- ncol(X) - 1
  df_residual <- n - ncol(X)
  ss_residual <- ss_total - ss_model
  F_value <- (ss_model / df_model) / (ss_residual / df_residual)
  c(F = F_value, R2 = ss_model / ss_total)
}

species_lookup_from_env <- env |>
  distinct(tree_id, species, host_type)

species_host <- species_lookup_from_env |>
  distinct(species, host_type)

species_transition_counts <- amf_paired_detection |>
  left_join(species_lookup_from_env, by = c("tree_id", "host_type")) |>
  count(species, transition, name = "n")

species_transition_profiles <- species_host |>
  crossing(
    transition = factor(
      transition_stack_levels,
      levels = transition_stack_levels
    )
  ) |>
  left_join(species_transition_counts, by = c("species", "transition")) |>
  mutate(n = replace_na(n, 0L)) |>
  group_by(species, host_type) |>
  mutate(proportion = n / sum(n)) |>
  ungroup() |>
  select(species, host_type, transition, proportion) |>
  pivot_wider(names_from = transition, values_from = proportion, values_fill = 0)

species_transition_matrix <- species_transition_profiles |>
  select(all_of(transition_stack_levels)) |>
  as.matrix()

species_transition_distance <- vegdist(species_transition_matrix, method = "bray")
observed_host_stat <- one_factor_permanova_stat(
  species_transition_distance,
  species_transition_profiles$host_type
)

n_species <- nrow(species_transition_profiles)
n_ecm_species <- sum(species_transition_profiles$host_type == "ECM")
host_allocations <- combn(seq_len(n_species), n_ecm_species)
permuted_host_F <- apply(host_allocations, 2, function(ecm_index) {
  host_labels <- rep("AM", n_species)
  host_labels[ecm_index] <- "ECM"
  one_factor_permanova_stat(species_transition_distance, host_labels)["F"]
})
amf_host_p_exact_species <- mean(
  permuted_host_F >= observed_host_stat["F"] - 1e-12
)

transition_summary <- amf_paired_detection |>
  count(host_type, transition, name = "n") |>
  complete(
    host_type = factor(c("AM", "ECM"), levels = c("AM", "ECM")),
    transition = factor(transition_stack_levels, levels = transition_stack_levels),
    fill = list(n = 0)
  ) |>
  group_by(host_type) |>
  mutate(
    total = sum(n),
    prop = ifelse(total > 0, n / total, 0),
    label = ifelse(n > 0, paste0(n, "\n", percent(prop, accuracy = 1)), "")
  ) |>
  ungroup()

p_b <- ggplot(
  transition_summary,
  aes(x = host_type, y = prop, fill = transition)
) +
  geom_col(width = 0.62, color = "white", linewidth = 0.35) +
  geom_text(
    aes(label = label),
    position = position_stack(vjust = 0.5),
    size = 3.0,
    lineheight = 0.9,
    color = "#222222"
  ) +
  scale_fill_manual(
    values = amf_transition_colors,
    breaks = transition_legend_levels,
    drop = FALSE
  ) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    limits = c(0, 1),
    expand = expansion(mult = c(0, 0.03))
  ) +
  labs(
    title = "AMF paired detection transitions",
    subtitle = paste0(
      "Exact paired layer test: ", p_statement(amf_layer_p_exact),
      "\nExact species-level Host test: ",
      p_statement(amf_host_p_exact_species)
    ),
    x = "Host mycorrhizal strategy",
    y = "Proportion of paired trees",
    fill = "AMF detection"
  ) +
  theme_fe +
  theme(
    legend.position = "right",
    panel.grid = element_blank()
  )

# Display in R/RStudio. This script does not save the figure automatically.
print(p_b)

