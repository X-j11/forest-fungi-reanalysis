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


required_pkgs <- c(
  "readxl", "ggplot2", "dplyr", "tidyr", "stringr", "scales",
  "patchwork"
)
missing_pkgs <- setdiff(required_pkgs, rownames(installed.packages()))
if (length(missing_pkgs) > 0) {
  stop(
    "Please install missing packages first: ",
    paste(missing_pkgs, collapse = ", "),
    "\nRun: install.packages(c(",
    paste(sprintf('"%s"', missing_pkgs), collapse = ", "),
    "))",
    call. = FALSE
  )
}

set.seed(42)
suppressPackageStartupMessages({
  library(readxl)
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(scales)
  library(patchwork)
})


paths <- list(
  asv = "data/ASV_RA-146.xlsx",
  troph = "data/ASV_troph_RA-146.csv",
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

message("Input files used:")
message("  ASV table: ", normalizePath(paths$asv))
message("  Guild annotation: ", normalizePath(paths$troph))
message("  Environmental metadata: ", normalizePath(paths$env))


species_lookup <- tibble::tribble(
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

species_order <- c(
  "PRSE | Prunus serotina",
  "ACRU | Acer rubrum",
  "FRAM | Fraxinus americana",
  "SAAL | Sassafras albidum",
  "ACSA | Acer saccharum",
  "QUVE | Quercus velutina",
  "QURU | Quercus rubra",
  "BEPA | Betula papyrifera",
  "BELE | Betula lenta",
  "CAOV | Carya ovata"
)

guild_order <- c("EMF", "AMF", "Saprotroph", "Plant pathogen", "Others")
guild_colors <- c(
  "EMF" = "#3B74A8",
  "AMF" = "#5CB85C",
  "Saprotroph" = "#C07A2F",
  "Plant pathogen" = "#C23B53",
  "Others" = "#BDBDBD"
)

plot_order <- c("AM Organic", "ECM Organic", "AM Mineral", "ECM Mineral")
panel_titles <- c(
  "AM Organic" = "A. AM Organic",
  "ECM Organic" = "B. ECM Organic",
  "AM Mineral" = "C. AM Mineral",
  "ECM Mineral" = "D. ECM Mineral"
)


env <- read_excel(paths$env, sheet = "Sheet2") %>%
  transmute(
    sample = as.character(sample),
    tree_id = as.character(Species_abbreviation_tree_number),
    species = as.character(species),
    host_type = toupper(as.character(type)),
    layer = as.character(core_type)
  ) %>%
  left_join(species_lookup, by = "species") %>%
  mutate(
    species_label = paste0(species, " | ", latin_name),
    host_layer = paste(host_type, layer)
  ) %>%
  filter(host_layer %in% plot_order)

if (any(is.na(env$latin_name))) {
  stop(
    "Some species in evn-146.xlsx are not in species_lookup: ",
    paste(unique(env$species[is.na(env$latin_name)]), collapse = ", "),
    call. = FALSE
  )
}

asv_raw <- suppressWarnings(read_excel(paths$asv, sheet = 1)) %>%
  filter(!is.na(ASV), str_trim(as.character(ASV)) != "")
asv_raw$ASV_unique <- make.unique(as.character(asv_raw$ASV))

troph <- read.csv(paths$troph, check.names = FALSE, stringsAsFactors = FALSE) %>%
  filter(!is.na(ASV), str_trim(as.character(ASV)) != "")
troph$ASV_unique <- make.unique(as.character(troph$ASV))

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
  stop("At least one sample has a zero ASV total and cannot be normalised.", call. = FALSE)
}
asv <- t(asv)
rownames(asv) <- sample_cols
colnames(asv) <- asv_raw$ASV_unique
asv <- asv / rowSums(asv)

annotation_match <- match(colnames(asv), troph$ASV_unique)
if (anyNA(annotation_match)) {
  missing_asv <- colnames(asv)[is.na(annotation_match)]
  stop(
    "ASV annotations do not fully match ASV_RA-146.xlsx. Missing ASVs: ",
    paste(head(missing_asv, 20), collapse = ", "),
    ifelse(length(missing_asv) > 20, " ...", ""),
    call. = FALSE
  )
}
troph_aligned <- troph[annotation_match, , drop = FALSE]

message("Data checks passed:")
message("  Matched samples: ", nrow(meta))
message("  Matched ASVs: ", ncol(asv))
message("  Tree species: ", paste(sort(unique(meta$species)), collapse = ", "))
message("  Host-layer groups: ", paste(plot_order, as.vector(table(factor(meta$host_layer, levels = plot_order))), sep = " n=", collapse = "; "))


primary <- str_to_lower(str_trim(tidyr::replace_na(troph_aligned$primary, "")))
primary[primary == ""] <- "unclassified"

primary_guild <- dplyr::case_when(
  primary == "ectomycorrhizal" ~ "EMF",
  primary == "arbuscular_mycorrhizal" ~ "AMF",
  str_detect(primary, "saprotroph") ~ "Saprotroph",
  primary == "plant_pathogen" ~ "Plant pathogen",
  TRUE ~ "Others"
)

guild_matrix <- sapply(guild_order, function(guild) {
  rowSums(asv[, primary_guild == guild, drop = FALSE])
})
guild_sample <- bind_cols(meta, as.data.frame(guild_matrix, check.names = FALSE))

sum_check <- rowSums(guild_sample[, guild_order])
if (max(abs(sum_check - 1)) > 1e-6) {
  stop("Guild categories do not sum to 1 for every sample.", call. = FALSE)
}


plot_data <- guild_sample %>%
  group_by(host_type, layer, host_layer, species, species_label) %>%
  summarise(
    across(all_of(guild_order), mean),
    n_samples = n(),
    n_trees = n_distinct(tree_id),
    .groups = "drop"
  ) %>%
  pivot_longer(
    cols = all_of(guild_order),
    names_to = "Guild",
    values_to = "Mean_relative_abundance"
  ) %>%
  mutate(
    host_layer = factor(host_layer, levels = plot_order),
    species_label = factor(species_label, levels = rev(species_order)),
    Guild = factor(Guild, levels = guild_order),
    plot_label = as.character(species_label)
  )


prepare_one_group <- function(one_host_layer) {
  plot_data %>%
    filter(host_layer == one_host_layer) %>%
    mutate(
      plot_label = factor(
        plot_label,
        levels = rev(unique(plot_label[order(match(as.character(species_label), species_order))]))
      )
    )
}

make_composition_plot <- function(one_host_layer) {
  df <- prepare_one_group(one_host_layer)
  ggplot(df, aes(x = plot_label, y = Mean_relative_abundance, fill = Guild)) +
    geom_col(
      width = 0.74,
      color = "white",
      linewidth = 0.18,
      position = position_stack(reverse = TRUE)
    ) +
    coord_flip() +
    scale_y_continuous(
      limits = c(0, 1.000001),
      breaks = c(0, 0.25, 0.50, 0.75, 1),
      labels = percent_format(accuracy = 1),
      expand = c(0, 0)
    ) +
    scale_fill_manual(values = guild_colors, breaks = guild_order, drop = FALSE) +
    labs(
      title = panel_titles[[one_host_layer]],
      x = NULL,
      y = NULL,
      fill = "Guild"
    ) +
    theme_bw(base_size = 9) +
    theme(
      plot.title = element_text(face = "bold", size = 11, hjust = 0, colour = "black"),
      axis.text.y = element_text(size = 6.8, colour = "black"),
      axis.text.x = element_text(size = 7.2, colour = "black"),
      legend.title = element_text(size = 8.5, face = "bold"),
      legend.text = element_text(size = 7.5),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", linewidth = 0.45),
      plot.margin = margin(4, 8, 4, 4)
    )
}

make_single_zoom_guild_plot <- function(one_host_layer, guild_name) {
  df <- prepare_one_group(one_host_layer) %>%
    filter(Guild == guild_name) %>%
    mutate(
      abundance_label = if_else(
        Mean_relative_abundance == 0,
        "0%",
        percent(Mean_relative_abundance, accuracy = 0.01)
      )
    )

  max_value <- max(df$Mean_relative_abundance, na.rm = TRUE)
  axis_max <- max(max_value * 1.35, 0.002)
  guild_color <- guild_colors[[guild_name]]
  outline_color <- if (guild_name == "AMF") "#206B2E" else "#8E1F38"
  text_color <- if (guild_name == "AMF") "#1B4D25" else "#7B1C2F"

  ggplot(df, aes(x = plot_label, y = Mean_relative_abundance)) +
    geom_col(
      width = 0.48,
      fill = guild_color,
      color = outline_color,
      linewidth = 0.25
    ) +
    geom_text(
      aes(label = abundance_label),
      hjust = -0.12,
      size = 1.75,
      color = text_color
    ) +
    coord_flip(clip = "off") +
    scale_y_continuous(
      limits = c(0, axis_max),
      breaks = breaks_pretty(n = 3),
      labels = percent_format(accuracy = 0.01),
      expand = expansion(mult = c(0, 0.08))
    ) +
    labs(
      title = paste0(guild_name, " (expanded scale)"),
      x = NULL,
      y = NULL
    ) +
    theme_bw(base_size = 7) +
    theme(
      plot.title = element_text(face = "bold", size = 6.6, hjust = 0),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.x = element_text(size = 5.7, colour = "black"),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(colour = "black", linewidth = 0.35),
      plot.margin = margin(1, 20, 3, 4)
    )
}

make_zoom_panel <- function(one_host_layer) {
  make_single_zoom_guild_plot(one_host_layer, "AMF") |
    make_single_zoom_guild_plot(one_host_layer, "Plant pathogen")
}

make_one_panel <- function(one_host_layer) {
  make_composition_plot(one_host_layer) /
    make_zoom_panel(one_host_layer) +
    plot_layout(heights = c(1, 0.32))
}


panel_plots <- setNames(lapply(plot_order, make_one_panel), plot_order)

combined_plot <- (
  panel_plots[["AM Organic"]] | panel_plots[["ECM Organic"]]
) / (
  panel_plots[["AM Mineral"]] | panel_plots[["ECM Mineral"]]
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Fungal functional guild composition across host mycorrhizal strategy and soil layer",
    subtitle = paste0(
      "Top bars within each panel show true 100% mean relative abundance. ",
      "AMF and plant pathogen are repeated below on expanded axes."
    ),
    theme = theme(
      plot.title = element_text(face = "bold", size = 14, hjust = 0),
      plot.subtitle = element_text(size = 9, colour = "#444444", hjust = 0),
      legend.position = "right"
    )
  )

if (interactive()) {
  print(combined_plot)
} else {
  message("Run this script with source(...) in R/RStudio to display the plot.")
}

message("Combined plot object created as: combined_plot")
message("No files were saved automatically.")
