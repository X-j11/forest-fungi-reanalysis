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

# Supplementary Fig. S6. All-fungal PCoA and hierarchical PERMANOVA.
# This file was named FigS5_all_fungal_PCoA_PERMANOVA_no_save.R in the supplied folder.
# It analyses community composition and does not fit guild-abundance models.
# Host strategy is tested by exact species-level label permutation.
# Soil and Host x Soil are tested by within-tree restricted permutations.
# This script prints the PERMANOVA table and figure; it does not save files.

required_packages <- c("readxl", "dplyr", "ggplot2", "vegan")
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

suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(ggplot2)
  library(vegan)
})

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

theme_nature <- function(base_size = 8, base_family = "Helvetica") {
  theme_classic(base_size = base_size, base_family = base_family) +
    theme(
      axis.line = element_line(linewidth = 0.35, colour = "black"),
      axis.ticks = element_line(linewidth = 0.35, colour = "black"),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 0.5),
      legend.title = element_text(size = base_size - 0.4),
      legend.text = element_text(size = base_size - 0.7),
      plot.title = element_text(size = base_size + 0.4, face = "bold"),
      plot.subtitle = element_text(size = base_size - 0.3),
      panel.grid.major.y = element_line(linewidth = 0.15, colour = "#E8E8E8"),
      panel.grid.minor = element_blank()
    )
}

# -----------------------------------------------------------------------------
# Shared sample filtering and abundance matrix.
# -----------------------------------------------------------------------------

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
dat <- env

# -----------------------------------------------------------------------------
# Shared hierarchical PERMANOVA functions (identical to Figure 3).
# -----------------------------------------------------------------------------

one_factor_permanova_stat <- function(distance, group) {
  D <- as.matrix(distance)
  n <- nrow(D)
  J <- diag(n) - matrix(1 / n, n, n)
  G <- -0.5 * J %*% (D^2) %*% J
  X <- model.matrix(~ factor(group))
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

exact_species_host_test <- function(distance, meta) {
  species_levels <- unique(as.character(meta$species))
  species_host <- meta |>
    distinct(species, myc_type) |>
    mutate(species = as.character(species))
  species_host <- species_host[match(species_levels, species_host$species), ]
  n_species <- length(species_levels)
  n_ecm <- sum(species_host$myc_type == "ECM")
  if (n_species < 4 || n_ecm == 0 || n_ecm == n_species) {
    return(tibble(
      R2 = NA_real_, F = NA_real_, p_value = NA_real_,
      n_species = n_species, permutations = NA_integer_
    ))
  }

  observed <- one_factor_permanova_stat(distance, as.character(meta$myc_type))
  assignments <- combn(seq_len(n_species), n_ecm)
  F_perm <- apply(assignments, 2, function(ecm_index) {
    species_labels <- rep("AM", n_species)
    species_labels[ecm_index] <- "ECM"
    sample_labels <- species_labels[
      match(as.character(meta$species), species_levels)
    ]
    one_factor_permanova_stat(distance, sample_labels)["F"]
  })
  tibble(
    R2 = unname(observed["R2"]),
    F = unname(observed["F"]),
    p_value = mean(F_perm >= observed["F"] - 1e-12),
    n_species = n_species,
    permutations = ncol(assignments)
  )
}

within_tree_permutation_matrix <- function(tree_id, n_permutations = 9999,
                                           seed = 42) {
  tree_id <- as.character(tree_id)
  positions <- split(seq_along(tree_id), tree_id)
  if (any(lengths(positions) != 2)) {
    stop("Restricted soil tests require exactly two observations per tree.")
  }
  set.seed(seed)
  out <- matrix(
    rep(seq_along(tree_id), each = n_permutations),
    nrow = n_permutations
  )
  for (pos in positions) {
    swap <- runif(n_permutations) < 0.5
    out[swap, pos[1]] <- pos[2]
    out[swap, pos[2]] <- pos[1]
  }
  out
}

restricted_soil_interaction_test <- function(mat, meta,
                                             n_permutations = 9999) {
  complete_trees <- meta |>
    count(tree_id, name = "n") |>
    filter(n == 2) |>
    pull(tree_id)
  keep <- meta$tree_id %in% complete_trees
  pair_meta <- droplevels(meta[keep, , drop = FALSE])
  pair_mat <- mat[keep, , drop = FALSE]
  ord <- order(pair_meta$tree_id, pair_meta$layer)
  pair_meta <- pair_meta[ord, , drop = FALSE]
  pair_mat <- pair_mat[ord, , drop = FALSE]

  if (nrow(pair_meta) < 8) {
    return(list(
      table = tibble(
        term = c("Soil horizon", "Host × Soil interaction"),
        R2 = NA_real_, F = NA_real_, p_value = NA_real_
      ),
      n_pairs = nrow(pair_meta) / 2
    ))
  }

  distance <- vegdist(pair_mat, method = "bray")
  perm <- within_tree_permutation_matrix(
    pair_meta$tree_id, n_permutations = n_permutations, seed = 42
  )
  fit <- adonis2(
    distance ~ myc_type * layer,
    data = pair_meta,
    permutations = perm,
    by = "terms"
  )
  out <- as.data.frame(fit)
  out$raw_term <- rownames(out)
  table <- out |>
    filter(raw_term %in% c("layer", "myc_type:layer")) |>
    transmute(
      term = recode(
        raw_term,
        layer = "Soil horizon",
        `myc_type:layer` = "Host × Soil interaction"
      ),
      R2 = R2,
      F = F,
      p_value = `Pr(>F)`
    )
  list(table = table, n_pairs = nrow(pair_meta) / 2)
}

# -----------------------------------------------------------------------------
# Hierarchical tests for all fungal ASVs.
# -----------------------------------------------------------------------------

mat_all <- t(abund)
mat_all <- mat_all[, colSums(mat_all) > 0, drop = FALSE]
meta_all <- dat[match(rownames(mat_all), dat$sample), , drop = FALSE]
mat_all <- decostand(mat_all, method = "total")

distance_all <- vegdist(mat_all, method = "bray")
host_test <- exact_species_host_test(distance_all, meta_all)
soil_test <- restricted_soil_interaction_test(
  mat_all, meta_all, n_permutations = 9999
)

permanova_tbl <- bind_rows(
  host_test |>
    transmute(
      guild = "All fungi",
      term = "Host strategy",
      R2, F, p_value,
      inference_units = paste0(n_species, " species"),
      permutations
    ),
  soil_test$table |>
    mutate(
      guild = "All fungi",
      inference_units = paste0(
        soil_test$n_pairs, " complete tree pairs"
      ),
      permutations = 9999L
    ) |>
    select(guild, term, R2, F, p_value, inference_units, permutations)
)

# -----------------------------------------------------------------------------
# Bray-Curtis PCoA with Lingoes correction, matching Figure 3.
# -----------------------------------------------------------------------------

ord_all <- wcmdscale(distance_all, k = 2, eig = TRUE, add = "lingoes")
scores_all <- as.data.frame(ord_all$points[, 1:2, drop = FALSE])
names(scores_all) <- c("PCoA1", "PCoA2")
scores_all$sample <- rownames(scores_all)
scores_all <- scores_all |>
  left_join(
    meta_all |> select(sample, tree_id, species, myc_type, layer),
    by = "sample"
  )
positive_eigen <- ord_all$eig[ord_all$eig > 0]
explained_all <- 100 * ord_all$eig[1:2] / sum(positive_eigen)

subtitle_all <- permanova_tbl |>
  mutate(
    term_order = factor(
      term,
      levels = c(
        "Host strategy", "Soil horizon", "Host × Soil interaction"
      )
    ),
    display_term = recode(
      term,
      `Host strategy` = "Host",
      `Soil horizon` = "Soil",
      `Host × Soil interaction` = "Host × Soil"
    ),
    p_label = ifelse(
      p_value < 0.001,
      "P<0.001",
      paste0("P=", sprintf("%.3f", p_value))
    ),
    label = paste0(
      display_term, ": R²=", sprintf("%.3f", R2),
      ", ", p_label
    )
  ) |>
  arrange(term_order) |>
  pull(label) |>
  paste(collapse = "\n")

host_pcoa_colours <- c(AM = "#D68142", ECM = "#4E88B7")
soil_pcoa_shapes <- c(Organic = 16, Mineral = 15)

figS5 <- ggplot(
  scores_all,
  aes(PCoA1, PCoA2, colour = myc_type, shape = layer)
) +
  geom_hline(yintercept = 0, colour = "#B8B8B8", linewidth = 0.2) +
  geom_vline(xintercept = 0, colour = "#B8B8B8", linewidth = 0.2) +
  geom_point(size = 1.45, alpha = 0.84, stroke = 0.15) +
  scale_colour_manual(values = host_pcoa_colours, name = "Host strategy") +
  scale_shape_manual(values = soil_pcoa_shapes, name = "Soil horizon") +
  labs(
    title = "All fungal ASV composition",
    subtitle = subtitle_all,
    x = paste0("PCoA1 (", sprintf("%.1f", explained_all[1]), "%)"),
    y = paste0("PCoA2 (", sprintf("%.1f", explained_all[2]), "%)")
  ) +
  theme_nature(base_size = 8) +
  theme(
    plot.subtitle = element_text(size = 6.5, lineheight = 0.95),
    legend.position = "bottom"
  )

print(permanova_tbl)
print(figS5)
