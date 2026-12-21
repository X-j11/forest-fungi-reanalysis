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


suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(vegan)
})

env_file <- "data/evn-146.xlsx"
asv_file <- "data/ASV_troph_RA-146.csv"
stopifnot(file.exists(env_file), file.exists(asv_file))

format_p <- function(p) {
  ifelse(is.na(p), "NA", ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

theme_fe <- function(base_size = 7) {
  theme_classic(base_size = base_size) +
    theme(
      axis.line = element_line(linewidth = 0.45),
      axis.ticks = element_line(linewidth = 0.4),
      panel.grid.major = element_line(colour = "#EAEAEA", linewidth = 0.25),
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(colour = "#444444", lineheight = 1.05),
      plot.tag = element_text(face = "bold", size = base_size + 2),
      legend.title = element_text(face = "bold")
    )
}

host_colours <- c(AM = "#D68142", ECM = "#4E88B7")
soil_shapes <- c(Organic = 16, Mineral = 15)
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
    return(tibble(R2 = NA_real_, F = NA_real_, p_value = NA_real_,
                  n_species = n_species, permutations = NA_integer_))
  }

  observed_group <- as.character(meta$myc_type)
  observed <- one_factor_permanova_stat(distance, observed_group)
  assignments <- combn(seq_len(n_species), n_ecm)
  F_perm <- apply(assignments, 2, function(ecm_index) {
    species_labels <- rep("AM", n_species)
    species_labels[ecm_index] <- "ECM"
    sample_labels <- species_labels[match(as.character(meta$species), species_levels)]
    one_factor_permanova_stat(distance, sample_labels)["F"]
  })
  p_exact <- mean(F_perm >= observed["F"] - 1e-12)
  tibble(
    R2 = unname(observed["R2"]),
    F = unname(observed["F"]),
    p_value = p_exact,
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
  out <- matrix(rep(seq_along(tree_id), each = n_permutations),
                nrow = n_permutations)
  for (pos in positions) {
    swap <- runif(n_permutations) < 0.5
    out[swap, pos[1]] <- pos[2]
    out[swap, pos[2]] <- pos[1]
  }
  out
}

restricted_soil_interaction_test <- function(mat, meta, n_permutations = 9999) {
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
      table = tibble(term = c("Soil horizon", "Host × Soil interaction"),
                     R2 = NA_real_, F = NA_real_, p_value = NA_real_),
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


analyze_guild <- function(guild, idx) {
  mat <- abund[, idx, drop = FALSE]
  positive <- rowSums(mat) > 0
  mat <- mat[positive, , drop = FALSE]
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  meta <- droplevels(env[positive, , drop = FALSE])
  mat <- decostand(mat, method = "total")

  if (nrow(mat) < 8 || ncol(mat) < 2) stop("Insufficient positive data for ", guild)

  distance <- vegdist(mat, method = "bray")
  host <- exact_species_host_test(distance, meta)
  soil <- restricted_soil_interaction_test(mat, meta, n_permutations = 9999)

  ord <- wcmdscale(distance, k = 2, eig = TRUE, add = "lingoes")
  scores <- as.data.frame(ord$points[, 1:2, drop = FALSE])
  names(scores) <- c("PCoA1", "PCoA2")
  positive_eigen <- ord$eig[ord$eig > 0]
  explained <- 100 * ord$eig[1:2] / sum(positive_eigen)
  scores <- bind_cols(meta, scores) |>
    mutate(guild = guild)

  host_row <- host |>
    transmute(
      guild = guild, term = "Host strategy", R2, F, p_value,
      inference_units = paste0(n_species, " species"),
      permutations
    )
  pair_rows <- soil$table |>
    mutate(
      guild = guild,
      inference_units = paste0(soil$n_pairs, " complete positive tree pairs"),
      permutations = 9999L
    ) |>
    select(guild, term, R2, F, p_value, inference_units, permutations)

  list(
    scores = scores,
    explained = explained,
    tests = bind_rows(host_row, pair_rows)
  )
}

guild_results <- lapply(names(guild_idx), function(g) analyze_guild(g, guild_idx[[g]]))
names(guild_results) <- names(guild_idx)
permanova_table <- bind_rows(lapply(guild_results, `[[`, "tests"))

make_panel <- function(guild) {
  res <- guild_results[[guild]]
  tests <- res$tests
  get_test <- function(term_name) filter(tests, .data$term == .env$term_name)
  host <- get_test("Host strategy")
  soil <- get_test("Soil horizon")
  interaction <- get_test("Host × Soil interaction")
  subtitle <- paste0(
    "Host: R²=", sprintf("%.3f", host$R2),
    ", P=", format_p(host$p_value),
    "\nSoil: R²=", sprintf("%.3f", soil$R2),
    ", P=", format_p(soil$p_value),
    "\nHost × Soil: R²=", sprintf("%.3f", interaction$R2),
    ", P=", format_p(interaction$p_value)
  )

  ggplot(res$scores, aes(PCoA1, PCoA2, colour = myc_type, shape = layer)) +
    geom_hline(yintercept = 0, colour = "#B5B5B5", linewidth = 0.3) +
    geom_vline(xintercept = 0, colour = "#B5B5B5", linewidth = 0.3) +
    geom_point(size = 1.65, alpha = 0.82) +
    scale_colour_manual(values = host_colours, name = "Host strategy") +
    scale_shape_manual(values = soil_shapes, name = "Soil horizon") +
    labs(
      x = paste0("PCoA1 (", sprintf("%.1f", res$explained[1]), "%)"),
      y = paste0("PCoA2 (", sprintf("%.1f", res$explained[2]), "%)"),
      title = guild_titles[guild], subtitle = subtitle
    ) +
    theme_fe(7.1) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold", size = 8.4),
      plot.subtitle = element_text(size = 6.2, lineheight = 1.0)
    )
}

figure3 <- (
  make_panel("AMF") | make_panel("EMF")
) / (
  make_panel("Saprotrophs") | make_panel("Plant_pathogens")
) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "PCoA of fungal communities by functional guild",
    subtitle = paste0(
      "Composition is conditional on guild detection. Host uses exact species-level permutations; ",
      "Soil and Host × Soil use within-tree restricted permutations."
    ),
    tag_levels = "A",
    theme = theme(
      plot.title = element_text(face = "bold", size = 10.5),
      plot.subtitle = element_text(size = 7.0)
    )
  ) &
  theme(
    legend.position = "bottom",
    plot.tag = element_text(face = "bold", size = 9.0)
  )

print(figure3)
cat("\nFigure 3 hierarchical PERMANOVA results (raw P values):\n")
print(permanova_table, n = Inf)
