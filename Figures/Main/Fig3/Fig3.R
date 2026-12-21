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


figure_kind <- "FIG3"
SAVE_FIGURE <- FALSE
SAVE_RESULTS <- FALSE
package_root <- normalizePath(Sys.getenv("FOREST_PACKAGE", unset = "."), mustWork = TRUE)
figure_dir <- file.path(package_root, "Figures", "Main", "Fig3")
original_scripts <- file.path(figure_dir, "input_scripts")

required <- c("readxl", "dplyr", "tidyr", "ggplot2", "vegan", "patchwork")
missing <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install missing R packages: ", paste(missing, collapse = ", "))
set.seed(42)
suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(ggplot2); library(vegan); library(patchwork)
})
env_path <- file.path(package_root, "data", "evn-146.xlsx")
asv_path <- file.path(package_root, "data", "ASV_troph_RA-146.csv")
source_name <- if (figure_kind == "FIG3") "Fig3_original.R" else "FigS6_original.R"
script_path <- file.path(original_scripts, source_name)
paths <- c(env_path, asv_path, script_path)
if (any(!file.exists(paths))) stop("Input file(s) not found:\n", paste(paths[!file.exists(paths)], collapse="\n"))

# Compute shifts using all guild-positive samples for PCoA and all positive axes.
meta <- as.data.frame(readxl::read_excel(env_path, sheet = "Sheet2"))
asv <- read.csv(asv_path, check.names = FALSE, stringsAsFactors = FALSE)
samples <- names(asv)[-(1:26)]
stopifnot(length(samples) == 146L, !anyDuplicated(samples),
          !anyDuplicated(meta$sample), setequal(meta$sample, samples))
empty <- is.na(asv$ASV) | trimws(as.character(asv$ASV)) == ""
if (any(empty)) {
  stopifnot(all(is.na(as.matrix(asv[empty, samples, drop = FALSE]))))
  asv <- asv[!empty, , drop = FALSE]
}
abund <- t(as.matrix(asv[, samples, drop = FALSE]))
storage.mode(abund) <- "numeric"
stopifnot(!anyNA(abund), all(abund >= 0), all(rowSums(abund) > 0))
abund <- abund / rowSums(abund)
meta <- meta[match(rownames(abund), meta$sample), , drop = FALSE]
meta$tree_id <- as.character(meta$Species_abbreviation_tree_number)
meta$species <- as.character(meta$species)
meta$host <- toupper(as.character(meta$type))
meta$layer <- as.character(meta$core_type)
stopifnot(all(meta$host %in% c("AM", "ECM")), all(meta$layer %in% c("Organic", "Mineral")))
primary <- ifelse(is.na(asv$primary), "", as.character(asv$primary))
guilds <- list(AMF = primary == "arbuscular_mycorrhizal",
               EMF = primary == "ectomycorrhizal",
               Saprotrophs = grepl("saprotroph", primary, ignore.case = TRUE),
               Plant_pathogens = primary == "plant_pathogen",
               Whole_community = rep(TRUE, nrow(asv)))

shift_test <- function(guild, mask) {
  mat <- abund[, mask, drop = FALSE]
  positive <- rowSums(mat) > 0
  m <- meta[positive, , drop = FALSE]
  mat <- mat[positive, , drop = FALSE]
  mat <- mat[, colSums(mat) > 0, drop = FALSE]
  mat <- vegan::decostand(mat, method = "total")
  ord <- vegan::wcmdscale(vegan::vegdist(mat, method = "bray"), eig = TRUE, add = "lingoes")
  coords <- as.matrix(ord$points)
  paired <- m |> group_by(tree_id) |> filter(n() == 2, n_distinct(layer) == 2) |> ungroup()
  mineral <- paired |> filter(layer == "Mineral") |> arrange(tree_id)
  organic <- paired |> filter(layer == "Organic") |> arrange(tree_id)
  stopifnot(identical(mineral$tree_id, organic$tree_id),
            identical(mineral$species, organic$species), identical(mineral$host, organic$host))
  shift <- coords[match(organic$sample, m$sample), , drop = FALSE] -
           coords[match(mineral$sample, m$sample), , drop = FALSE]
  species <- mineral |> distinct(species, host) |> arrange(species)
  stopifnot(!anyDuplicated(species$species))
  n <- nrow(shift); n_ecm <- sum(species$host == "ECM")
  if (n < 4 || n_ecm == 0 || n_ecm == nrow(species)) stop("Shift test not estimable: ", guild)
  stat <- function(host) {
    center <- colMeans(shift)
    groups <- split(seq_len(n), host)
    total <- sum(sweep(shift, 2, center, "-")^2)
    between <- sum(vapply(groups, function(i)
      length(i) * sum((colMeans(shift[i, , drop = FALSE]) - center)^2), numeric(1)))
    c(F = between / ((total - between) / (n - 2)), R2 = between / total)
  }
  observed <- stat(mineral$host)
  allocations <- combn(seq_len(nrow(species)), n_ecm)
  permuted_F <- apply(allocations, 2, function(ii) {
    labels <- rep("AM", nrow(species)); labels[ii] <- "ECM"
    stat(labels[match(mineral$species, species$species)])["F"]
  })
  stopifnot(all(is.finite(permuted_F)))
  check <- vegan::adonis2(dist(shift) ~ factor(mineral$host), permutations = 0)
  stopifnot(abs(check$R2[1] - observed["R2"]) < 1e-9,
            abs(check$F[1] - observed["F"]) < 1e-9)
  data.frame(guild = guild, R2 = unname(observed["R2"]),
             F = unname(observed["F"]), P = mean(permuted_F >= observed["F"] - 1e-10),
             n_pairs = n, n_species = nrow(species), n_allocations = ncol(allocations),
             positive_axes = ncol(coords))
}
selected <- if (figure_kind == "FIG3") c("AMF", "EMF", "Saprotrophs", "Plant_pathogens") else "Whole_community"
shift_results <- do.call(rbind, lapply(selected, function(g) shift_test(g, guilds[[g]])))
cat("Species-level shift results (full precision):\n")
print(shift_results, row.names = FALSE)

# Use the original PCoA and Host/Soil analyses; never use their old interaction.
original <- new.env(parent = globalenv())
original$print <- function(x, ...) {
  if (inherits(x, "ggplot") || inherits(x, "patchwork")) return(invisible(x))
  base::print(x, ...)
}
old_wd <- getwd()
tryCatch({ setwd(package_root); invisible(capture.output(sys.source(script_path, envir = original))) },
         finally = setwd(old_wd))
format_p <- function(p) if (is.na(p)) "P=NA" else if (p < 0.001) "P<0.001" else sprintf("P=%.3f", p)
line <- function(label, r2, p) sprintf("%s: R²=%.3f, %s", label, r2, format_p(p))

if (figure_kind == "FIG3") {
  titles <- c(AMF = "AMF", EMF = "EMF", Saprotrophs = "Saprotrophs", Plant_pathogens = "Plant pathogens")
  make_panel <- function(g) {
    res <- original$guild_results[[g]]
    host <- res$tests[res$tests$term == "Host strategy", ]
    soil <- res$tests[res$tests$term == "Soil horizon", ]
    sh <- shift_results[shift_results$guild == g, ]
    stopifnot(nrow(host) == 1, nrow(soil) == 1, nrow(sh) == 1)
    subtitle <- paste(line("Host", host$R2, host$p_value),
                      line("Soil", soil$R2, soil$p_value),
                      line("Shift test", sh$R2, sh$P), sep = "\n")
    ggplot(res$scores, aes(PCoA1, PCoA2, colour = myc_type, shape = layer)) +
      geom_hline(yintercept = 0, colour = "#B5B5B5", linewidth = 0.3) +
      geom_vline(xintercept = 0, colour = "#B5B5B5", linewidth = 0.3) +
      geom_point(size = 1.65, alpha = 0.82) +
      scale_colour_manual(values = c(AM = "#D68142", ECM = "#4E88B7"), name = "Host strategy") +
      scale_shape_manual(values = c(Organic = 16, Mineral = 15), name = "Soil horizon") +
      labs(title = unname(titles[g]), subtitle = subtitle,
           x = sprintf("PCoA1 (%.1f%%)", res$explained[1]),
           y = sprintf("PCoA2 (%.1f%%)", res$explained[2])) +
      original$theme_fe(7.1) +
      theme(legend.position = "bottom", plot.title = element_text(face = "bold", size = 8.4),
            plot.subtitle = element_text(size = 6.2, lineheight = 1),
            plot.tag = element_text(face = "bold", size = 9))
  }
  figure <- ((make_panel("AMF") | make_panel("EMF")) /
             (make_panel("Saprotrophs") | make_panel("Plant_pathogens"))) +
    plot_layout(guides = "collect") + plot_annotation(tag_levels = "a") &
    theme(legend.position = "bottom", plot.tag = element_text(face = "bold", size = 9))
  export_name <- "Fig3.tiff"; export_width <- 9; export_height <- 7
} else {
  tests <- original$permanova_tbl
  host <- tests[tests$term == "Host strategy", ]
  soil <- tests[tests$term == "Soil horizon", ]
  sh <- shift_results[shift_results$guild == "Whole_community", ]
  stopifnot(nrow(host) == 1, nrow(soil) == 1, nrow(sh) == 1)
  subtitle <- paste(line("Host", host$R2, host$p_value),
                    line("Soil", soil$R2, soil$p_value),
                    line("Shift test", sh$R2, sh$P), sep = "\n")
  figure <- original$figS5 + labs(subtitle = subtitle)
  export_name <- "FigS6.tiff"; export_width <- 7; export_height <- 6
}
print(figure)
# Save only the Host, Soil and new species-level shift results used in the figure.
old_tests <- if (figure_kind == "FIG3") original$permanova_table else original$permanova_tbl
old_tests <- old_tests[old_tests$term %in% c("Host strategy", "Soil horizon"), ]
new_tests <- data.frame(
  guild = ifelse(shift_results$guild == "Whole_community", "All fungi", shift_results$guild),
  term = "Species-level shift test", R2 = shift_results$R2, F = shift_results$F,
  p_value = shift_results$P,
  inference_units = paste0(shift_results$n_species, " species; ", shift_results$n_pairs, " pairs"),
  permutations = shift_results$n_allocations
)
tests_for_figure <- dplyr::bind_rows(old_tests, new_tests)
if (SAVE_RESULTS && figure_kind == "FIG3") {
  scores <- dplyr::bind_rows(lapply(original$guild_results, function(x) x$scores))
  write.csv(scores, file.path(figure_dir, "Fig3_pcoa_scores.csv"), row.names = FALSE)
  write.csv(tests_for_figure, file.path(figure_dir, "Fig3_permanova_table.csv"), row.names = FALSE)
} else if (SAVE_RESULTS) {
  write.csv(original$scores_all, file.path(figure_dir, "FigS6_pcoa_scores.csv"), row.names = FALSE)
  write.csv(tests_for_figure, file.path(figure_dir, "FigS6_permanova_table.csv"), row.names = FALSE)
}
if (SAVE_RESULTS) write.csv(shift_results, file.path(figure_dir, paste0(if (figure_kind == "FIG3") "Fig3" else "FigS6", "_shift_details.csv")), row.names = FALSE)
if (SAVE_FIGURE) {
  export_file <- file.path(figure_dir, export_name)
  ggplot2::ggsave(export_file, plot = figure, device = "tiff", width = export_width,
                  height = export_height, units = "in", dpi = 600, bg = "white")
  if (Sys.info()[["sysname"]] == "Darwin" && nzchar(Sys.which("sips"))) {
    status <- system2("sips", c("-s", "dpiWidth", "600", "-s", "dpiHeight", "600", shQuote(export_file)),
                      stdout = FALSE, stderr = FALSE)
    if (status != 0) warning("Could not update TIFF resolution metadata.")
  }
}
