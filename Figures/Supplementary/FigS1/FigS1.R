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
  library(ggplot2)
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



guild_matrix <- as.matrix(dat[names(guild_idx)])
pseudocount <- min(guild_matrix[guild_matrix > 0]) / 2
state_dat <- dat |>
  mutate(
    mutualists = AMF + EMF,
    x_state = log((mutualists + pseudocount) / (Plant_pathogens + pseudocount)),
    y_state = log((Saprotrophs + pseudocount) / (mutualists + pseudocount))
  )

state_fit <- function(d, label) {
  m <- lm(y_state ~ x_state, data = d)
  s <- summary(m)
  tibble(
    group = label,
    r2 = s$r.squared,
    p = coef(s)["x_state", "Pr(>|t|)"]
  )
}

state_x_range <- range(state_dat$x_state, na.rm = TRUE)
state_y_range <- range(state_dat$y_state, na.rm = TRUE)
state_stats <- bind_rows(
  state_fit(state_dat, "All"),
  state_fit(filter(state_dat, myc_type == "AM"), "AM"),
  state_fit(filter(state_dat, myc_type == "ECM"), "ECM")
) |>
  mutate(
    x = state_x_range[1] + 0.04 * diff(state_x_range),
    y = state_y_range[2] -
      c(All = 0.08, AM = 0.16, ECM = 0.24)[group] * diff(state_y_range),
    label = paste0(
      group, ": descriptive R2=", sprintf("%.2f", r2), ", P*=",
      ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))
    ),
    colour_key = factor(group, levels = c("All", "AM", "ECM"))
  )

p_state <- ggplot(state_dat, aes(x_state, y_state, colour = myc_type)) +
  geom_hline(yintercept = 0, colour = "#AAAAAA", linewidth = 0.35) +
  geom_vline(xintercept = 0, colour = "#AAAAAA", linewidth = 0.35) +
  geom_point(size = 1.8, alpha = 0.62) +
  geom_smooth(aes(group = 1), method = "lm", se = FALSE,
              colour = "#3A3A3A", linewidth = 0.75) +
  geom_smooth(data = filter(state_dat, myc_type == "AM"), method = "lm", se = FALSE,
              colour = host_colours["AM"], linewidth = 0.65) +
  geom_smooth(data = filter(state_dat, myc_type == "ECM"), method = "lm", se = FALSE,
              colour = host_colours["ECM"], linewidth = 0.65) +
  geom_text(
    data = state_stats,
    aes(x = x, y = y, label = label, colour = colour_key),
    inherit.aes = FALSE, hjust = 0, size = 2.55, show.legend = FALSE
  ) +
  scale_colour_manual(
    values = c(AM = unname(host_colours["AM"]),
               ECM = unname(host_colours["ECM"]),
               All = "#3A3A3A"),
    breaks = c("AM", "ECM"), name = "Tree strategy"
  ) +
  guides(
    colour = guide_legend(
      override.aes = list(linetype = 0, shape = 16, size = 2.2, alpha = 0.8)
    )
  ) +
  labs(
    x = "log[(AMF + EMF) / plant pathogens]",
    y = "log[saprotrophs / (AMF + EMF)]",
    title = "Functional-guild allocation",
    subtitle = paste(
      "P* is the naive slope P value and is retained for description only;",
      "both axes contain AMF + EMF, so P* is not used for ecological inference."
    )
  ) +
  theme_fe(7.3) +
  theme(
    legend.position = "right",
    legend.direction = "vertical",
    legend.box.margin = margin(t = 0, r = 2, b = 0, l = 3)
  )


print(p_state)

