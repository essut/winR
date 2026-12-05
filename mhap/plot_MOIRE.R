#!/usr/bin/env Rscript
library(readxl)
library(ggplot2)

## Load all functions by running everything from line 6-58
calculate_high_complexity_prevalence <- function(
  complexity_status,
  metadata_group_column
) {
  n_high_complexity <- aggregate(
    complexity_status[["effective_COI_complexity"]] %in% "high",
    complexity_status[metadata_group_column],
    sum
  )
  n_complexity <- aggregate(
    complexity_status[["effective_COI_complexity"]],
    complexity_status[metadata_group_column],
    length
  )

  high_complexity_prevalence <- merge(
    n_high_complexity,
    n_complexity,
    by = metadata_group_column,
    sort = FALSE
  )
  names(high_complexity_prevalence)[2:3] <- c(
    "n_high_complexity",
    "n_complexity"
  )

  htests <- tapply(
    high_complexity_prevalence,
    high_complexity_prevalence[[metadata_group_column]],
    function(x) binom.test(x[["n_high_complexity"]], x[["n_complexity"]])
  )

  high_complexity_prevalence <- data.frame(
    metadata_group_column = names(htests),
    n_high_complexity = vapply(
      htests,
      function(x) x[["statistic"]],
      numeric(1)
    ),
    n_complexity = vapply(htests, function(x) x[["parameter"]], numeric(1)),
    pc_high_complexity = 100 *
      vapply(htests, function(x) x[["estimate"]], numeric(1)),
    CI_lower_95 = 100 *
      vapply(htests, function(x) x[["conf.int"]], numeric(2))[1, ],
    CI_upper_95 = 100 *
      vapply(htests, function(x) x[["conf.int"]], numeric(2))[2, ]
  )
  names(high_complexity_prevalence)[
    names(high_complexity_prevalence) %in% "metadata_group_column"
  ] <- metadata_group_column

  return(high_complexity_prevalence)
}


## Run the commands below step-by-step
## Change FIXME lines to the appropriate parameters

# FIXME: change to folder to store outputs
output_dir <- "location/to/MOIRE"
dir.create(output_dir, recursive = TRUE)

# FIXME: change to path to metadata
metadata_file <- "location/to/metadata.xlsx"

# FIXME: adjust based on file format
metadata <- read_excel(metadata_file)


# FIXME: change to path of effective COI summary
effective_coi_summary_file <- "location/to/MOIRE/mhap_effective_COI_summary.tsv"

effective_coi_summary <- read.delim(effective_coi_summary_file)

# FIXME: change to path of effective COI complexity status
effective_coi_complexity_status_file <- "location/to/MOIRE/mhap_effective_COI_complexity_status.tsv"

effective_coi_complexity_status <- read.delim(
  effective_coi_complexity_status_file
)


# FIXME: change according sample and group column in metadata
metadata_sample_column <- "ID"
metadata_group_column <- "Year"

effective_coi_summary <- merge(
  effective_coi_summary,
  metadata,
  by.x = "sample_id",
  by.y = metadata_sample_column
)

effective_coi_complexity_status <- merge(
  effective_coi_complexity_status,
  metadata,
  by.x = "sample_id",
  by.y = metadata_sample_column
)

## STOP and check the number of samples remaining after the previous steps

## setup colours here
z <- as.factor(metadata[[metadata_group_column]])

# FIXME: select the colour palette according to the number of groups
# The "Tableau 10" colour palette can accommodate up to 10 groups (default)
# There are also "ggplot2" and other palettes from `palette.pals()`
# The "Polychrome 36" colour palette can accommodate up to 36 groups
# You can also specify your own colour palette to use
nlevels(z)

cols <- palette.colors(palette = "Tableau 10")

palette <- setNames(cols[1:nlevels(z)], levels(z))


effective_coi_plot_file <- paste0(output_dir, "/", "mhap_effective_COI.pdf")

# FIXME: adjust plotting template if necessary
pdf(file = effective_coi_plot_file, width = 4, height = 4)

ggplot(
  effective_coi_summary,
  aes(
    x = as.factor(.data[[metadata_group_column]]),
    y = post_effective_coi_mean
  )
) +
  geom_jitter(
    aes(colour = as.factor(.data[[metadata_group_column]])),
    width = 0.3,
    height = 0,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  geom_boxplot(fill = NA, outlier.shape = NA) +
  xlab(metadata_group_column) +
  ylab("Effective complexity of infection") +
  theme_classic() +
  scale_y_continuous(
    breaks = 1:ceiling(max(effective_coi_summary[["post_effective_coi_mean"]]))
  ) +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()


effective_coi_high_complexity_prevalence <- calculate_high_complexity_prevalence(
  effective_coi_complexity_status,
  metadata_group_column
)

effective_coi_high_complexity_prevalence_file <- paste0(
  output_dir,
  "/",
  "mhap_effective_COI_high_complexity_prevalence.csv"
)

write.csv(
  effective_coi_high_complexity_prevalence,
  file = effective_coi_high_complexity_prevalence_file,
  row.names = FALSE
)


effective_coi_high_complexity_prevalence_plot_file <- paste0(
  output_dir,
  "/",
  "mhap_effective_COI_high_complexity_prevalence.pdf"
)

# FIXME: adjust size (in inches) of high complexity prevalence by effective COI plot
pdf(
  file = effective_coi_high_complexity_prevalence_plot_file,
  width = 5,
  height = 5
)

ggplot(
  effective_coi_high_complexity_prevalence,
  aes(
    x = as.factor(.data[[metadata_group_column]]),
    y = pc_high_complexity,
    colour = as.factor(.data[[metadata_group_column]])
  )
) +
  geom_errorbar(
    aes(ymin = CI_lower_95, ymax = CI_upper_95),
    linewidth = 1,
    show.legend = FALSE
  ) +
  geom_point(size = 4, show.legend = FALSE) +
  ylim(c(0, 100)) +
  xlab(metadata_group_column) +
  ylab("Prevalence of high complexity infection by effective COI (%)") +
  theme_classic() +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()
