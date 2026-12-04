#!/usr/bin/env Rscript
library(readxl)
library(ggplot2)

## Load all functions by running everything from line 6-58
calculate.high.complexity.prevalence <- function(
  complexity.status,
  metadata.group.column
) {
  n.high.complexity <- aggregate(
    complexity.status[["mean_nallele_complexity"]] %in% "high",
    complexity.status[metadata.group.column],
    sum
  )
  n.complexity <- aggregate(
    complexity.status[["mean_nallele_complexity"]],
    complexity.status[metadata.group.column],
    length
  )

  high.complexity.prevalence <- merge(
    n.high.complexity,
    n.complexity,
    by = metadata.group.column,
    sort = FALSE
  )
  names(high.complexity.prevalence)[2:3] <- c(
    "n_high_complexity",
    "n_complexity"
  )

  htests <- tapply(
    high.complexity.prevalence,
    high.complexity.prevalence[[metadata.group.column]],
    function(x) binom.test(x[["n_high_complexity"]], x[["n_complexity"]])
  )

  high.complexity.prevalence <- data.frame(
    metadata.group.column = names(htests),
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
  names(high.complexity.prevalence)[
    names(high.complexity.prevalence) %in% "metadata.group.column"
  ] <- metadata.group.column

  return(high.complexity.prevalence)
}


## Run the commands below step-by-step
## Change FIXME lines to the appropriate parameters

# FIXME: change to folder to store outputs
output.dir <- "location/to/mean_nallele"
dir.create(output.dir, recursive = TRUE)

# FIXME: change to path of filtered microhaplotype data
mhap.filtered <- read.delim("location/to/data/mhap_filtered.tsv")

mhap.filtered.sum.unique.alleles.per.marker <- aggregate(
  allele ~ sample_id + locus,
  mhap.filtered,
  function(x) length(unique(x))
)

mhap.filtered.mean.nallele <- aggregate(
  allele ~ sample_id,
  mhap.filtered.sum.unique.alleles.per.marker,
  mean
)
names(mhap.filtered.mean.nallele)[2] <- "mean_nallele"

mhap.filtered.mean.nallele.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele.tsv"
)

write.table(
  mhap.filtered.mean.nallele,
  file = mhap.filtered.mean.nallele.file,
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)


# FIXME: change to path to metadata
metadata.file <- "location/to/metadata.xlsx"

# FIXME: adjust based on file format
metadata <- read_excel(metadata.file)

# FIXME: change according sample and group column in metadata
metadata.sample.column <- "ID"
metadata.group.column <- "Year"

mhap.filtered.mean.nallele.meta <- merge(
  mhap.filtered.mean.nallele,
  metadata,
  by.x = "sample_id",
  by.y = metadata.sample.column
)

mhap.filtered.mean.nallele.meta.summary <- aggregate(
  as.formula(paste("mean_nallele ~", metadata.group.column)),
  mhap.filtered.mean.nallele.meta,
  summary
)
mhap.filtered.mean.nallele.meta.summary <- cbind(
  mhap.filtered.mean.nallele.meta.summary[[metadata.group.column]],
  as.data.frame(mhap.filtered.mean.nallele.meta.summary[["mean_nallele"]])
)
names(mhap.filtered.mean.nallele.meta.summary)[1] <- metadata.group.column

mhap.filtered.mean.nallele.meta.summary.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_summary.csv"
)

write.csv(
  mhap.filtered.mean.nallele.meta.summary,
  file = mhap.filtered.mean.nallele.meta.summary.file,
  row.names = FALSE
)


## setup colours here
z <- as.factor(metadata[[metadata.group.column]])

# FIXME: select the colour palette according to the number of groups
# The "Tableau 10" colour palette can accommodate up to 10 groups (default)
# There are also "ggplot2" and other palettes from `palette.pals()`
# The "Polychrome 36" colour palette can accommodate up to 36 groups
# You can also specify your own colour palette to use
nlevels(z)

cols <- palette.colors(palette = "Tableau 10")

palette <- setNames(cols[1:nlevels(z)], levels(z))


mhap.filtered.mean.nallele.meta.plot.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_summary.pdf"
)

# FIXME: adjust size (in inches) of mean number of alleles plot
pdf(file = mhap.filtered.mean.nallele.meta.plot.file, width = 4, height = 4)

ggplot(
  mhap.filtered.mean.nallele.meta,
  aes(x = as.factor(.data[[metadata.group.column]]), y = mean_nallele)
) +
  geom_jitter(
    aes(colour = as.factor(.data[[metadata.group.column]])),
    width = 0.3,
    height = 0,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  geom_boxplot(fill = NA, outlier.shape = NA) +
  xlab(metadata.group.column) +
  ylab("Mean number of alleles") +
  theme_classic() +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()


# FIXME: determine cutoff of high complexity infection based on mean number of alleles
high.complexity.mean.nallele.cutoff <- 1.05

mhap.filtered.mean.nallele.sorted.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_sorted.pdf"
)

# FIXME: adjust size (in inches) of mean number of alleles plot
pdf(file = mhap.filtered.mean.nallele.sorted.file, width = 4, height = 4)
par(mar = c(1, 4, 1, 1) + 0.1)
plot(
  sort(mhap.filtered.mean.nallele[["mean_nallele"]]),
  ylab = "Mean number of alleles",
  xaxt = "n",
  xlab = NA
)
abline(h = high.complexity.mean.nallele.cutoff, col = "red", lt = "dashed")
dev.off()

mhap.filtered.mean.nallele[["mean_nallele_complexity"]] <- ifelse(
  mhap.filtered.mean.nallele[["mean_nallele"]] >
    high.complexity.mean.nallele.cutoff,
  "high",
  "low"
)

mhap.filtered.mean.nallele.complexity.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_complexity_status.tsv"
)

mhap.filtered.mean.nallele.complexity <- mhap.filtered.mean.nallele[, c(
  "sample_id",
  "mean_nallele_complexity"
)]

write.table(
  mhap.filtered.mean.nallele.complexity,
  file = mhap.filtered.mean.nallele.complexity.file,
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)

mhap.filtered.mean.nallele.complexity.meta <- merge(
  mhap.filtered.mean.nallele.complexity,
  metadata,
  by.x = "sample_id",
  by.y = metadata.sample.column
)

mhap.filtered.mean.nallele.meta.high.complexity.prevalence <- calculate.high.complexity.prevalence(
  mhap.filtered.mean.nallele.complexity.meta,
  metadata.group.column
)

mhap.filtered.mean.nallele.meta.high.complexity.prevalence.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_high_complexity_prevalence.csv"
)

write.csv(
  mhap.filtered.mean.nallele.meta.high.complexity.prevalence,
  file = mhap.filtered.mean.nallele.meta.high.complexity.prevalence.file,
  row.names = FALSE
)


mhap.filtered.mean.nallele.meta.high.complexity.prevalence.plot.file <- paste0(
  output.dir,
  "/",
  "mhap_mean_nallele_high_complexity_prevalence.pdf"
)

# FIXME: adjust size (in inches) of high complexity prevalence by mean nallele plot
pdf(
  file = mhap.filtered.mean.nallele.meta.high.complexity.prevalence.plot.file,
  width = 5,
  height = 5
)

ggplot(
  mhap.filtered.mean.nallele.meta.high.complexity.prevalence,
  aes(
    x = as.factor(.data[[metadata.group.column]]),
    y = pc_high_complexity,
    colour = as.factor(.data[[metadata.group.column]])
  )
) +
  geom_errorbar(
    aes(ymin = CI_lower_95, ymax = CI_upper_95),
    linewidth = 1,
    show.legend = FALSE
  ) +
  geom_point(size = 4, show.legend = FALSE) +
  ylim(c(0, 100)) +
  xlab(metadata.group.column) +
  ylab("Prevalence of high complexity infection by mean nallele (%)") +
  theme_classic() +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()
