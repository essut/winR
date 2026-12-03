#!/usr/bin/env Rscript
library(readxl)
library(ggplot2)

## Load all functions by running everything from line 6-15
get_nth_highest_allele_count <- function(
  mhap.filtered.sum.unique.alleles.per.marker,
  n
) {
  aggregate(
    allele ~ sample_id,
    mhap.filtered.sum.unique.alleles.per.marker,
    function(x) sort(x, decreasing = TRUE)[n]
  )
}

## Run the commands below step-by-step
## Change FIXME lines to the appropriate parameters

# FIXME: change to folder to store outputs
output.dir <- "location/to/naive_COI"
dir.create(output.dir, recursive = TRUE)

# FIXME: change to path of filtered microhaplotype data
mhap.filtered <- read.delim("location/to/data/mhap_filtered.tsv")

mhap.filtered.sum.unique.alleles.per.marker <- aggregate(
  allele ~ sample_id + locus,
  mhap.filtered,
  function(x) length(unique(x))
)

mhap.filtered.naive.COI <- get_nth_highest_allele_count(
  mhap.filtered.sum.unique.alleles.per.marker,
  1
)
names(mhap.filtered.naive.COI)[2] <- "naive_COI"

mhap.filtered.naive.COI.file <- paste0(output.dir, "/", "mhap_naive_COI.tsv")

write.table(
  mhap.filtered.naive.COI,
  file = mhap.filtered.naive.COI.file,
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)

mhap.filtered.offset.naive.COI <- get_nth_highest_allele_count(
  mhap.filtered.sum.unique.alleles.per.marker,
  2
)
names(mhap.filtered.offset.naive.COI)[2] <- "offset_naive_COI"

mhap.filtered.offset.naive.COI.file <- paste0(
  output.dir,
  "/",
  "mhap_offset_naive_COI.tsv"
)

write.table(
  mhap.filtered.offset.naive.COI,
  file = mhap.filtered.offset.naive.COI.file,
  quote = FALSE,
  sep = "\t",
  row.names = FALSE
)


# FIXME: change to path to metadata
metadata_file <- "location/to/metadata.xlsx"

# FIXME: adjust based on file format
metadata <- read_excel(metadata_file)

# FIXME: change according sample and group column in metadata
metadata.sample.column <- "ID"
metadata.group.column <- "Year"

mhap.filtered.naive.COI.meta <- merge(
  mhap.filtered.naive.COI,
  metadata,
  by.x = "sample_id",
  by.y = metadata.sample.column
)
mhap.filtered.offset.naive.COI.meta <- merge(
  mhap.filtered.offset.naive.COI,
  metadata,
  by.x = "sample_id",
  by.y = metadata.sample.column
)


mhap.filtered.naive.COI.meta.summary <- aggregate(
  as.formula(paste("naive_COI ~", metadata.group.column)),
  mhap.filtered.naive.COI.meta,
  summary
)
mhap.filtered.naive.COI.meta.summary <- cbind(
  mhap.filtered.naive.COI.meta.summary[[metadata.group.column]],
  as.data.frame(mhap.filtered.naive.COI.meta.summary[["naive_COI"]])
)
names(mhap.filtered.naive.COI.meta.summary)[1] <- metadata.group.column

mhap.filtered.naive.COI.meta.summary.file <- paste0(
  output.dir,
  "/",
  "mhap_naive_COI_summary.csv"
)

write.csv(
  mhap.filtered.naive.COI.meta.summary,
  file = mhap.filtered.naive.COI.meta.summary.file,
  row.names = FALSE
)

mhap.filtered.offset.naive.COI.meta.summary <- aggregate(
  as.formula(paste("offset_naive_COI ~", metadata.group.column)),
  mhap.filtered.offset.naive.COI.meta,
  summary
)
mhap.filtered.offset.naive.COI.meta.summary <- cbind(
  mhap.filtered.offset.naive.COI.meta.summary[[metadata.group.column]],
  as.data.frame(mhap.filtered.offset.naive.COI.meta.summary[[
    "offset_naive_COI"
  ]])
)
names(mhap.filtered.offset.naive.COI.meta.summary)[1] <- metadata.group.column

mhap.filtered.offset.naive.COI.meta.summary.file <- paste0(
  output.dir,
  "/",
  "mhap_offset_naive_COI_summary.csv"
)

write.csv(
  mhap.filtered.offset.naive.COI.meta.summary,
  file = mhap.filtered.offset.naive.COI.meta.summary.file,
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


mhap.filtered.naive.coi.plot.file <- paste0(
  output.dir,
  "/",
  "mhap_naive_COI.pdf"
)

# FIXME: adjust plotting template if necessary
pdf(file = mhap.filtered.naive.coi.plot.file, width = 4, height = 4)

ggplot(
  mhap.filtered.naive.COI.meta,
  aes(x = as.factor(.data[[metadata.group.column]]), y = naive_COI)
) +
  geom_jitter(
    aes(colour = as.factor(.data[[metadata.group.column]])),
    width = 0.3,
    height = 0.2,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  geom_boxplot(fill = NA, outlier.shape = NA) +
  xlab(metadata.group.column) +
  ylab("Naive complexity of infection") +
  theme_classic() +
  scale_y_continuous(
    breaks = 1:ceiling(max(mhap.filtered.naive.COI.meta[["naive_COI"]]))
  ) +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()


mhap.filtered.offset.naive.coi.plot.file <- paste0(
  output.dir,
  "/",
  "mhap_offset_naive_COI.pdf"
)

# FIXME: adjust plotting template if necessary
pdf(file = mhap.filtered.offset.naive.coi.plot.file, width = 4, height = 4)

ggplot(
  mhap.filtered.offset.naive.COI.meta,
  aes(x = as.factor(.data[[metadata.group.column]]), y = offset_naive_COI)
) +
  geom_jitter(
    aes(colour = as.factor(.data[[metadata.group.column]])),
    width = 0.3,
    height = 0.2,
    alpha = 0.5,
    show.legend = FALSE
  ) +
  geom_boxplot(fill = NA, outlier.shape = NA) +
  xlab(metadata.group.column) +
  ylab("Offset naive complexity of infection") +
  theme_classic() +
  scale_y_continuous(
    breaks = 1:ceiling(max(mhap.filtered.offset.naive.COI.meta[[
      "offset_naive_COI"
    ]]))
  ) +
  scale_colour_manual(breaks = levels(z), values = palette)

dev.off()
