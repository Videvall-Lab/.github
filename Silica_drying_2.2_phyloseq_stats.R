save.image("~/Library/CloudStorage/Dropbox/PhD/Bioinformatics/Workspaces/12S_methodstudy_final_env.RData")
load("~/Library/CloudStorage/Dropbox/PhD/Bioinformatics/Workspaces/12S_methodstudy_final_env.RData")


######################################################################################################
# Silica bead drying as a suitable preservation method for animal microbiome- and diet metabarcoding #
######################################################################################################

# C. Enkvist & E. Videvall, 2026
# Script 2, 12S diet analysis

# Raw data will be available under project under accession nr PRJEB130754 on ENA

####################################
# Import diet data from Obitools 4 #
####################################

library(tidyverse)
library(phyloseq)
library(Biostrings)
library(vegan)
library(readxl)
library(patchwork)
library(pairwiseAdonis)

diet_tax <- read_csv("~/Documents/PhD/diet_obitools/obitag/allsamples.taxonomy.csv")

diet_tax[,25] <- diet_tax$id
colnames(diet_tax)[25] <- "original_id"

# replace with shorter ID's (Variant 1, 2 etc.)
diet_tax$id <- paste0("VAR", rownames(diet_tax))
diet_tax

diet_long <- read_csv("~/Documents/PhD/diet_obitools/obitag/allsamples.long.csv")

diet_long

colnames(diet_long)[3] <- "reads"

diet_long[,1]
diet_tax$original_id

samples <- diet_long$sample

# Match variant IDs and simplify sample names
diet_long$id <- diet_tax$id[
  match(diet_long$id, diet_tax$original_id)
]

# Simplify sample names
diet_long$sample <- sub(
  "(P37467_[0-9]+).*", "\\1", diet_long$sample
)

otu_diet <- diet_long %>%
  pivot_wider(
    names_from = sample,
    values_from = reads,
    values_fill = 0
  ) %>%
  column_to_rownames("id") %>%
  as.matrix()

dim(otu_diet) # 1404  281

# apply correct tax labels to the object
tax_diet <- diet_tax %>%
  select(
    id,
    Kingdom = kingdom_name,
    Phylum = phylum_name,
    Class = class_name,
    Order = order_name,
    Family = family_name,
    Genus = genus_name,
    Species = species_name
  ) %>%
  column_to_rownames("id") %>%
  as.matrix()

head(tax_diet)

# make refseq obj
refseq_diet <- DNAStringSet(toupper(diet_tax$sequence))
names(refseq_diet) <- diet_tax$id

# make object that contains all info from the assignment
variant_info <- diet_tax %>%
  select(
    id,
    original_id,
    taxid,
    count,
    obitag_rank,
    obitag_bestid,
    obitag_bestmatch,
    obitag_match_count,
    sequence
  )

# load metadata for all sequenced samples (from batch 1)
meta <- read.csv("~/Documents/metadata_12S_batch1.csv", sep=";")

meta <- meta %>%
  as.data.frame() %>%
  column_to_rownames("Seq.ID")

# create ps object
ps_diet<- phyloseq(
  otu_table(otu_diet, taxa_are_rows = TRUE),
  tax_table(tax_diet),
  refseq_diet
)

# Sequenced samples missing from metadata
setdiff(sample_names(ps_diet), rownames(meta)) # should be 0

sample_data(ps_diet) <- sample_data(
  meta[sample_names(ps_diet), , drop = FALSE]
)

ps_diet # cbeck obj. should havw 281 samples for now

sample_sums(ps_diet)[order(-sample_sums(ps_diet))]

############

# Define host read sequences
host_taxa <- c(
  "Gulo gulo", "Guloninae", "Mustelidae",
  "Mustelinae", "Caniformia", "Carnivora"
)

# filter by assignment threshold
keep_variants <- variant_info %>%
  filter(obitag_bestid >= 0.97) %>%
  pull(id)

ps_diet_filt <- prune_taxa(keep_variants, ps_diet)

# remove host and human variants
carnivora <- subset_taxa(ps_diet_filt, Order =="Carnivora")
carnivora

badTaxa <- row.names(tax_table(carnivora)[,1])

allTaxa <- taxa_names(ps_diet_filt)
goodTaxa <- allTaxa[!(allTaxa %in% badTaxa)]
ps_diet_raw <- prune_taxa(goodTaxa, ps_diet_filt)
ps_diet_raw

# remove host and human variants
Primates <- subset_taxa(ps_diet_raw, Order =="Primates")
Primates

badTaxa <- row.names(tax_table(Primates)[,1])

allTaxa <- taxa_names(ps_diet_raw)
goodTaxa <- allTaxa[!(allTaxa %in% badTaxa)]
ps_diet_raw <- prune_taxa(goodTaxa, ps_diet_raw)
ps_diet_raw

rm(Primates, carnivora, allTaxa, goodTaxa, badTaxa)

ps_diet_raw

sample_data(ps_diet_raw)

# inspect read count
sample_sums(ps_diet_raw)[order(-sample_sums(ps_diet_raw))]
mean(sample_sums(ps_diet_raw))

##

# optional: remove extremely deep samples if needed
ps_rarecurve <- prune_samples(sample_sums(ps_diet_raw) <= 10000, ps_diet_raw)

# extract OTU/ASV table as matrix
tab <- as(otu_table(ps_rarecurve), "matrix")

# vegan wants samples as rows, taxa as columns
if (taxa_are_rows(ps_rarecurve)) {
  tab <- t(tab)
}

# optional: remove samples with zero reads
tab <- tab[rowSums(tab) > 0, ]

rarecurve(
  tab,
  step = 10,
  label = FALSE,
  lwd = 1.3,
  col = "grey35",
  xlab = "Number of reads",
  ylab = "Observed ASVs"
)

abline(v = 100, lty = 2, lwd = 2)
abline(v = 200, lty = 2, lwd = 2)
abline(v = 500, lty = 2, lwd = 2)
abline(v = 1000, lty = 2, lwd = 2)
abline(v = 5000, lty = 2, lwd = 2)

#######

# subset to only method study samples! 
ps_diet_method <- subset_samples(ps_diet_raw, (Method_or_sample %in% c("Method")))

# Remove singelton ASVs
ps_diet_method <- prune_taxa(
  taxa_sums(ps_diet_method) >= 1,
  ps_diet_method
)

sample_sums(ps_diet_method)[order(-sample_sums(ps_diet_method))]

# our read count is quite low... retaining samples >300 reads
ps_diet_method = prune_samples(sample_sums(ps_diet_method) >= 312, ps_diet_method)

# load method study specific metadata (less unnecessary details)
meta <- read_excel("~/Documents/PhD/Methods_study_metadata.xlsx", sheet = "12S_metadata", range = "A1:M25")

sample_names(ps_diet_method)
rownames(meta) # check

meta <- as.data.frame(meta)

rownames(meta) <- meta$`Seq-ID` # rename so they match

# Check for samples missing from metadata
setdiff(sample_names(ps_diet_method), rownames(meta)) # should be 0

# Check for metadata rows without corresponding samples
setdiff(rownames(meta), sample_names(ps_diet_method)) # should be 0

# Reorder and subset metadata to match phyloseq
meta <- meta[sample_names(ps_diet_method), , drop = FALSE]

# Confirm identical IDs and order
identical(rownames(meta), sample_names(ps_diet_method))

# Assign metadata
sample_data(ps_diet_method) <- sample_data(meta)

df <- data.frame(sample_data(ps_diet_method)) # i use this to double check

sample_sums(ps_diet_method)[order(-sample_sums(ps_diet_method))]

# remove unpaired samples, easy to do due manually to small sample size
ps_diet_paired <- subset_samples(
  ps_diet_method,
  !Lab.ID %in% c("MS-HE-F-01", "MS-SK-U-01", "MS-KO-F-03", "VI-U-05", "MS-VI-U-04", "VI-U-06")
)

sample_sums(ps_diet_paired)[order(-sample_sums(ps_diet_paired))]

otu <- as(otu_table(ps_diet_paired), "matrix")
tax <- as(tax_table(ps_diet_paired), "matrix")

# Ensure taxa are rows
if (!taxa_are_rows(ps_diet_paired)) {
  otu <- t(otu)
}

# this sample contains the abundant variant that is only assigned to 
# "chordata", when I extracted sequence and manually blasted it is perfect
# match to Gallus gallus, therefor manually replacing it here

# Sort variants by abundance in the sample
abund <- sort(otu[, "P37467_359"], decreasing = TRUE)

# Inspect taxonomy of the 10 most abundant variants
head(tax[names(abund), , drop = FALSE], 10)

colnames(diet_tax)

# when you run the sequence against blast it matches gallus gallus perfectly
refseq(ps_diet_paired)["VAR1359"]

# Manually correct taxonomy based on sequence identification
tax_table(ps_diet_paired)["VAR1359", ] <- c(
  "Metazoa",
  "Chordata",
  "Aves",
  "Galliformes",
  "Phasianidae",
  "Gallus",
  "Gallus gallus"
)

###

sample_sums(ps_diet_paired)[order(-sample_sums(ps_diet_paired))]

set.seed(999)
ps_diet_method_rare = rarefy_even_depth(ps_diet_paired, sample.size = 312)

# Relative abundance
ps_rel <- transform_sample_counts(
  ps_diet_paired,
  function(x) x / sum(x)
)

#######################################

#######################################

# estimate alpha div.
rich <- estimate_richness(ps_diet_method_rare, measures = c("Observed", "Shannon"))

alpha_method <- data.frame(sample_data(ps_diet_method_rare))

alpha_method[,13] <- rich$Observed

colnames(alpha_method)[13] <- "Observed"

alpha_method

# estimate evenness
even <- microbiome::evenness(otu_table(ps_diet_method_rare))
even

alpha_method[,14] <- even[,2]
colnames(alpha_method)[14] <- "pielou"
alpha_method

##############

# Paired Wilcoxon test
alpha_wide <- alpha_method %>%
  dplyr::select(Method.ID, Sample.type, Observed) %>%
  tidyr::pivot_wider(names_from = Sample.type, values_from = Observed)

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  exact = FALSE
)

# V = 12, p-value = 0.8241

##

# Paired Wilcoxon test
alpha_wide <- alpha_method %>%
  dplyr::select(Method.ID, Sample.type, pielou) %>%
  tidyr::pivot_wider(names_from = Sample.type, values_from = pielou)

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  conf.int = TRUE,
  exact = FALSE
)

#V = 26, p-value = 0.7223

######################################

# Open-AI's GPT5 was used for support generating these figures

# Colors and ordering
alpha_method$Method <- factor(
  alpha_method$Method,
  levels = c("Control", "Silica")
)

cols <- c(
  "Control" = "#34629e",
  "Silica" = "#e09b55"
)

# Plotting function
plot_alpha <- function(data, metric, ylabel) {
  # Boxplot
  p_box <- ggplot(
    data,
    aes(x = Sample.type, y = .data[[metric]], fill = Sample.type)
  ) +
    geom_boxplot(
      width = 0.5,
      alpha = 0.8,
      outlier.shape = NA
    ) +
    geom_jitter(
      width = 0.1,
      size = 2.5,
      alpha = 0.95
    ) +
    scale_fill_manual(values = cols) +
    labs(x = NULL, y = ylabel) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    theme_classic(base_size = 26, base_family = "Arial") +
    theme(legend.position = "none")
  
  # Paired dotplot
  p_dot <- ggplot(
    data,
    aes(x = Sample.type, y = .data[[metric]])
  ) +
    geom_line(
      aes(group = Method.ID),
      colour = "grey65",
      linewidth = 0.7,
      alpha = 0.8
    ) +
    geom_point(
      aes(colour = Sample.type),
      size = 6
    ) +
    scale_colour_manual(values = cols) +
    labs(x = NULL, y = NULL) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.15))
    ) +
    theme_classic(base_size = 26, base_family = "Arial") +
    theme(legend.position = "none")
  
  list(box = p_box, dot = p_dot)
}

# Create plots
richness <- plot_alpha(alpha_method, "Observed", "Observed richness")
evenness <- plot_alpha(alpha_method, "pielou", "Pielou's evenness")

# Combine into 1 × 4 panel
p_combined <- (
  richness$box |
    richness$dot |
    evenness$box |
    evenness$dot
) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(
        family = "Aptos",
        size = 26
      )
    )
  )

p_combined

# Export TIFF
ggsave(
  "diet_alpha_diversity_panel.tiff",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# Export SVG
ggsave(
  "diet_alpha_diversity_panel.svg",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  bg = "white"
)

###################################

ps_rel <- transform_sample_counts(
  ps_diet_paired,
  function(x) x / sum(x)
)

ps_clr <- microbiome::transform(ps_rel, "clr")
meta_clr <- data.frame(sample_data(ps_clr))

#Generate distance matrix
dist_clr <- phyloseq::distance(ps_clr, method = "euclidean")

set.seed(123)

pairwise.adonis2(dist_clr ~ Sample.type, data = meta_clr, strata = 'Method.ID', nperm = 999)

#      R2      F Pr(>F)
# 0.03454 0.5724 0.2227

dist_bray <- phyloseq::distance(
  ps_rel,
  method = "bray"
)

meta <- data.frame(sample_data(ps_rel))

perm <- how(
  nperm = 9999,
  blocks = meta$Method.ID
)

set.seed(123)

pairwise.adonis2(dist_bray ~ Sample.type, data = meta, strata = 'Method.ID', nperm = 999)

#      R2      F Pr(>F)
# 0.02202 0.3603 0.2891

#######################

# Make ordination plot

ps_clr <- microbiome::transform(ps_rel, "clr")
ord_clr <- ordinate(ps_clr, "RDA")

eig <- ord_clr$CA$eig
pc1 <- round(eig[1] / sum(eig) * 100, 1)
pc2 <- round(eig[2] / sum(eig) * 100, 1)

g <- plot_ordination(ps_clr, ord_clr, justDF = TRUE)

pca_clr <- ggplot(g, aes(x = PC1, y = PC2, label = Method.ID)) +
  geom_line(
    aes(group = Method.ID),
    colour = "grey65",
    linewidth = 0.8,
  ) +
  geom_point(
    aes(fill = Sample.type),
    shape = 21,
    size = 8,
    stroke = 0.8,
    colour = "black"
  ) +
  scale_fill_manual(values = c(
    "Control" = "#315B7C",
    "Silica" = "#C17A42"
  )) +
  scale_colour_manual(values = c(
    "Control" = "#315B7C",
    "Silica" = "#C17A42"
  )) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)")
  ) +
  labs(fill = "Method") +
  theme_classic(base_size = 28) +
  theme(
    axis.line = element_line(colour = "#243B53", linewidth = 0.6),
    axis.text = element_text(size = 24, colour = "black"),
    axis.title = element_text(size = 26, colour = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 26)
  ) +
  theme(legend.position = "bottom")

pca_clr

########################
# taxa barplot #########
########################

# 10 most abundant genera
top_genera <- names(
  head(sort(total_abundance, decreasing = TRUE), 10)
)

# check
top_genera

diet_cols <- c(
  setNames(
    colorRampPalette(
      c(
        "#315B7C",  # navy blue
        "#68A6A0",  # teal
        "#A5B87A",  # sage green
        "#D6B56D",  # ochre
        "#C17A42",  # terracotta
        "#A66A8A",  # mauve
        "#786B9C"   # purple
      )
    )(length(top_genera)),
    top_genera
  ),
  "Other" = "#D9D9D9"
)

# Open-AI's GPT5 was used for support generating these figures

ps_rel <- transform_sample_counts(
  ps_diet_paired,
  function(x) x / sum(x)
)

plot_df <- phyloseq::psmelt(ps_rel)

taxon_labels <- variant_info %>%
  transmute(
    OTU = id,
    Taxon = str_extract(taxid, "(?<=\\[)[^\\]]+")
  )

# Match taxonomic labels to variant IDs
plot_df$Taxon <- taxon_labels$Taxon[
  match(plot_df$OTU, taxon_labels$OTU)
]

# Prioritise species-level assignments from phyloseq
has_species <- !is.na(plot_df$Species) & plot_df$Species != ""

plot_df$Taxon[has_species] <- as.character(
  plot_df$Species[has_species]
)

# Set factor levels
plot_df$Sample.type <- factor(
  plot_df$Sample.type,
  levels = c("Control", "Silica")
)

plot_df$Method.ID <- factor(
  plot_df$Method.ID,
  levels = sort(unique(plot_df$Method.ID))
)

stopifnot(!anyNA(plot_df$Taxon))

plot_df <- aggregate(
  Abundance ~ Sample + Method.ID + Sample.type + Taxon,
  data = plot_df,
  FUN = sum
)

# Identify taxa reaching at least 1% in any sample
max_abundance <- tapply(
  plot_df$Abundance,
  plot_df$Taxon,
  max
)

# set abundance threshold to make plot more legible
keep_taxa <- names(max_abundance[max_abundance >= 0.01])

# Group low-abundance taxa into "Other"
plot_df$Taxon[!plot_df$Taxon %in% keep_taxa] <- "Other"

# Sum relative abundances after grouping
plot_df <- aggregate(
  Abundance ~ Sample + Method.ID + Sample.type + Taxon,
  data = plot_df,
  FUN = sum
)

# Calculate total abundance across samples
total_abundance <- tapply(
  plot_df$Abundance,
  plot_df$Taxon,
  sum
)

# Order taxa by decreasing abundance, excluding "Other"
total_abundance <- total_abundance[
  names(total_abundance) != "Other"
]

taxa_order <- names(sort(total_abundance, decreasing = TRUE))
taxa_order <- c(taxa_order, "Other")

# Set factor levels for barplot stacking
plot_df$Taxon <- factor(
  plot_df$Taxon,
  levels = rev(taxa_order)
)

p_barplot <- ggplot(
  plot_df,
  aes(
    x = Sample.type,
    y = Abundance,
    fill = Taxon
  )
) +
  geom_col(width = 0.95) +
  facet_grid(~ Method.ID) +
  scale_fill_manual(
    values = diet_cols,
    breaks = taxa_order,
    guide = guide_legend(nrow = 3, byrow = TRUE)
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = NULL,
    y = "Relative abundance",
    fill = "Dietary taxon"
  ) +
  theme_classic(base_size = 24) +
  theme(
    axis.line = element_line(
      colour = "#243B53",
      linewidth = 0.5
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 0.5,
      vjust = 0.5,
      size = 19
    ),
    strip.background = element_blank(),
    strip.text = element_text(size = 20),
    panel.spacing.x = unit(0.01, "cm"),
    legend.position = "bottom",
    legend.title = element_text(size = 22),
    legend.text = element_text(size = 21),
  )

p_barplot

# Combine panels – barplot gets more horizontal space
p_combined <- (
  p_barplot | pca_clr
) +
  plot_layout(
    widths = c(2.1, 0.9)
  ) +
  plot_annotation(
    tag_levels = "a",
    theme = theme(
      plot.tag = element_text(
        family = "Arial",
        size = 30
      )
    )
  )

p_combined

# Export TIFF
ggsave(
  "diet_composition_and_ordination.tiff",
  p_combined,
  width = 24,
  height = 10,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# Export SVG
ggsave(
  "diet_composition_and_ordination.svg",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  bg = "white"
)

  







