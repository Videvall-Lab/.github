save.image("~/final_env._16S_methodstudy.RData")

######################################################################################################
# Silica bead drying as a suitable preservation method for animal microbiome- and diet metabarcoding #
######################################################################################################

# C. Enkvist & E. Videvall
# Script 1, 16S microbiome analysis

# Raw data will be available under project under accession nr PRJEB130754 on ENA

# The first part is run for two parallel batches that were processed separately, merged and then subset for this specific study
# all the parameters are identical, but I call the variables _2 to indicate batch 2. To run the full data set you will run the script
# twice, ensuring not to overwrite the relevant objects, and merge the two sequencing tables at the end (seqtab_1, seqtab_2)

# load trimmed raw data from cutadapt into R, see script "1.1_Cutadapt"

# Following the DADA2 pipeline by Callahan et al., https://benjjneb.github.io/dada2/tutorial.html

library(phyloseq)
library(Biostrings)
library(decontam)
library(microbiome)
library(microbiomeutilities)
library(vegan)
library(ape)
library(biomformat)
library(ggplot2)
library(tidyverse)
library(grid)
library(ggpubr)
library(gridExtra)
library(RColorBrewer)
library(dplyr)
library(plyr)
library(ggsignif)
library(RColorBrewer)
library(paletteer)
library(gridExtra)
library(cowplot)
library(patchwork)
library(pairwiseAdonis)
library(dada2)
library(ShortRead)
library(readxl)

trimmed <- "/path/to/trimmed/data/16S_run2/fastq_raw/primer_trim/adapter_trim"

fnFs2 <- sort(list.files(trimmed, pattern="R1.trim.fastq.gz", full.names = TRUE))
fnRs2 <- sort(list.files(trimmed, pattern="R2.trim.fastq.gz", full.names = TRUE))

sample.names_2 <- sapply(strsplit(basename(fnFs2), "_"), `[`, 2)

# i like to do this in fastqc > multiqc but it's nice to double check
plotQualityProfile(fnFs2[6:10])
plotQualityProfile(fnRs2[6:10])

# 16S V3-V4 primer sequences
FWD <- "CCTACGGGNGGCWGCAG"
REV <- "GACTACHVGGGTATCTAATCC" 

# Setting up primers for later

allOrients <- function(primer) {
  # Create all orientations of the input sequence
  require(Biostrings)
  dna <- DNAString(primer)  # The Biostrings works w/ DNAString objects rather 
  # than character vectors
  orients <- c(Forward = dna, Complement = Biostrings::complement(dna), 
               Reverse = Biostrings::reverse(dna),
               RevComp = Biostrings::reverseComplement(dna))
  return(sapply(orients, toString))  # Convert back to character vector
}
FWD.orients <- allOrients(FWD)
REV.orients <- allOrients(REV)
REV.orients

primerHits <- function(primer, fn) {
  # Counts number of reads in which the primer is found
  nhits <- vcountPattern(primer, sread(readFastq(fn)), fixed = FALSE)
  return(sum(nhits > 0))
}

# count number of primer hits to control primer trimming step
rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs[[10]]), 
      FWD.ReverseReads = sapply(FWD.orients,primerHits, fn = fnRs[[10]]), 
      REV.ForwardReads = sapply(REV.orients, primerHits,
                                fn = fnFs[[10]]), REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs[[10]]))

rbind(FWD.ForwardReads = sapply(FWD.orients, primerHits, fn = fnFs2[[10]]), 
      FWD.ReverseReads = sapply(FWD.orients,primerHits, fn = fnRs2[[10]]), 
      REV.ForwardReads = sapply(REV.orients, primerHits,
                                fn = fnFs2[[10]]), REV.ReverseReads = sapply(REV.orients, primerHits, fn = fnRs2[[10]]))

# file path to trimmed reads
filtFs2 <- file.path(trimmed, "filtered", paste0(sample.names, "_R1.filt.fastq.gz"))
filtRs2 <- file.path(trimmed, "filtered", paste0(sample.names, "_R2.filt.fastq.gz"))

names(filtFs2) <- sample.names_2
names(filtRs2) <- sample.names_2

# trimming and filtering
out_trim2 <- filterAndTrim(fnFs2, filtFs2, fnRs2, filtRs2, truncLen=c(270,250),
                          maxN=0, maxEE=c(2,4), truncQ=0, rm.phix=TRUE,
                          compress=TRUE, multithread=TRUE, trimLeft = c(10,10)) 

##################
# custom denoising for new illumina seq.
#################

# https://github.com/benjjneb/dada2/issues/1307 you can find error dedection for binned illumina quality score

loessErrfun_mod <- function (trans) {
  qq <- as.numeric(colnames(trans))
  est <- matrix(0, nrow = 0, ncol = length(qq))
  for (nti in c("A", "C", "G", "T")) {
    for (ntj in c("A", "C", "G", "T")) {
      if (nti != ntj) {
        errs <- trans[paste0(nti, "2", ntj), ]
        tot <- colSums(trans[paste0(nti, "2", c("A",
                                                "C", "G", "T")), ])
        rlogp <- log10((errs + 1)/tot)
        rlogp[is.infinite(rlogp)] <- NA
        df <- data.frame(q = qq, errs = errs, tot = tot,
                         rlogp = rlogp)
        mod.lo <- loess(rlogp ~ q, df, weights = log10(tot),span = 0.5) # this was 2 before!
        pred <- predict(mod.lo, qq)
        maxrli <- max(which(!is.na(pred)))
        minrli <- min(which(!is.na(pred)))
        pred[seq_along(pred) > maxrli] <- pred[[maxrli]]
        pred[seq_along(pred) < minrli] <- pred[[minrli]]
        est <- rbind(est, 10^pred)
      }
    }
  }
  MAX_ERROR_RATE <- 0.25
  MIN_ERROR_RATE <- 1e-07
  est[est > MAX_ERROR_RATE] <- MAX_ERROR_RATE
  est[est < MIN_ERROR_RATE] <- MIN_ERROR_RATE
  err <- rbind(1 - colSums(est[1:3, ]), est[1:3, ], est[4,
  ], 1 - colSums(est[4:6, ]), est[5:6, ], est[7:8, ], 1 -
    colSums(est[7:9, ]), est[9, ], est[10:12, ], 1 - colSums(est[10:12,
    ]))
  rownames(err) <- paste0(rep(c("A", "C", "G", "T"), each = 4),
                          "2", c("A", "C", "G", "T"))
  colnames(err) <- colnames(trans)
  return(err)
}

#

errF2 <- learnErrors(filtFs2,  nbases = 1e+09, multithread = TRUE, errorEstimationFunction = loessErrfun_mod)
errR2 <- learnErrors(filtRs2, nbases = 1e+09, multithread = TRUE, errorEstimationFunction = loessErrfun_mod) 

# check error plots
plotErrors(errF, nominalQ=TRUE)

#######

# now make sample inferences on the trimmed/filtered data and the error rate

dadaFs2 <- dada(filtFs2, err=errF, multithread=TRUE)

dadaRs2 <- dada(filtRs2, err=errR, multithread=TRUE)

dadaRs2[[1]]

##### Merge paired reads #####

mergers2 <- mergePairs(dadaFs2, filtFs2, dadaRs2, filtRs2, verbose=TRUE)

head(mergers2[[1]])

#### Construct sequencing table ################################################

# here the merging of the two seq. batches occurs, ensure you are not overwriting objects

seqtab2 <- makeSequenceTable(mergers2)
dim(seqtab2)

# batch 1 starts from 101, 102 etc., until 394. Label batch 2's sample 395 and so forth
n2 <- nrow(seqtab_batch2)

rownames(seqtab_batch2) <- as.character(seq(395, length.out = n2))
rownames(seqtab_batch1)

range(as.numeric(rownames(seqtab_batch1)))
# should be 101 394

range(as.numeric(rownames(seqtab_batch2)))
# should be 395 632

intersect(rownames(seqtab_batch1), rownames(seqtab_batch2))

# now merge batch 1 and 2:
seqtab_all <- mergeSequenceTables(seqtab_batch1, seqtab_batch2)

dim(seqtab_all) # check

sum(seqtab_all) # check

table(nchar(getSequences(seqtab_all)))
seqtab_all2 <- seqtab_all[,nchar(colnames(seqtab_all)) %in% c(381:385, 406:408)] # check seq. length distribution.
dim(seqtab_all2)
table(nchar(getSequences(seqtab_all2)))

# Remove chimeras

seqtab.nochim <- removeBimeraDenovo(seqtab_all2, method="consensus", multithread=TRUE, verbose=TRUE)
dim(seqtab.nochim)

sum(seqtab.nochim)/sum(seqtab_all2)
# final version: 0.98
            
taxa <- assignTaxonomy(seqtab.nochim, "~/documents/PhD/silva_nr99_v138.2_toSpecies_trainset.fa.gz", 
                       multithread=TRUE)
#########

# the tax assignment was so computationally heavy I split it up in 5000 sequence chunks

seqs <- colnames(seqtab.nochim)

chunk_size <- 5000
idx_chunks <- split(seq_along(seqs), ceiling(seq_along(seqs) / chunk_size))

species_list <- lapply(idx_chunks, function(idx) {
  seq_chunk <- seqs[idx]
  taxa_chunk <- taxa[seq_chunk, , drop = FALSE]
  
  assignSpecies(seq_chunk,
                "~/documents/PhD/silva_species_assignment_v138.1.fa.gz",
                tryRC = TRUE,
                verbose = TRUE)
})

species_full <- do.call(rbind, species_list)

species_full <- species_full[colnames(seqtab.nochim), , drop = FALSE]

str(species_full)
head(species_full)

taxa_full <- cbind(taxa, Species = species_full[, "Species"])
dim(taxa)

# read metadata file
metadata <- read_excel("metadata_full_batch1+2.xlsx")

colnames(metadata)

samples.out <- rownames(seqtab.nochim)
samples.out
rownames(metadata) <- samples.out

##

# load metadata
metadata <- read.csv("~/Documents/PhD/Metadata/Metadata_16S_batch1+2.csv", sep=";")

colnames(metadata)

# match the sample names and rownames of the seq-table
samples.out <- rownames(seqtab.nochim)
samples.out
rownames(metadata)
rownames(metadata) <- samples.out

# create ps object
ps_raw <- phyloseq(
  otu_table(seqtab.nochim, taxa_are_rows = FALSE),
  sample_data(metadata),
  tax_table(taxa)
)

################################################################################
# Part 2, Decontam, Phyloseq and Statistics ####################################
################################################################################

# Begin by cleaning up data

head(tax_table(ps_raw)) # check
get_taxa_unique(ps_raw, "Family")
get_taxa_unique(ps_raw, "Class")
get_taxa_unique(ps_raw, "Order")
get_taxa_unique(ps_raw, "Phylum")
get_taxa_unique(ps_raw, "Kingdom")

# check for NA's and Eukaryotes etc.
table(tax_table(ps_raw)[, "Kingdom"], useNA = "ifany")
table(tax_table(ps_raw)[, "Phylum"], useNA = "ifany")

mitochondria <- phyloseq::subset_taxa(ps_raw, Family=="Mitochondria")
mitochondria
sample_sums(mitochondria)[order(sample_sums(mitochondria))]

chloroplast <- subset_taxa(ps_raw, Order=="Chloroplast")
chloroplast
sample_sums(chloroplast)[order(sample_sums(chloroplast))]

eukaryota <- subset_taxa(ps_raw, Kingdom %in% c("Eukaryota"))
eukaryota
sample_sums(eukaryota)[order(sample_sums(eukaryota))]

# filter mitochondria 
badTaxa <- row.names(tax_table(mitochondria)[,1])
allTaxa <- taxa_names(ps_raw)
goodTaxa <- allTaxa[!(allTaxa %in% badTaxa)]
ps_raw <- prune_taxa(goodTaxa, ps_raw)
# filter chloroplast
badTaxa <- row.names(tax_table(chloroplast)[,1])
allTaxa <- taxa_names(ps_raw)
goodTaxa <- allTaxa[!(allTaxa %in% badTaxa)]
ps_raw <- prune_taxa(goodTaxa, ps_raw)
# All eukaryotes were removed when removing NAs on phylum level
badTaxa <- row.names(tax_table(eukaryota)[,1])
allTaxa <- taxa_names(ps_raw)
goodTaxa <- allTaxa[!(allTaxa %in% badTaxa)]
ps_raw <- prune_taxa(goodTaxa, ps_raw)

#remove NAs
ps_raw <- subset_taxa(
  ps_raw,
  !is.na(Kingdom) &
    Kingdom != "" &
    Kingdom != "NA"
)

# filter zero ASVs
# 96 ASVs are below 2 (singletons)
table(taxa_sums(ps_raw) < 2)
ps_raw

get_taxa_unique(ps_raw, "Phylum")
get_taxa_unique(ps_raw, "Kingdom")

# clean up some objects in work-space
rm(mitochondria, chloroplast, eukaryota, allTaxa, goodTaxa, badTaxa)

############## Decontam ##############

df <- as.data.frame(sample_data(ps_raw)) # Put sample_data into a ggplot-friendly data.frame
df$LibrarySize <- sample_sums(ps_raw)
df <- df[order(df$LibrarySize),]
df$Index <- seq(nrow(df))
ggplot(data=df, aes(x=Index, y=LibrarySize, color=Sample_type)) + geom_point()

# You will categorize into "true" and "false". You're indexing out all the 
# non-control samples here
sample_data(ps_raw)$is.neg <- sample_data(ps_raw)$Sample_type == "Extraction_blank"
# create data frame of contaminants using the prevalence method, i.e if the ASVs are
# more common in the control samples compared to the true samples, the default is 0.1 (probability)
# here it is set to 0.2. Higher value means stricter filtering
contamdf.prev <- isContaminant(ps_raw, method="prevalence", neg="is.neg", threshold=0.1)
# with 0.1:
#FALSE  TRUE 
#55143   141 
table(contamdf.prev$contaminant)

# Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps_raw, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Sample_type == "Extraction_blank", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Sample_type == c("Silica", "Control"), ps.pa)
# Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev$contaminant)
ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() +
  xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

ps_noncontam <- prune_taxa(!contamdf.prev$contaminant, ps_raw)

# Remove is.neg column
ps_noncontam = subset_samples(ps_noncontam, select = -is.neg)
sample_data(ps_noncontam) # check

# clean up a bit
rm(df, df.pa, ps.pa, ps.pa.neg, contamdf.prev, ps.pa.pos)

# create PS object to work from ps_wolverine <- subset_samples(ps_noncontam, Sample_or_control %in% "Sample")

# inspect read count

ps_wolverine <- subset_samples(ps_noncontam, Sample_type %in% c("Silica", "Control"))

sample_sums(ps_wolverine)[order(-sample_sums(ps_wolverine))]

# trim samples with less than 10k reads
ps_wolverine = prune_samples(sample_sums(ps_wolverine)>=10000, ps_wolverine)

# Check ps object
summarize_phyloseq(ps_wolverine)

# Export reads to qiime2 to make tree

# Store nucleotide sequences before renaming ASVs
dna <- DNAStringSet(taxa_names(ps_wolverine))
names(dna) <- taxa_names(ps_wolverine)

ps_wolverine <- merge_phyloseq(ps_wolverine, dna)

# Rename ASVs
taxa_names(ps_wolverine) <- paste0(
  "ASV", seq_len(ntaxa(ps_wolverine))
)

# export ASVs
otu <- as(otu_table(ps_wolverine), "matrix")
if(taxa_are_rows(ps_wolverine)) { otu <- t(otu) }

# make biom object
biom_obj <- make_biom(otu)
write_biom(biom_obj, "feature-table-v100.biom")

head(taxa_names(ps_wolverine))

head(taxa_names(ps_wolverine))
names(dna) <- taxa_names(ps_wolverine)

ps_wolverine <- merge_phyloseq(ps_wolverine, dna)

taxa_names(ps_wolverine) <- paste0(
  "ASV", seq_len(ntaxa(ps_wolverine))
)

# get reference sequences
seqs <- refseq(ps_wolverine)
names(seqs) <- make.unique(names(seqs))  # ensure unique IDs
writeXStringSet(seqs, "rep-seqs.fasta")

# these 3 objects will be used to generate the phylogenetic tree, see script titled "Script-1.2-Qiime2"

#################

#import tree
tree <- ape::read.tree("exported-tree/tree.nwk")

# merge tree to ps object
phy_tree(ps_wolverine) <- tree

# check
phy_tree(ps_wolverine)

# create data subsets to analyze

# method study samples

# here, you don't need to subset samples if not using full data set, you can 
# re-label ps object as ps_method with (ps_method <- ps_wolverine)
# from here-on-out, the samples originally analyzed are only those for this manuscript

# subset method study samples
ps_method <- subset_samples(ps_wolverine, (Method_or_sample %in% c("Method")))
ps_method

# clean up
rm(biom_obj, otu, ps_filtered, ps_method_rare, ps_method_rel, ps_noncontam, ps_rarecurve, ps_wild, ps_raw, ps_wild_rel, ps_wolverine, ps_wolverine_filt, ps_wolverine_rel, ps_zoo, ps_zoo_rare, ps_zoo_rel,
   sd, seqs, seqtab.nochim, tab, tab2, tax_df, taxa, track1, track2, tree, prevalence)
rm(ps_wild_rare, ps_wolverine_rare)

###########################
# method study specific analysis begins
###########################

# replace the full metadata (not relevant to this study) with more specific metadata
meta <- read_excel("~/Documents/PhD/Methods_study_metadata.xlsx")

sample_data(ps_method)$Seq.ID

sample_names(ps_method) <- sample_data(ps_method)$Seq.ID
rownames(meta) # check

meta <- as.data.frame(meta)

rownames(meta) <- meta$`Seq-ID` # rename so they match

# Check for samples missing from metadata
setdiff(sample_names(ps_method), rownames(meta)) # should be 0

# Check for metadata rows without corresponding samples
setdiff(rownames(meta), sample_names(ps_method)) # should be 0

# Reorder and subset metadata to match phyloseq
meta <- meta[sample_names(ps_method), , drop = FALSE]

# Confirm identical IDs and order
identical(rownames(meta), sample_names(ps_method)) # should be true

# good idea to check that the metadata and ID's all match, but they should
# see supplementary material for this metadata table
# Assign metadata
sample_data(ps_method) <- sample_data(meta)

# 4 samples did not retain a matching pair (sequencing failed). The metadata was
# inspected, and they were removed

ps_method_paired <- subset_samples(
  ps_method,
  !Lab.ID %in% c("MS-KO-F-06", "MS-KO-F-07", "KO-F-04", "KO-F-08")
)

# Remove singelton ASVs
ps_method_paired <- prune_taxa(
  taxa_sums(ps_method_paired) > 2,
  ps_method_paired
)

# there should now be 32 samples (i.e 16 replicates)
ps_method_paired

# check read count
sample_sums(ps_method_paired)[order(-sample_sums(ps_method_paired))]

set.seed(999)

# rarefy to minimum read depth for alpha diversity statistics
ps_method_rare = rarefy_even_depth(ps_method_paired, sample.size = 15713)

# normalize read count for beta diversity statistics
ps_method_rel = transform_sample_counts(ps_method_paired, function(x) x / sum(x) )

################################################################################
# Alpha div. ###################################################################
################################################################################

sample_data(ps_method_rare)

# add alpha div. measures to d.f
rich <- estimate_richness(ps_method_rare, measures = c("Observed", "Shannon"))

alpha_method <- data.frame(sample_data(ps_method_rare))

alpha_method[,15] <- rich$Observed

colnames(alpha_method)[15] <- "Observed"
alpha_method

# get evenness measures
even <- microbiome::evenness(otu_table(ps_method_rare))
even

# add to object
alpha_method[,16] <- even[,2]
colnames(alpha_method)[16] <- "pielou"
alpha_method

alpha_method[,17] <- even[,3]
colnames(alpha_method)[17] <- "simpson"
alpha_method

alpha_method[,18] <- rich$Shannon
colnames(alpha_method)[18] <- "Shannon"
alpha_method

##############################

# ran tests for observed richness, shannon diversity, pielou and simpson
# shannon and simpson results are in supplementery material

#### OBSERVED RICHNESS ####

# For paired tests like Wilcox test, turn into wide object

alpha_wide <- alpha_method %>%
  dplyr::select(
    Method.ID,
    Sample_type,
    Observed
  ) %>%
  tidyr::pivot_wider(
    names_from = Sample_type,
    values_from = Observed
  )

# Wilcox test

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  exact = FALSE
)

# V = 80.5, p-value = 0.5349

##############################

#### SHANNON ####

alpha_wide <- alpha_method %>%
  dplyr::select(
    Method.ID,
    Sample_type,
    Shannon
  ) %>%
  tidyr::pivot_wider(
    names_from = Sample_type,
    values_from = Shannon
  )

# Wilcox test

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  exact = FALSE
)

# V = 54, p-value = 0.4851

##############################

#### simpson ####

alpha_wide <- alpha_method %>%
  dplyr::select(
    Method.ID,
    Sample_type,
    simpson
  ) %>%
  tidyr::pivot_wider(
    names_from = Sample_type,
    values_from = simpson
  )

# Wilcox test

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  exact = FALSE
)

# V = 53, p-value = 0.4534

##############################

#### pielou ####

alpha_wide <- alpha_method %>%
  dplyr::select(
    Method.ID,
    Sample_type,
    pielou
  ) %>%
  tidyr::pivot_wider(
    names_from = Sample_type,
    values_from = pielou
  )

# Wilcox test

wilcox.test(
  alpha_wide$Control,
  alpha_wide$Silica,
  paired = TRUE,
  exact = FALSE
)

# V = 39, p-value = 0.1406

####################################################################
# Make box and dot-plots for alpha diversity  ######################
####################################################################

# Open-AI's GPT5 was used for support generating these figures

cols <- c(
  "Control" = "#34629e",
  "Silica" = "#e09b55"
)

# Plotting function
plot_alpha <- function(data, metric, ylabel) {
  
  # Boxplot
  p_box <- ggplot(
    data,
    aes(x = Sample_type, y = .data[[metric]], fill = Sample_type)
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
    # change colors
    scale_fill_manual(values = cols) +
    labs(x = NULL, y = ylabel) +
    scale_y_continuous(
      expand = expansion(mult = c(0.05, 0.15)) # change range of y-axis to give space at top to make more read-able
    ) +
    theme_classic(base_size = 26, base_family = "Arial") +
    theme(legend.position = "none")
  
  # Paired dotplot
  p_dot <- ggplot(
    data,
    aes(x = Sample_type, y = .data[[metric]])
  ) +
    geom_line(
      aes(group = Method.ID),
      colour = "grey65",
      linewidth = 0.7,
      alpha = 0.8
    ) +
    geom_point(
      aes(colour = Sample_type),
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
  "microbiome_alpha_diversity_panel.tiff",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# Export SVG
#ggsave(
#  "microbiome_alpha_diversity_panel.svg",
#  p_combined,
#  width = 16,
#  height = 6,
#  units = "in",
#  bg = "white"
#)

################################################################################
# Beta div. ###################################################################
################################################################################

# CLR-transformed / Eucledian / Aitchinson's distance

ps_clr <- microbiome::transform(ps_method_rel, "clr")

#Generate distance matrix
dist_clr <- phyloseq::distance(ps_clr, method = "euclidean")

meta_clr <- data.frame(sample_data(ps_clr))

set.seed(123)

# constrain permutations to method-id
pairwise.adonis2(dist_clr ~ Sample_type, data = meta_clr, strata = 'Method.ID', nperm = 999)

#         Df SumOfSqs       R2      F  Pr(>F)
# Model     1     3546 0.02161 0.6627  0.228
# Residual 30   160493 0.97839              
# Total    31   164039 1.00000 

############################

set.seed(123)

# Bray-Curtis (see supplementary for figures)

dist_bray <- phyloseq::distance(
  ps_method_rel,
  method = "bray"
)

meta_bray <- data.frame(sample_data(ps_method_rel))

pairwise.adonis2(dist_bray ~ Sample_type, data = meta_bray, strata = 'Method.ID', nperm = 999)

#          Df SumOfSqs      R2      F Pr(>F)
# Model     1   0.1285 0.01385 0.4213  0.547
# Residual 30   9.1469 0.98615              
# Total    31   9.2754 1.00000        

############################

# Unweighted uni-frac

set.seed(123)

dist_unifrac <- phyloseq::distance(
  ps_method_rel,
  method = "unifrac",
  weighted = FALSE
)

pairwise.adonis2(dist_unifrac ~ Sample_type, data = meta_bray, strata = 'Method.ID', nperm = 999)

#          Df SumOfSqs      R2     F Pr(>F)
# Model     1    0.339  0.0255 0.7849 0.573
# Residual 30   12.737  0.9745             
# Total    31   13.070 1.00000 

####################################################################
# Make box and dot-plots for alpha diversity  ######################
####################################################################

# Open-AI's GPT5 was used for support generating these figures

# Colors
cols <- c(
  "Control" = "#34629e",
  "Silica" = "#e09b55"
)

set.seed(133)

# CLR transformation and ordination
ps_clr <- microbiome::transform(ps_method_paired, "clr")
ord_clr <- ordinate(ps_clr, "RDA")

# Percentage of variance explained
eig <- ord_clr$CA$eig
pc1 <- round(eig[1] / sum(eig) * 100, 1)
pc2 <- round(eig[2] / sum(eig) * 100, 1)

# Extract ordination coordinates
g <- plot_ordination(ps_clr, ord_clr, justDF = TRUE)

# PCA plot
pca_clr <- ggplot(
  g,
  aes(x = PC1, y = PC2)
) +
  geom_line(
    aes(group = Method.ID),
    colour = "grey65",
    linewidth = 0.8
  ) +
  geom_point(
    aes(fill = Sample_type),
    shape = 21,
    size = 9,
    stroke = 0.5,
    colour = "black"
  ) +
  scale_fill_manual(values = cols) +
  labs(
    x = paste0("PC1 (", pc1, "%)"),
    y = paste0("PC2 (", pc2, "%)"),
    fill = NULL
  ) +
  theme_classic(
    base_size = 26,
    base_family = "Arial"
  ) +
  theme(
    axis.text = element_text(colour = "black"),
    legend.position = "bottom",
    legend.text = element_text(size = 22)
  )

pca_clr

########

# Agglomerate to genus level
ps_genus_method <- tax_glom(
  ps_method_paired,
  taxrank = "Genus",
  NArm = FALSE
)

# Convert to relative abundance
ps_genus_method_rel <- transform_sample_counts(
  ps_genus_method,
  function(x) x / sum(x)
)

sample_data(ps_genus_method_rel)

# Long format
genus_method <- psmelt(ps_genus_method_rel)

genus_method$Genus <- as.character(genus_method$Genus)

# rename empty strings and NAs as "unclassified"
genus_method$Genus[is.na(genus_method$Genus) | genus_method$Genus == ""] <- "Unclassified"

# sum total abundance by genus to order the plot by most abundant taxa
total_abundance <- tapply(genus_method$Abundance,genus_method$Genus,sum)

# 10 most abundant genera
top_genera <- names(
  head(sort(total_abundance, decreasing = TRUE), 10)
)

# check
top_genera

top_genera <- c(
  "Clostridium",
  "Romboutsia",
  "Paeniclostridium",
  "Sporosarcina",
  "Escherichia-Shigella",
  "Pseudomonas",
  "Psychrobacter",
  "Turicibacter",
  "Terrisporobacter",
  "Unclassified"
)

genus_cols <- c(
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

genus_plot_df <- genus_method

# Group genera outside the top 10 as "Other"
genus_plot_df$Genus_plot <- ifelse(
  genus_plot_df$Genus %in% top_genera,
  genus_plot_df$Genus,
  "Other"
)

# Sum abundance within each group
genus_plot_df <- aggregate(
  Abundance ~ Sample + Method.ID + Sample_type + Genus_plot,
  data = genus_plot_df,
  FUN = sum
)

# set the different factor levels
genus_plot_df$Sample_type <- factor(
  genus_plot_df$Sample_type,
  levels = c("Control", "Silica")
)

# set the sample labels
genus_plot_df$sample_label <- paste(
  genus_plot_df$Method.ID,
  genus_plot_df$Sample_type,
  sep = "_"
)

# order by method ID and sample type, so the same replicates plot next to each other
genus_plot_df$sample_label <- factor(
  genus_plot_df$sample_label,
  levels = unique(genus_plot_df$sample_label[order(genus_plot_df$Method.ID, genus_plot_df$Sample_type)])) 

# Order genera by abundance
genus_levels <- c(rev(top_genera), "Other")

genus_plot_df$Genus_plot <- factor(
  genus_plot_df$Genus_plot,
  levels = genus_levels
)

p_genus <- ggplot(
  genus_plot_df,
  aes(
    x = Sample_type,
    y = Abundance,
    fill = Genus_plot
  )
) +
  geom_col(width = 0.95) +
  facet_grid(~ Method.ID) +
  scale_fill_manual(
    values = genus_cols,
    breaks = c(top_genera, "Other")
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, 0.25),
    labels = function(x) paste0(x, ""),
    expand = expansion(mult = c(0, 0))
  ) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = NULL,
    y = "Relative abundance",
    fill = "Genus"
  ) +
  theme_classic(base_size = 18) +
  theme(
    axis.line = element_line(
      colour = "#243B53",
      linewidth = 0.8
    ),
    axis.text.x = element_text(
      angle = 45,
      hjust = 0.5,
      vjust = 0.5,
      size = 12
    ),
    strip.background = element_blank(),
    strip.text = element_text(
      size = 16,
      face = "bold"
    ),
    panel.spacing.x = unit(0.01, "cm"),
    legend.position = "bottom",
    legend.title = element_text(size = 16),
    legend.text = element_text(size = 15)
  )

p_genus

# Combine panels – barplot gets more horizontal space
p_combined <- (
  (p_genus | pca_clr) +
    plot_layout(
      widths = c(2.3, 0.9)
    ) +
    plot_annotation(
      tag_levels = "a"
    )
) &
  theme(
    plot.tag = element_text(
      size = 30,
      face = "plain"
    )
  )

p_combined

# Export TIFF
ggsave(
  "microbiome_composition_ordination.tiff",
  p_combined,
  width = 23.5,
  height = 10,
  units = "in",
  dpi = 600,
  compression = "lzw",
  bg = "white"
)

# Export SVG
ggsave(
  "microbiome_composition_ordination.svg",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  bg = "white"
)

####

# Unifrac PCoA
ord <- ordinate(ps_method_rel, method = "PCoA", distance = "unifrac")

eig <- ord$values$Eigenvalues
pcoa1<- round(eig[1] / sum(eig) * 100, 1)
pcoa2 <- round(eig[2] / sum(eig) * 100, 1)

p_pcoa <- plot_ordination(
  ps_method_rel, ord, type = "samples"
) +
  geom_line(
    aes(group = Method.ID),
    colour = "grey65",
    linewidth = 0.8,
  ) +
  geom_point(
    aes(fill = Sample_type),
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
    x = paste0("PCoA1 (", pcoa1, "%)"),
    y = paste0("PCoA2 (", pcoa2, "%)")
  ) +
  labs(fill = "Method") +
  theme_classic(base_size = 30) +
  theme(
    axis.line = element_line(colour = "#243B53", linewidth = 0.6),
    axis.text = element_text(size = 26, colour = "black"),
    axis.title = element_text(size = 28, colour = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 24)
  ) +
  theme(legend.position = "bottom")

p_pcoa

# Export TIFF
ggsave(
  "16S_unifrac_PCoA.tiff",
  p_pcoa,
  width = 12,
  height = 10,
  units = "in",
  dpi = 900,
  compression = "lzw",
  bg = "white"
)

# Export SVG
ggsave(
  "16S_unifrac_PCoA.svg",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  bg = "white"
)

# Bray-Curtis PCoA
ord <- ordinate(ps_method_rel, method = "PCoA", distance = "bray")

eig <- ord$values$Eigenvalues
pcoa1<- round(eig[1] / sum(eig) * 100, 1)
pcoa2 <- round(eig[2] / sum(eig) * 100, 1)

p_pcoa <- plot_ordination(
  ps_method_rel, ord, type = "samples"
) +
  geom_line(
    aes(group = Method.ID),
    colour = "grey65",
    linewidth = 0.8,
  ) +
  geom_point(
    aes(fill = Sample_type),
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
    x = paste0("PCoA1 (", pcoa1, "%)"),
    y = paste0("PCoA2 (", pcoa2, "%)")
  ) +
  labs(fill = "Method") +
  theme_classic(base_size = 30) +
  theme(
    axis.line = element_line(colour = "#243B53", linewidth = 0.6),
    axis.text = element_text(size = 26, colour = "black"),
    axis.title = element_text(size = 28, colour = "black"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 24)
  ) +
  theme(legend.position = "bottom")

p_pcoa

# Export TIFF
ggsave(
  "16S_bray_PCoA.tiff",
  p_pcoa,
  width = 12,
  height = 10,
  units = "in",
  dpi = 900,
  compression = "lzw",
  bg = "white"
)

# Export SVG
ggsave(
  "16S_bray_PCoA.svg",
  p_combined,
  width = 16,
  height = 6,
  units = "in",
  bg = "white"
)

################################################################################

# End-of-code.

###########



