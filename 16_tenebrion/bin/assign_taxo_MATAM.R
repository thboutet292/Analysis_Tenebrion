#!/usr/bin/env Rscript
# ==============================================================================
# assign_taxo_MATAM.R
# Taxonomic assignment of full-length 16S contigs (MATAM + Salmon) with DADA2
# Reference database: SILVA 138.2 (DADA2-formatted training sets)
# ==============================================================================
#
# Input  : long-format table exported after Salmon quantification of the MATAM
#          contigs, one row per (contig sequence, sample) pair.
#          Required columns: Sequence, Sample, NumReads
#
# Output : 1) .rds lookup table (sequence -> taxonomy), used by PICRUSt2
#          2) QIIME2-style abundance table (taxonomy string x sample), used for
#             the diversity analyses
#
# Method : - Genus level  : naive Bayesian classifier bootstrap confidence threshold of 80
#
#          - Species level: exact matching (100 % identity) against the SILVA
#                           species file, parallelised by chunks
#
# Each distinct sequence is classified only once; taxonomy is then joined back
# to every sample before building the abundance table.
# ==============================================================================


# ------------------------------------------------------------------------------
# 0. LIBRARIES
# ------------------------------------------------------------------------------
suppressPackageStartupMessages({                                                
  library(dplyr)                                                              
  library(tidyr)                                                              
  library(dada2)                                                                
  library(readr)                                                               
  library(parallel)                                                             
})


# ------------------------------------------------------------------------------
# 1. PARAMETERS AND PATHS
# ------------------------------------------------------------------------------
setwd("/home/thomas/Tenebrion/")                                                

fichier_entree  <- "data/16S/MATAM/matam_salmon_master_export.tsv"              

fichier_genus   <- "data/16S/SILVA/silva_nr99_v138.2_toGenus_trainset.fa.gz"   
fichier_species <- "data/16S/SILVA/silva_v138.2_assignSpecies.fa.gz"            

# Test mode: run on a random subset of unique sequences to check the whole
# workflow quickly before launching the full dataset.
N_TEST <- 0                                                                     # number of unique sequences to test (0 = full dataset)
prefixe_sortie <- if (N_TEST > 0) "TEST_" else ""                               # "TEST_" prefix so a test run never overwrites real outputs

# The training set includes a Kingdom rank between Domain and Phylum
# (e.g. k__Bacillati). It can be kept or removed from the final lineage
GARDER_KINGDOM <- FALSE                                                         # TRUE : d__;k__;p__;c__;o__;f__;g__;s__ (8 levels)
                                                                                # FALSE: d__;p__;c__;o__;f__;g__;s__    (7 levels)

# SILVA tags taxa that cannot be resolved further as "<parent>--other".
# Without cleaning, "Enterococcus" and "Enterococcus--other" would be counted as two different taxa

NETTOYER_OTHER <- TRUE                                                          # TRUE: strip the "--other" suffix at every rank

fichier_sortie_rds   <- sprintf("data/16S/%stax_info_144_final.rds", prefixe_sortie)  # output 1: sequence -> taxonomy lookup (PICRUSt2)
fichier_sortie_qiime <- sprintf("results/%sbase_144_final.tsv", prefixe_sortie)       # output 2: taxon x sample abundance table (diversity)


# ------------------------------------------------------------------------------
# 2. INPUT CHECKS AND UNIQUE SEQUENCES
# ------------------------------------------------------------------------------
# The same contig sequence can be found in several samples. DADA2 only needs
# to classify each distinct sequence once, which drastically reduces runtime.
# ------------------------------------------------------------------------------


df_complet <- read_tsv(fichier_entree, show_col_types = FALSE)                  # load the full long table

manquantes <- setdiff(c("Sequence", "Sample", "NumReads"), colnames(df_complet))       # required columns missing from the input
if (length(manquantes) > 0) {                                                   # stop early if the input format is wrong
  stop("Missing column(s) in input table: ", paste(manquantes, collapse = ", "))
}
if (!file.exists(fichier_genus) || !file.exists(fichier_species)) {             # stop early if a reference file is missing
  stop("SILVA 138.2 reference file(s) not found.")
}

seqs_uniques <- unique(df_complet$Sequence)                                     # distinct sequences to classify

if (N_TEST > 0) {                                                               # test mode only
  set.seed(1)                                                                   # fixed seed, same subset at every run
  seqs_uniques <- sample(seqs_uniques, min(N_TEST, length(seqs_uniques)))       # random subset of unique sequences
  df <- df_complet %>% filter(Sequence %in% seqs_uniques)                       # keep only rows matching the subset
} else {
  df <- df_complet                                                              # full dataset
}
n_total <- length(seqs_uniques)                                                 # number of sequences sent to DADA2



# ------------------------------------------------------------------------------
# 3. DADA2 TAXONOMIC ASSIGNMENT
# ------------------------------------------------------------------------------


# 3A. Genus level - naive Bayesian classifier (minBoot = 80)
# ------------------------------------------------------------------------------
# For each sequence, k-mer profiles are compared to the training set and the
# assignment is bootstrapped 100 times. A rank is kept only if it is supported
# by >= 80 bootstraps, otherwise it is set to NA (and all ranks below it).
#
# taxLevels must match the number of ranks in the training set headers.
# Headers are checked first (expected: Domain;Kingdom;Phylum;Class;Order;
# Family;Genus = 7 ranks) to avoid silently mislabelling the columns.
# ------------------------------------------------------------------------------
h <- grep("^>", readLines(gzfile(fichier_genus), n = 4000), value = TRUE)       # FASTA headers among the first 4000 lines
rangs_fichier <- lengths(strsplit(sub(";$", "", sub("^>", "", h)), ";"))        # number of ranks per header (trailing ";" removed)
n_rangs <- as.integer(names(which.max(table(rangs_fichier))))                   # most frequent number of ranks
message("      -> A: genus level (Bayesian classifier), ranks in training set: ", n_rangs)
if (n_rangs != 7) stop("Training set has ", n_rangs, " ranks (7 expected for SILVA 138.2 with Kingdom).")

lv <- c("Domain", "Kingdom", "Phylum", "Class", "Order", "Family", "Genus")     # rank names, in header order
tax_info <- assignTaxonomy(seqs_uniques, fichier_genus, minBoot = 80,           # Bayesian classification, 80 % bootstrap threshold
                           multithread = TRUE, taxLevels = lv)                  # multithreaded, custom rank names
stopifnot(ncol(tax_info) == 7)                                                  # one column per rank, otherwise stop

# "--other" cleaning. Must be done BEFORE addSpecies(), which matches on the
# genus name: "Enterococcus--other" would never match the species file.
if (NETTOYER_OTHER) {
  n_other <- sum(!is.na(tax_info) & grepl("--other$", tax_info))                # number of values carrying the suffix
  message(sprintf("      %d '--other' suffixes removed.", n_other))
  tax_info[] <- sub("--other$", "", tax_info)                                   # strip the suffix, keep the matrix structure ([])
}

# Kingdom removal (optional). Done before addSpecies() so that Species is
# appended to the final rank layout.
if (!GARDER_KINGDOM) {
  tax_info <- tax_info[, setdiff(colnames(tax_info), "Kingdom"), drop = FALSE]  # drop the Kingdom column, keep a matrix
}

# 3B. Species level - exact matching
# ------------------------------------------------------------------------------
# addSpecies() assigns a species only if the sequence is 100 % identical to a
# reference AND the reference genus agrees with the genus assigned in 3A.
# This step is single-threaded in DADA2: the matrix is split into chunks of
# 1000 sequences processed in parallel by forked workers (mclapply).
# ------------------------------------------------------------------------------
message("      -> B: species level (exact matching, parallelised with mclapply)...")
chunk_size <- 1000                                                              # sequences per chunk
indices <- seq(1, n_total, by = chunk_size)                                     # first row index of each chunk
n_cores <- max(1, detectCores() - 8)                                            # leave 8 cores free on the node, at least 1
message(sprintf("         Using %d cores.", n_cores))

t_species <- system.time({                                                      # time the species step
  tax_list <- mclapply(seq_along(indices), function(i) {                        # one worker per chunk
    start <- indices[i]                                                         # first row of the chunk
    end <- min(start + chunk_size - 1, n_total)                                 # last row (last chunk may be shorter)
    addSpecies(tax_info[start:end, , drop = FALSE], fichier_species)            # exact matching on this chunk
  }, mc.cores = n_cores)
})
message(sprintf("         addSpecies completed in %.1f s.", t_species[["elapsed"]]))

# mclapply() does not stop when a worker fails: the failed chunk is returned
# as a "try-error" object instead of a matrix. Every chunk is checked before
# merging to avoid producing a corrupted table.
ok <- vapply(tax_list, is.matrix, logical(1))                                   # TRUE if the chunk returned a valid matrix
if (!all(ok)) {
  print(tax_list[!ok][[1]])                                                     # print the first error for debugging
  stop(sum(!ok), " chunk(s) failed in addSpecies.")
}
tax_final <- do.call(rbind, tax_list)                                           # merge chunks (mclapply keeps input order)

rangs_attendus <- c(colnames(tax_info), "Species")                              # expected columns: ranks + Species
if (!identical(colnames(tax_final), rangs_attendus)) {                          # check column names and order
  stop("Unexpected columns in tax_final: ", paste(colnames(tax_final), collapse = " | "))
}

# Quick quality control printed to the log
tf <- tax_final; rownames(tf) <- NULL                                           # copy without row names (sequences) for readability
message("      Preview:"); print(head(tf, 5))                                   # first assignments
message("      Percentage of sequences assigned at each rank:")
print(round(colMeans(!is.na(tf)) * 100, 1))                                     # % non-NA per rank
message("      Remaining '--other' labels: ", sum(grepl("--other", tf)))        # should be 0 if NETTOYER_OTHER = TRUE


# ------------------------------------------------------------------------------
# 4. OUTPUT 1: SEQUENCE -> TAXONOMY LOOKUP (.rds)
# ------------------------------------------------------------------------------
# Raw DADA2 matrix saved as is (row names = sequences, one column per rank),
# so that each sequence can be linked back to its taxonomy for PICRUSt2.
# ------------------------------------------------------------------------------
if (!dir.exists(dirname(fichier_sortie_rds))) dir.create(dirname(fichier_sortie_rds), recursive = TRUE)  # create output folder if needed
saveRDS(tax_final, fichier_sortie_rds)                                          # write the .rds file


# ------------------------------------------------------------------------------
# 5. OUTPUT 2: QIIME2-STYLE ABUNDANCE TABLE (.tsv)
# ------------------------------------------------------------------------------


# 5A. Matrix -> data frame
tax_df <- as.data.frame(tax_final, stringsAsFactors = FALSE)                    # one row per unique sequence
tax_df$Sequence <- rownames(tax_final)                                          # sequence as an explicit column (join key)
rownames(tax_df) <- NULL                                                        # row names no longer needed

# 5B. Lineage string, built once per unique sequence
# ------------------------------------------------------------------------------
# SILVA/QIIME2 convention: each rank is prefixed by its initial and "__"
# (d__Bacteria;k__Bacillati;p__...). An unassigned rank is written "__" so
# that every string has the same number of fields, which the downstream
# analysis scripts rely on.
# ------------------------------------------------------------------------------
prefixes <- c(Domain = "d", Kingdom = "k", Phylum = "p", Class = "c",           # rank -> prefix correspondence
              Order = "o", Family = "f", Genus = "g", Species = "s")
rangs_utilises <- intersect(names(prefixes), colnames(tax_df))                  # ranks actually present (depends on GARDER_KINGDOM)

parties <- lapply(rangs_utilises, function(r) {                                 # one vector of "x__Name" per rank
  ifelse(!is.na(tax_df[[r]]), paste0(prefixes[[r]], "__", tax_df[[r]]), "__")   # prefixed name, or "__" if unassigned
})
tax_df$Taxonomy <- do.call(paste, c(parties, sep = ";"))                        # concatenate all ranks with ";"

message("      Example lineage strings:")
print(head(unique(tax_df$Taxonomy), 5))

# 5C. Join taxonomy to the sample table and minimal filtering
# ------------------------------------------------------------------------------
# Sequences not assigned at Domain level (likely chimeras, off-target or
# low-quality contigs) are removed. No other taxonomic filter is applied.
# ------------------------------------------------------------------------------
df_joint <- df %>% left_join(tax_df %>% select(Sequence, Domain, Taxonomy), by = "Sequence")  # taxonomy added to each (sequence, sample) row
df_filtered <- df_joint %>% filter(!is.na(Domain))                                            # remove sequences without a Domain

# 5D. Taxon x sample abundance matrix
# ------------------------------------------------------------------------------
# Contigs sharing the same lineage string are merged: the table is built per
# taxon, not per contig. Taxa absent from a sample are filled with 0. The first
# column is named "#OTU ID" following the QIIME2/BIOM TSV convention.
# ------------------------------------------------------------------------------


df_qiime <- df_filtered %>%
  group_by(Taxonomy, Sample) %>%                                                # one group per (taxon, sample) pair
  summarise(Count = sum(NumReads, na.rm = TRUE), .groups = "drop") %>%          # sum Salmon read counts within each group
  pivot_wider(names_from = Sample, values_from = Count,                         # one column per sample
              values_fill = list(Count = 0)) %>%                                # 0 when the taxon is absent from a sample
  rename(`#OTU ID` = Taxonomy)                                                  # QIIME2 first-column header

if (!dir.exists(dirname(fichier_sortie_qiime))) dir.create(dirname(fichier_sortie_qiime), recursive = TRUE)  # create output folder if needed
write_tsv(df_qiime, file = fichier_sortie_qiime)                                # write the abundance table

message("1. PICRUSt2 lookup table : ", fichier_sortie_rds)
message("2. Abundance table       : ", fichier_sortie_qiime, " (", nrow(df_qiime), " taxa)")
