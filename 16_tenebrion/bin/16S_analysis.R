################################################################################
# 16S analysis
################################################################################
# Author : Thomas BOUTET (IHP, LMGE)
# Year   : 2026
#
# Outputs
#   results/16S/16S_figure_print/                     
#   results/Taxonomic_Catalogue_Replicates_Species/
################################################################################


# ==============================================================================
# 0. SETTINGS AND PACKAGES
# ==============================================================================

setwd("/home/thomas/Tenebrion/")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(stringr)
  library(readr)
  library(forcats)
  library(ggplot2)
  library(patchwork)
  library(ggrepel)
  library(scales)
  library(colorspace)
  library(vegan)
  library(svglite)
  library(openxlsx)
  library(gt)
  library(webshot2)
  library(ggdendro)
})

# Input
qiime_file    <- "results/all_matam_salmon_qiime_like_table_HYBRIDE.tsv"
metadata_file <- "data/16S/metadata.tsv"
shotgun_file  <- "data/SHOTGUN/KRAKEN2/kraken2_table_counts_pluspfp.tsv"
load_file     <- "data/16S/2026-Taille microbiote.xlsx"  

# Output 
fig_dir     <- "results/16S/16S_figure_print"
catalog_dir <- "results/Taxonomic_Catalogue_Replicates_Species"
dir.create(fig_dir,     recursive = TRUE, showWarnings = FALSE)
dir.create(catalog_dir, recursive = TRUE, showWarnings = FALSE)
excel_file <- file.path(catalog_dir, "Global_Summary_16S_vs_Shotgun.xlsx")

# Figure layout 
INCLUDE_TITLES <- FALSE   
WIDTH_SINGLE   <- 78      # mm, one column
WIDTH_DOUBLE   <- 165     # mm, two columns

FONT           <- "Arial"
SIZE_BASE      <- 9       
SIZE_SECONDARY <- 8       
SIZE_MIN       <- 7       


pt_to_text   <- function(pt) pt / ggplot2::.pt
pt_to_lw     <- function(pt) pt / (0.75 * ggplot2::.pt)
pt_to_stroke <- function(pt) pt / (0.75 * (ggplot2::.stroke / 2))

LW_THIN    <- pt_to_lw(0.30)       # grid lines, thin outlines
LW_LEADER  <- pt_to_lw(0.35)       # label leader lines in the quadrants
LW_STD     <- pt_to_lw(0.50)       # axes, error bars, branches
STROKE_STD <- pt_to_stroke(0.50)   # outline of filled points (shape 21)

title_if_enabled <- function(txt) if (isTRUE(INCLUDE_TITLES)) txt else NULL

# Stage names keep their "_" in the script but print "Tiny larvae (2 mg)" instead of "Tiny_larvae (2 mg)" 
clean_label <- function(x) gsub("_", " ", x)

# Base R only got %||% in 4.4
if (!exists("%||%")) `%||%` <- function(a, b) if (!is.null(a)) a else b

# Linux sometimes silently swaps Arial for another font
if (Sys.info()[["sysname"]] == "Linux" && nzchar(Sys.which("fc-match"))) {
  font_found <- system2("fc-match", c("-f", "%{family}", "Arial"), stdout = TRUE)
  if (!grepl("Arial", paste(font_found, collapse = " "), ignore.case = TRUE)) {
    warning("Arial is not installed (replaced by: ", paste(font_found, collapse = ", "),
            "). Check with 'fc-match Arial' before submitting.")
  }
}


# ==============================================================================
# 1. STAGE AND SAMPLE NAMES
# ==============================================================================
trad_conditions <- c(
  "Pre_MicroLarve" = "Tiny_larvae (2 mg)",
  "MicroLarve"     = "Microlarvae (7 mg)",
  "Larve_S1"       = "Larvae_L1 (14 mg)",
  "Larve_S2"       = "Larvae_L2 (40 mg)",
  "Larve_S3"       = "Larvae_L3 (65 mg)",
  "Larve_S4"       = "Larvae_L4 (100 mg)",
  "Nymphe"         = "Pupae",
  "Jeune_Adulte"   = "Young_adults",
  "Adulte"         = "Mature_adults",
  "Substrat_Base"  = "Raw_substrate",
  "Substrat_Final" = "Final_substrate"
)

trad_samples <- c(
  "Pre1"  = "TL1",  "Pre2"  = "TL2",  "Pre3"  = "TL3",  "Pre4"  = "TL4",
  "Mi1"   = "Mi1",  "Mi2"   = "Mi2",  "Mi3"   = "Mi3",  "Mi4"   = "Mi4",
  "S1-L1" = "L1-1", "S1-L2" = "L1-2", "S1-L3" = "L1-3", "S1-L4" = "L1-4",
  "S2-L1" = "L2-1", "S2-L2" = "L2-2", "S2-L3" = "L2-3", "S2-L4" = "L2-4",
  "S3-L1" = "L3-1", "S3-L2" = "L3-2", "S3-L3" = "L3-3", "S3-L4" = "L3-4",
  "S4-L1" = "L4-1", "S4-L2" = "L4-2", "S4-L3" = "L4-3", "S4-L4" = "L4-4",
  "N1"    = "P1",   "N2"    = "P2",   "N3"    = "P3",   "N4"    = "P4",
  "JA1"   = "YA1",  "JA2"   = "YA2",  "JA3"   = "YA3",  "JA4"   = "YA4",
  "A1"    = "MA1",  "A2"    = "MA2",  "A3"    = "MA3",  "A4"    = "MA4",
  "SB1"   = "RS1",  "SB2"   = "RS2",  "SB3"   = "RS3",  "SB4"   = "RS4",
  "SF1"   = "FS1",  "SF2"   = "FS2",  "SF3"   = "FS3",  "SF4"   = "FS4"
)


raw_sample_to_stage <- c(
  Pre1 = "Pre_MicroLarve", Pre2 = "Pre_MicroLarve", Pre3 = "Pre_MicroLarve", Pre4 = "Pre_MicroLarve",
  Mi1  = "MicroLarve",     Mi2  = "MicroLarve",     Mi3  = "MicroLarve",     Mi4  = "MicroLarve",
  `S1-L1` = "Larve_S1", `S1-L2` = "Larve_S1", `S1-L3` = "Larve_S1", `S1-L4` = "Larve_S1",
  `S2-L1` = "Larve_S2", `S2-L2` = "Larve_S2", `S2-L3` = "Larve_S2", `S2-L4` = "Larve_S2",
  `S3-L1` = "Larve_S3", `S3-L2` = "Larve_S3", `S3-L3` = "Larve_S3", `S3-L4` = "Larve_S3",
  `S4-L1` = "Larve_S4", `S4-L2` = "Larve_S4", `S4-L3` = "Larve_S4", `S4-L4` = "Larve_S4",
  N1  = "Nymphe",       N2  = "Nymphe",       N3  = "Nymphe",       N4  = "Nymphe",
  JA1 = "Jeune_Adulte", JA2 = "Jeune_Adulte", JA3 = "Jeune_Adulte", JA4 = "Jeune_Adulte",
  A1  = "Adulte",       A2  = "Adulte",       A3  = "Adulte",       A4  = "Adulte",
  SB1 = "Substrat_Base",  SB2 = "Substrat_Base",  SB3 = "Substrat_Base",  SB4 = "Substrat_Base",
  SF1 = "Substrat_Final", SF2 = "Substrat_Final", SF3 = "Substrat_Final", SF4 = "Substrat_Final"
)
s16_sample_to_condition <- setNames(trad_conditions[raw_sample_to_stage], names(raw_sample_to_stage))

# Shotgun
shotgun_sample_to_condition <- c(
  AVF_E40 = "Microlarvae (7 mg)", S1_E20 = "Larvae_L1 (14 mg)", S2_E20 = "Larvae_L2 (40 mg)",
  S3_E20  = "Larvae_L3 (65 mg)",  S4_E40 = "Larvae_L4 (100 mg)", N_E40 = "Pupae",
  AR_E40  = "Mature_adults", SB_E40 = "Raw_substrate", SF_E40 = "Final_substrate"
)

# Stage groups
insect_stages <- c(
  "Tiny_larvae (2 mg)", "Microlarvae (7 mg)",
  "Larvae_L1 (14 mg)", "Larvae_L2 (40 mg)", "Larvae_L3 (65 mg)", "Larvae_L4 (100 mg)",
  "Pupae", "Young_adults", "Mature_adults"
)
all_stages     <- c(insect_stages, "Raw_substrate", "Final_substrate")
ordination_stages <- c("Raw_substrate", insect_stages)

# The larval stage  
larval_stages <- c(
  "Microlarvae (7 mg)", "Larvae_L1 (14 mg)", "Larvae_L2 (40 mg)",
  "Larvae_L3 (65 mg)", "Larvae_L4 (100 mg)"
)

stage_colours <- setNames(
  c("#708166ff", "#8dd1c1ff", "#41B6C4", "#0fa5e0ff", "#0f6cddff", "#001858ff",
    "#984EA3",
    "#FD8D3C", "#E31A1C",
    "#FFD92F", "#8C510A"),
  all_stages
)

# Genus palette for the barplots
genus_palette <- colorspace::qualitative_hcl(14, palette = "Dark 3")


# ==============================================================================
# 2. HELPER FUNCTIONS
# ==============================================================================

# header line not always the first one so we look for the "OTU ID" line
read_qiime_like_tsv <- function(path) {
  lines <- readLines(path, warn = FALSE)
  header_idx <- which(grepl("(?i)OTU.?ID", lines, perl = TRUE))[1]
  if (is.na(header_idx)) header_idx <- which(grepl("(?i)taxonomy", lines, perl = TRUE))[1]

  lines <- lines[header_idx:length(lines)]
  lines[1] <- sub("^#", "", lines[1])

  df <- read_tsv(I(paste(lines, collapse = "\n")), show_col_types = FALSE)
  names(df)[1] <- "Taxonomy"
  df
}

# Kraken2 strings are split on ";" or "|" and may carry empty ranks like "g__"
extract_rank <- function(taxon_string, prefix) {
  parts <- trimws(unlist(strsplit(as.character(taxon_string), "[;|]")))
  hit <- parts[grepl(paste0("^", prefix), parts)]
  if (length(hit) == 0) return("Unassigned")
  val <- sub(paste0("^", prefix), "", hit[1])
  if (is.na(val) || val %in% c("", "_", "__")) return("Unassigned")
  val
}

# Sums the reads of each taxon in each sample at the given rank, then turns them into % of the sample, so every sample adds up to 100 %
normalise_to_100 <- function(df, rank) {
  df %>%
    group_by(Sample, !!sym(rank)) %>%
    summarise(Count = sum(Count), .groups = "drop") %>%
    group_by(Sample) %>%
    mutate(Relative_Abundance = (Count / sum(Count)) * 100) %>%
    ungroup()
}

# Same, with the stage of each sample added back
normalise_with_stage <- function(df, rank) {
  normalise_to_100(df, rank) %>%
    left_join(meta %>% select(Sample, Condition), by = "Sample")
}

# Within-stage Bray-Curtis: every pairwise distance between the replicates of
# one stage, at genus level, unassigned reads left out.
within_stage_bray <- function(df_stage, sqrt_first = FALSE) {
  mat <- normalise_to_100(df_stage %>% filter(Genus != "Unassigned"), "Genus") %>%
    pivot_wider(id_cols = Sample, names_from = Genus,
                values_from = Relative_Abundance, values_fill = 0) %>%
    column_to_rownames("Sample")
  if (sqrt_first) mat <- sqrt(mat)
  d <- as.matrix(vegdist(mat, method = "bray"))
  d[upper.tri(d)]
}

# Saving figures 
# .eps and one .svg fix_text_size = FALSE keeps the SVG text editable
save_figure <- function(plot, name, width_mm, height_mm, bg = "white", dir = fig_dir) {
  if (width_mm > WIDTH_DOUBLE) {
    warning(sprintf("Figure '%s' is wider than 165 mm (%g mm).", name, width_mm))
  }

  ggsave(file.path(dir, paste0(name, ".eps")), plot = plot, device = cairo_ps,
         width = width_mm, height = height_mm, units = "mm", bg = bg)

  if (requireNamespace("svglite", quietly = TRUE)) {
    tryCatch(
      ggsave(file.path(dir, paste0(name, ".svg")), plot = plot, device = svglite::svglite,
             width = width_mm, height = height_mm, units = "mm", bg = bg,
             fix_text_size = FALSE),
      error = function(e) warning(sprintf("SVG not saved for '%s': %s", name, conditionMessage(e)))
    )
  } else {
    warning("svglite is not installed, no .svg saved.")
  }
}

# Turns the text of an EPS into outlines with Ghostscript
outline_eps_text <- function(eps_path) {
  gs_bin <- Sys.which(c("gs", "gswin64c", "gswin32c"))
  gs_bin <- gs_bin[nzchar(gs_bin)][1]
  if (is.na(gs_bin)) {
    warning("Ghostscript not found: ", basename(eps_path), " keeps its fonts.")
    return(invisible(FALSE))
  }
  if (!file.exists(eps_path)) return(invisible(FALSE))

  tmp <- sub("\\.eps$", "_tmp_outlined.eps", eps_path)
  res <- system2(gs_bin, c("-q", "-dNOPAUSE", "-dBATCH", "-dSAFER", "-dNoOutputFonts",
                           "-dEPSCrop", "-sDEVICE=eps2write",
                           paste0("-sOutputFile=", shQuote(tmp)), shQuote(eps_path)),
                 stdout = TRUE, stderr = TRUE)
  if (file.exists(tmp) && file.size(tmp) > 0) {
    file.rename(tmp, eps_path)
    message("  -> ", basename(eps_path), ": text converted to outlines.")
    invisible(TRUE)
  } else {
    warning("Could not outline the text, original EPS kept: ", paste(res, collapse = " "))
    invisible(FALSE)
  }
}

# Common ggplot theme
theme_publication <- function(base_size = SIZE_BASE, base_family = FONT) {
  theme_bw(base_size = base_size, base_family = base_family) +
    theme(
      text               = element_text(family = base_family, size = base_size, color = "black"),
      plot.title         = element_text(size = SIZE_BASE, face = "bold", color = "black",
                                        margin = margin(b = 3)),
      plot.subtitle      = element_text(size = SIZE_SECONDARY, face = "italic", color = "grey30",
                                        margin = margin(b = 4)),
      plot.tag           = element_text(size = SIZE_BASE, face = "bold", color = "black"),
      axis.title         = element_text(size = SIZE_BASE, face = "bold", color = "black"),
      axis.text          = element_text(size = SIZE_SECONDARY, color = "black"),
      axis.ticks         = element_line(color = "black", linewidth = LW_STD),
      axis.ticks.length  = unit(1.2, "mm"),
      legend.title       = element_text(size = SIZE_SECONDARY, face = "bold", color = "black"),
      legend.text        = element_text(size = SIZE_MIN, color = "black"),
      legend.key.size    = unit(3.2, "mm"),
      legend.margin      = margin(1, 1, 1, 1),
      legend.box.spacing = unit(2, "mm"),
      strip.background   = element_rect(fill = "grey90", color = "black", linewidth = LW_STD),
      strip.text         = element_text(size = SIZE_SECONDARY, face = "bold", color = "black",
                                        margin = margin(2, 2, 2, 2)),
      panel.border       = element_rect(color = "black", fill = NA, linewidth = LW_STD),
      panel.grid.major   = element_line(color = "grey85", linewidth = LW_THIN),
      panel.grid.minor   = element_blank(),
      panel.background   = element_rect(fill = "white", color = NA),
      plot.background    = element_rect(fill = "white", color = NA),
      plot.margin        = margin(3, 3, 3, 3, unit = "mm")
    )
}

# Genus colours: the real genera take the palette in order, "Others" and "Unassigned" are always grey
build_genus_palette <- function(taxa_levels) {
  real_taxa <- setdiff(taxa_levels, c("Others", "Unassigned"))
  pal <- setNames(rep_len(genus_palette, length(real_taxa)), real_taxa)
  if ("Others"     %in% taxa_levels) pal["Others"]     <- "grey85"
  if ("Unassigned" %in% taxa_levels) pal["Unassigned"] <- "grey40"
  pal
}


# ==============================================================================
# 3. LOADING THE DATA
# ==============================================================================
message("--- Loading the 16S table ---")

rank_cols <- c("Phylum", "Class", "Order", "Family", "Genus", "Species")

# Chloroplasts and mitochondria removed, one column per rank
long_16s <- read_qiime_like_tsv(qiime_file) %>%
  pivot_longer(cols = -Taxonomy, names_to = "Sample", values_to = "Count") %>%
  filter(Count > 0) %>%
  filter(!grepl("Chloroplast|Mitochondria|Mitochondrion", Taxonomy, ignore.case = TRUE)) %>%
  mutate(
    Phylum  = str_extract(Taxonomy, "p__[^;]+"),
    Class   = str_extract(Taxonomy, "c__[^;]+"),
    Order   = str_extract(Taxonomy, "o__[^;]+"),
    Family  = str_extract(Taxonomy, "f__[^;]+"),
    Genus   = str_extract(Taxonomy, "g__[^;]+"),
    Species = str_extract(Taxonomy, "s__[^;]+")
  ) %>%
  mutate(across(all_of(rank_cols), ~ str_remove(.x, "^[a-z]__"))) %>%
  mutate(across(all_of(rank_cols), ~ ifelse(is.na(.x) | str_trim(.x) == "", "Unassigned", .x)))

# Figure data: stages from metadata.tsv, raw taxonomy
meta <- read_tsv(metadata_file, show_col_types = FALSE) %>%
  rename(Sample = `sample-id`, Condition = condition) %>%
  mutate(
    Condition = recode(Condition, !!!trad_conditions),
    Sample    = recode(Sample,    !!!trad_samples)
  )

df_16s <- long_16s %>%
  mutate(
    Sample = recode(Sample, !!!trad_samples),
    across(all_of(rank_cols), ~ ifelse(str_trim(.x) == "Non Assigné", "Unassigned", .x))
  ) %>%
  left_join(meta, by = "Sample") %>%
  filter(!is.na(Condition))

df_insect <- df_16s %>%
  filter(Condition %in% all_stages) %>%
  mutate(
    Condition    = factor(Condition, levels = all_stages),
    ConditionNum = as.numeric(Condition)
  )


# ==============================================================================
# 4. ALPHA AND BETA DIVERSITY
# ==============================================================================

# Shannon per sample at genus level
shannon_vals <- df_insect %>%
  group_by(Sample, Genus) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  pivot_wider(names_from = Genus, values_from = Count, values_fill = 0) %>%
  column_to_rownames("Sample") %>%
  diversity(index = "shannon")

alpha_by_stage <- data.frame(Sample = names(shannon_vals), Shannon = shannon_vals) %>%
  left_join(meta, by = "Sample") %>%
  filter(Condition %in% all_stages) %>%
  mutate(
    Condition    = factor(Condition, levels = all_stages),
    ConditionNum = as.numeric(Condition)
  ) %>%
  group_by(Condition, ConditionNum) %>%
  summarise(
    MeanShannon = mean(Shannon),
    SD_Shannon  = ifelse(n() > 1, sd(Shannon), 0),
    .groups     = "drop"
  )

# Bray-Curtis between the replicates of each stage 
beta_by_stage <- bind_rows(lapply(levels(df_insect$Condition), function(cond) {
  df_cond <- df_insect %>% filter(Condition == cond)
  if (n_distinct(df_cond$Sample) < 2) return(NULL)
  vals <- within_stage_bray(df_cond)
  data.frame(Condition = cond, Beta_Mean = mean(vals),
             Beta_SD = ifelse(length(vals) > 1, sd(vals), 0))
}))

alpha_beta_table <- alpha_by_stage %>%
  left_join(beta_by_stage, by = "Condition")

alpha_beta_table %>%
  select(Stade = Condition, MeanShannon, SD_Shannon, Beta_Mean, Beta_SD) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3))) %>%
  write.table(file = file.path(fig_dir, "Valeurs_Shannon_BrayCurtis.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)


# ==============================================================================
# 5. FIGURE - GLOBAL GENUS BARPLOT
# ==============================================================================
barplot_stages <- c(
  "Raw_substrate", "Tiny_larvae (2 mg)", "Microlarvae (7 mg)",
  "Larvae_L1 (14 mg)", "Larvae_L2 (40 mg)", "Larvae_L3 (65 mg)", "Larvae_L4 (100 mg)",
  "Pupae", "Young_adults", "Mature_adults"
)

df_global_norm <- normalise_with_stage(df_16s, "Genus") %>%
  filter(!is.na(Condition) & Condition %in% barplot_stages) %>%
  mutate(Condition = factor(Condition, levels = barplot_stages))

n_samples_total <- n_distinct(df_global_norm$Sample)

# the 14 most abundant genera over all samples get a colour
top_global <- df_global_norm %>%
  filter(Genus != "Unassigned") %>%
  group_by(Genus) %>%
  summarise(MeanAbund = sum(Relative_Abundance) / n_samples_total, .groups = "drop") %>%
  slice_max(MeanAbund, n = 14) %>%
  pull(Genus)

df_plot_global <- df_global_norm %>%
  mutate(Taxon_Top = case_when(
    Genus == "Unassigned" ~ "Unassigned",
    Genus %in% top_global ~ Genus,
    TRUE                  ~ "Others"
  )) %>%
  group_by(Sample, Condition, Taxon_Top) %>%
  summarise(Abundance = sum(Relative_Abundance), .groups = "drop") %>%
  mutate(Taxon_Top = fct_relevel(
    fct_reorder(factor(Taxon_Top), Abundance, sum, .desc = FALSE),
    "Others", "Unassigned", after = 0
  ))

# facet labels on two lines so they fit in 165 mm
wrap_stage <- function(x) {
  x <- str_replace_all(x, "_", " ")
  ifelse(grepl("\\(", x), sub(" \\(", "\n(", x), str_wrap(x, width = 10))
}

p_global <- ggplot(df_plot_global, aes(x = Sample, y = Abundance, fill = Taxon_Top)) +
  geom_bar(stat = "identity", color = "black", linewidth = LW_THIN, width = 0.9) +
  scale_fill_manual(values = build_genus_palette(levels(df_plot_global$Taxon_Top))) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.02))) +
  facet_grid(~ Condition, scales = "free_x", space = "free_x",
             labeller = labeller(Condition = wrap_stage)) +
  labs(title = title_if_enabled("Global Microbiota Composition (16S)"),
       x = "", y = "Mean relative abundance (%)", fill = "Bacterial genus") +
  theme_publication() +
  theme(
    axis.text.x        = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                      face = "bold", size = SIZE_MIN, color = "black"),
    strip.text.x       = element_text(face = "bold", size = SIZE_MIN, color = "white"),
    strip.background   = element_rect(fill = "grey30", color = "black", linewidth = LW_THIN),
    legend.text        = element_text(face = "italic", size = SIZE_MIN),
    legend.title       = element_text(face = "bold", size = SIZE_SECONDARY),
    legend.position    = "bottom",
    panel.spacing      = unit(0.8, "mm"),
    panel.grid.major.x = element_blank()
  ) +
  guides(fill = guide_legend(nrow = 4, byrow = TRUE, title.position = "top", title.hjust = 0.5))

save_figure(p_global, "Barplot_Global_16S", width_mm = WIDTH_DOUBLE, height_mm = 105)


# ==============================================================================
# 6. FIGURE - LARVAL GENUS BARPLOT 
# ==============================================================================

df_larvae_raw <- df_16s %>% filter(Condition %in% larval_stages)

# Mean relative abundance per stage, keeping the top_n genera above min_mean %
genus_means_by_stage <- function(df_raw, rank, top_n, min_mean = 0, stage_levels = NULL,
                                 excluded = c("Non Assigné", "Unassigned")) {
  df_agg <- normalise_with_stage(df_raw, rank) %>%
    group_by(Condition) %>%
    mutate(Nb_Samples = n_distinct(Sample)) %>%
    group_by(Condition, !!sym(rank), Nb_Samples) %>%
    summarise(Relative_Abundance = sum(Relative_Abundance) / first(Nb_Samples), .groups = "drop")

  if (!is.null(stage_levels)) df_agg <- df_agg %>% mutate(Condition = factor(Condition, levels = stage_levels))
  n_stages <- n_distinct(df_agg$Condition)

  top_taxa <- df_agg %>%
    filter(!.data[[rank]] %in% excluded) %>%
    group_by(.data[[rank]]) %>%
    summarise(MeanAbund = sum(Relative_Abundance) / n_stages, .groups = "drop") %>%
    filter(MeanAbund >= min_mean) %>%
    slice_max(MeanAbund, n = top_n, with_ties = FALSE) %>%
    pull(.data[[rank]])

  df_plot <- df_agg %>%
    mutate(Taxon_Top = case_when(
      .data[[rank]] %in% excluded ~ "Unassigned",
      .data[[rank]] %in% top_taxa ~ as.character(.data[[rank]]),
      TRUE                        ~ "Others"
    )) %>%
    group_by(Condition, Taxon_Top) %>%
    summarise(Abundance = sum(Relative_Abundance), .groups = "drop") %>%
    mutate(Taxon_Top = fct_relevel(
      fct_reorder(factor(Taxon_Top), Abundance, sum, .desc = FALSE),
      "Others", "Unassigned", after = 0
    ))

  list(df_plot = df_plot, palette = build_genus_palette(levels(df_plot$Taxon_Top)))
}

larval_means <- genus_means_by_stage(df_larvae_raw, "Genus", top_n = 13, min_mean = 1.0,
                                     stage_levels = larval_stages)

p_core <- ggplot(larval_means$df_plot, aes(x = Condition, y = Abundance, fill = Taxon_Top)) +
  geom_bar(stat = "identity", color = "black", linewidth = LW_THIN, width = 0.65) +
  scale_fill_manual(values = larval_means$palette) +
  scale_x_discrete(labels = clean_label) +
  scale_y_continuous(labels = function(x) paste0(x, "%"),
                     expand = expansion(mult = c(0, 0.05))) +
  labs(title = title_if_enabled("Larval microbiome (16S)"),
       x = "", y = "Mean relative abundance (%)", fill = "Bacterial genus:") +
  theme_publication() +
  theme(
    legend.position    = "right",
    axis.text.x        = element_text(angle = 35, hjust = 1, face = "bold",
                                      size = SIZE_SECONDARY, color = "black"),
    legend.text        = element_text(face = "italic", size = SIZE_MIN),
    panel.grid.major.x = element_blank()
  )

save_figure(p_core, "Larval_Microbiome_Means", width_mm = WIDTH_DOUBLE, height_mm = 95)


# ==============================================================================
# 7. FIGURES - PREVALENCE / ABUNDANCE QUADRANTS
# ==============================================================================

# Manual tresholds
PREVALENCE_THRESHOLD <- 75
SEED_REPEL           <- 222
SIZE_QUADRANT_LABEL  <- 8

Q_STRICT <- "1. Strict shared microbiota"
Q_HIGH   <- "2. Highly shared microbiota"
Q_OTHERS <- "3. Other genera"

core_scatter_data <- function(df_norm, rank, n_samples, threshold) {
  df_norm %>%
    filter(!.data[[rank]] %in% c("Non Assigné", "Unassigned")) %>%
    group_by(.data[[rank]]) %>%
    summarise(
      MeanAbund  = sum(Relative_Abundance) / n_samples,
      Prevalence = sum(Relative_Abundance > 0) / n_samples * 100,
      .groups    = "drop"
    ) %>%
    filter(MeanAbund >= 0.01) %>%
    mutate(Quadrant = case_when(
      Prevalence >= 100       ~ Q_STRICT,
      Prevalence >= threshold ~ Q_HIGH,
      TRUE                    ~ Q_OTHERS
    ))
}

plot_quadrant <- function(df_scatter, rank, threshold, title, subtitle = NULL,
                          label_face = "bold.italic", align_high = TRUE) {

  quadrant_colours <- setNames(c("#000000", "#525252", "#969696"), c(Q_STRICT, Q_HIGH, Q_OTHERS))
  quadrant_shapes  <- setNames(c(16, 17, 1),                       c(Q_STRICT, Q_HIGH, Q_OTHERS))

  df_high   <- filter(df_scatter, Quadrant == Q_HIGH)
  df_strict <- filter(df_scatter, Quadrant == Q_STRICT)

  p <- ggplot(df_scatter, aes(x = Prevalence, y = MeanAbund)) +
    geom_vline(xintercept = threshold, linetype = "dashed", color = "grey45", linewidth = LW_STD) +
    # opaque points only: transparency would be rasterised in the EPS
    geom_point(aes(color = Quadrant, shape = Quadrant, size = MeanAbund), stroke = STROKE_STD)

  if (nrow(df_high) > 0) {
    if (isTRUE(align_high)) {
      x_column   <- (threshold^1.5) - 55
      nudge_high <- x_column - (df_high$Prevalence^1.5)

      p <- p + geom_text_repel(
        data = df_high, aes(label = .data[[rank]], color = Quadrant),
        family = FONT, size = pt_to_text(SIZE_QUADRANT_LABEL), fontface = label_face,
        hjust = 1, nudge_x = nudge_high, direction = "y",
        force = 1.5, force_pull = 0.5, min.segment.length = 0,
        segment.color = "grey50", segment.size = LW_LEADER, segment.curvature = 0,
        point.padding = 0.25, box.padding = 0.25,
        seed = SEED_REPEL, max.overlaps = Inf, show.legend = FALSE
      )
    } else {
      df_repel <- df_scatter %>%
        mutate(Label_High = ifelse(Quadrant == Q_HIGH, as.character(.data[[rank]]), ""))
      nudge_local <- ifelse(df_repel$Quadrant == Q_HIGH, -15, 0)   # small push to the left

      p <- p + geom_text_repel(
        data = df_repel, aes(label = Label_High, color = Quadrant),
        family = FONT, size = pt_to_text(SIZE_QUADRANT_LABEL), fontface = label_face,
        nudge_x = nudge_local, direction = "both",
        force = 2, force_pull = 1.4, min.segment.length = 0,
        segment.color = "grey45", segment.size = LW_LEADER, segment.curvature = 0,
        point.padding = 0.35, box.padding = 0.25, max.time = 2, max.iter = 10000,
        seed = SEED_REPEL, max.overlaps = Inf, show.legend = FALSE
      )
    }
  }

  # strict shared genera: labels in a column right of 100 %
  if (nrow(df_strict) > 0) {
    p <- p + geom_text_repel(
      data = df_strict, aes(label = .data[[rank]], color = Quadrant),
      family = FONT, size = pt_to_text(SIZE_QUADRANT_LABEL), fontface = label_face,
      hjust = 0, nudge_x = 65, direction = "y",
      force = 1.5, force_pull = 0.5, min.segment.length = 0,
      segment.color = "grey35", segment.size = LW_LEADER, segment.curvature = 0,
      point.padding = 0.25, box.padding = 0.25,
      seed = SEED_REPEL, max.overlaps = Inf, show.legend = FALSE
    )
  }

  p +
    scale_y_log10(labels = scales::comma_format(accuracy = 0.01),
                  breaks = c(0.01, 0.1, 1, 10, 100)) +
    scale_x_continuous(
      trans  = scales::trans_new("square", transform = function(x) x^1.5,
                                 inverse = function(x) x^(1/1.5)),
      breaks = c(0, 10, 25, 50, 75, 90, 100),
      limits = c(0, 128)
    ) +
    coord_cartesian(clip = "off") +
    scale_size_continuous(range = c(1.2, 4.5), guide = "none") +
    scale_color_manual(values = quadrant_colours, limits = names(quadrant_colours), drop = FALSE) +
    scale_shape_manual(values = quadrant_shapes,  limits = names(quadrant_shapes),  drop = FALSE) +
    labs(
      title    = title_if_enabled(title),
      subtitle = title_if_enabled(subtitle %||% sprintf("Threshold: Prevalence >= %d%%", threshold)),
      x = "Prevalence (%)", y = "Mean relative abundance (%)", color = "", shape = ""
    ) +
    theme_publication() +
    theme(legend.position = "bottom",
          legend.text     = element_text(size = SIZE_SECONDARY),
          plot.margin     = margin(3, 6, 3, 3, unit = "mm")) +
    guides(color = guide_legend(override.aes = list(size = 2.8), nrow = 1),
           shape = guide_legend(nrow = 1))
}

# Larvae (20 samples) 
df_larvae_norm <- normalise_with_stage(df_larvae_raw, "Genus")
p_quadrant_larvae <- plot_quadrant(
  core_scatter_data(df_larvae_norm, "Genus", n_distinct(df_larvae_norm$Sample), PREVALENCE_THRESHOLD),
  "Genus", PREVALENCE_THRESHOLD,
  title = "Larval sicrobiome structure (16S - Genus level)", align_high = FALSE
)
save_figure(p_quadrant_larvae, "Larval_Microbiome_Quadrants", width_mm = WIDTH_DOUBLE, height_mm = 110)

# --- Mature adults (4 samples) ---
df_adults_norm <- normalise_with_stage(df_16s %>% filter(Condition == "Mature_adults"), "Genus") %>%
  filter(!Genus %in% c("Non Assigné", "Unassigned"))
p_quadrant_adults <- plot_quadrant(
  core_scatter_data(df_adults_norm, "Genus", n_distinct(df_adults_norm$Sample), PREVALENCE_THRESHOLD),
  "Genus", PREVALENCE_THRESHOLD,
  title = "Adult Microbiome Structure (Mature adults - Genus level)", align_high = TRUE
)
save_figure(p_quadrant_adults, "Adult_Microbiome_Quadrants", width_mm = WIDTH_DOUBLE, height_mm = 105)

# --- Both quadrants in one figure ---
# "A : ..." / "B : ..." are panel titles rather than patchwork tags: tags
# took width away from the panels, titles only take one line of height.
PANEL_TITLE_QUADRANT_A <- "A : Larval microbiota"
PANEL_TITLE_QUADRANT_B <- "B : Mature adults microbiota"

panel_title_style <- theme(
  plot.title          = element_text(size = SIZE_BASE, face = "bold", family = FONT,
                                     color = "black", hjust = 0, margin = margin(b = 2)),
  plot.title.position = "plot"   # aligned on the left edge of the figure
)

quadrant_A <- p_quadrant_larvae + labs(title = PANEL_TITLE_QUADRANT_A) + panel_title_style
quadrant_B <- p_quadrant_adults + labs(title = PANEL_TITLE_QUADRANT_B) + panel_title_style

# stacked (one shared legend; the colour/shape limits are fixed so it merges)
p_quadrants_stacked <- (quadrant_A / quadrant_B) +
  plot_layout(guides = "collect") +
  plot_annotation(theme = theme_publication()) &
  theme(legend.position = "bottom")
save_figure(p_quadrants_stacked, "Microbiome_Quadrants_Larvae_Adults_AB",
            width_mm = WIDTH_DOUBLE, height_mm = 200)

# side by side (twice the double-column width, kept for the slides)
p_quadrants_side <- (quadrant_A | quadrant_B) +
  plot_layout(guides = "collect", widths = c(1, 1)) +
  plot_annotation(theme = theme_publication()) &
  theme(legend.position = "bottom", plot.margin = margin(2, 4, 2, 2, unit = "mm"))
save_figure(p_quadrants_side, "Microbiome_Quadrants_Larvae_Adults_AB_side",
            width_mm = WIDTH_DOUBLE * 2, height_mm = 100)


# ==============================================================================
# 8. FIGURE - GENUS HEATMAPS OF THE MOST VARIABLE STAGES (greyscale, 78 mm)
# ==============================================================================
# One small heatmap per stage (replicates x genera), only genera seen in at
# least 3 of the 4 replicates. The colour bar sits in its own row so it is
# centred on the whole figure.oui

heterogeneous_stages <- c("Tiny_larvae (2 mg)", "Pupae", "Young_adults")
heatmap_list <- list()

for (stage in heterogeneous_stages) {
  expected_reps <- meta %>% filter(Condition == stage) %>% pull(Sample) %>% as.character()

  df_stage <- df_16s %>%
    filter(Condition == stage) %>%
    normalise_with_stage("Genus") %>%
    filter(!Genus %in% c("Non Assigné", "Unassigned")) %>%
    group_by(Genus) %>%
    mutate(Nb_Present = sum(Relative_Abundance > 0)) %>%
    filter(Nb_Present >= 3) %>%
    ungroup()

  if (nrow(df_stage) == 0) next

  df_stage <- df_stage %>%
    mutate(Sample = factor(Sample, levels = expected_reps)) %>%
    complete(Sample, Genus, fill = list(Relative_Abundance = 0, Condition = stage)) %>%
    group_by(Genus) %>%
    mutate(Total_Abund = sum(Relative_Abundance)) %>%
    ungroup() %>%
    mutate(
      Genus      = fct_reorder(Genus, Total_Abund),
      Text_Label = ifelse(Relative_Abundance >= 0.05, sprintf("%.1f", Relative_Abundance), ""),
      Is_Dark    = Relative_Abundance > 25   # white text on the dark cells
    )

  heatmap_list[[stage]] <- ggplot(df_stage, aes(x = Sample, y = Genus, fill = Relative_Abundance)) +
    geom_tile(color = "white", linewidth = LW_THIN) +
    geom_text(aes(label = Text_Label, color = Is_Dark),
              family = FONT, size = pt_to_text(SIZE_MIN), fontface = "bold", show.legend = FALSE) +
    scale_color_manual(values = c("TRUE" = "white", "FALSE" = "black")) +
    scale_fill_gradientn(
      colors = c("#FFFFFF", "#D9D9D9", "#737373", "#1A1A1A"),
      values = rescale(c(0, 1, 20, 100)),
      limits = c(0, 100), name = "Relative abundance (%) :", breaks = c(0, 10, 50, 100)
    ) +
    scale_x_discrete(drop = FALSE) +
    facet_grid(. ~ Condition, labeller = labeller(Condition = clean_label)) +
    labs(x = NULL, y = NULL) +
    theme_publication() +
    theme(
      axis.text.x      = element_text(angle = 90, hjust = 1, vjust = 0.5, size = SIZE_MIN, face = "bold"),
      axis.text.y      = element_text(face = "italic", size = SIZE_MIN),
      strip.background = element_rect(fill = "grey30", color = "black", linewidth = LW_THIN),
      strip.text       = element_text(color = "white", face = "bold", size = SIZE_SECONDARY),
      panel.grid       = element_blank(),
      plot.margin      = margin(1.5, 2, 1.5, 1.5, unit = "mm")
    )
}

if (length(heatmap_list) > 0) {
  genus_counts <- sapply(heatmap_list, function(p) length(levels(p$data$Genus)))

  p_heatmaps <- wrap_plots(c(heatmap_list, list(guide_area())), ncol = 1, guides = "collect") +
    plot_layout(heights = c(genus_counts, 3)) +   # 3 = about 12 mm for the colour bar
    plot_annotation(
      title    = title_if_enabled("Intra-Stage Genus Matrices (16S)"),
      subtitle = title_if_enabled("Only genus present in >= 3/4 replicates are shown."),
      theme    = theme_publication()
    ) &
    guides(fill = guide_colourbar(title.position = "top", title.hjust = 0.5)) &
    theme(
      legend.position      = "bottom",
      legend.direction     = "horizontal",
      legend.justification = "center",
      legend.key.width     = unit(7, "mm"),
      legend.key.height    = unit(2.5, "mm"),
      legend.title         = element_text(size = SIZE_SECONDARY, face = "bold", hjust = 0.5),
      legend.text          = element_text(size = SIZE_MIN)
    )

  save_figure(p_heatmaps, "Genome_heterogeneous", width_mm = WIDTH_SINGLE,
              height_mm = min(225, max(100, sum(genus_counts) * 4.2 + 42)))
}


# ==============================================================================
# 9. FIGURES - PCoA (BRAY-CURTIS) AND DENDROGRAMS
# ==============================================================================
# Both dendrograms are built on the same PCoA, so it is computed only once:
#   - PCoA_BrayCurtis_16S_Dendrogram         : Manhattan on all PCoA axes
#   - Dendrogram_PCoA2D_Manhattan_Average_16S : Manhattan on axes 1 and 2 only
# Both use average linkage (UPGMA) and are cut into 4 clusters.

N_CLUSTERS <- 4

df_ordination <- df_16s %>% filter(Condition %in% ordination_stages)

genus_matrix <- normalise_to_100(df_ordination %>% filter(Genus != "Unassigned"), "Genus") %>%
  pivot_wider(id_cols = Sample, names_from = Genus,
              values_from = Relative_Abundance, values_fill = 0) %>%
  column_to_rownames("Sample")

pcoa_res <- wcmdscale(vegdist(genus_matrix, method = "bray"), eig = TRUE)

# --- PCoA plot ---
pcoa_coords <- as.data.frame(pcoa_res$points[, 1:2])
colnames(pcoa_coords) <- c("PCoA1", "PCoA2")
pcoa_coords$Sample <- rownames(pcoa_coords)
pcoa_coords$PCoA2  <- -pcoa_coords$PCoA2   # flipped so the larvae end up on top

var_pc1 <- round(pcoa_res$eig[1] / sum(pcoa_res$eig) * 100, 1)
var_pc2 <- round(pcoa_res$eig[2] / sum(pcoa_res$eig) * 100, 1)

df_plot_pcoa <- pcoa_coords %>%
  inner_join(meta %>% select(Sample, Condition) %>% mutate(Sample = as.character(Sample)), by = "Sample") %>%
  mutate(Condition = factor(Condition, levels = ordination_stages))

p_pcoa <- ggplot(df_plot_pcoa, aes(x = PCoA1, y = PCoA2, color = Condition, fill = Condition)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey70", linewidth = LW_THIN) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey70", linewidth = LW_THIN) +
  geom_point(size = 2.4, shape = 21, color = "black", stroke = STROKE_STD) +
  scale_color_manual(values = stage_colours, labels = clean_label) +
  scale_fill_manual(values = stage_colours, labels = clean_label) +
  labs(title = title_if_enabled("PCoA of the microbiome (Bray-Curtis)"),
       x = sprintf("PCoA1 (%s%%)", var_pc1), y = sprintf("PCoA2 (%s%%)", var_pc2),
       fill = "", color = "") +
  theme_publication() +
  theme(legend.position = "right")

save_figure(p_pcoa, "PCoA_BrayCurtis_16S_Plot", width_mm = WIDTH_DOUBLE, height_mm = 95)

# --- Dendrograms ---
# Clusters the samples, writes which sample fell in which cluster, and returns
# what the plotting function needs (tree, leaf labels, grey cluster boxes).
cluster_samples <- function(coords, k, tsv_name) {
  hc     <- hclust(dist(coords, method = "manhattan"), method = "average")
  dendro <- dendro_data(hc, type = "rectangle")
  groups <- cutree(hc, k = k)

  labels_df <- label(dendro) %>% rename(Sample = label) %>% left_join(meta, by = "Sample")
  labels_df$Cluster <- as.factor(groups[labels_df$Sample])

  labels_df %>%
    select(Cluster, Sample, Condition) %>%
    arrange(Cluster, Condition) %>%
    write_tsv(file.path(fig_dir, tsv_name))

  boxes <- labels_df %>%
    group_by(Cluster) %>%
    summarise(xmin = min(x) - 0.45, xmax = max(x) + 0.45, .groups = "drop") %>%
    mutate(ymin = -0.015, ymax = max(segment(dendro)$y) * 0.95)

  list(dendro = dendro, labels = labels_df, boxes = boxes)
}

# colour = TRUE : leaves coloured by stage, legend underneath
# colour = FALSE: black and white version, no legend
plot_dendrogram <- function(cl, y_label, title = NULL, subtitle = NULL, colour = TRUE) {
  tree_height <- max(segment(cl$dendro)$y)

  p <- ggplot() +
    geom_rect(data = cl$boxes, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "grey92", color = "black", linetype = "dashed", linewidth = LW_THIN,
              inherit.aes = FALSE) +
    geom_segment(data = segment(cl$dendro), aes(x = x, y = y, xend = xend, yend = yend),
                 color = if (colour) "grey50" else "grey30", linewidth = LW_STD)

  if (colour) {
    p <- p +
      geom_point(data = cl$labels, aes(x = x, y = y, fill = Condition),
                 shape = 21, size = 1.8, color = "black", stroke = STROKE_STD) +
      geom_text(data = cl$labels, aes(x = x, y = y - tree_height * 0.03, label = Sample, color = Condition),
                family = FONT, angle = 90, hjust = 1, vjust = 0.5,
                size = pt_to_text(SIZE_MIN), fontface = "bold", show.legend = FALSE) +
      scale_color_manual(values = stage_colours, breaks = names(stage_colours), labels = clean_label) +
      scale_fill_manual(values = stage_colours, breaks = names(stage_colours), labels = clean_label) +
      scale_y_continuous(expand = expansion(mult = c(0.35, 0.08))) +
      labs(title = title_if_enabled(title), subtitle = title_if_enabled(subtitle),
           x = NULL, y = y_label, color = "", fill = "") +
      theme_publication() +
      theme(panel.grid.major.x = element_blank(), axis.text.x = element_blank(),
            axis.ticks.x = element_blank(), legend.position = "bottom") +
      guides(fill = guide_legend(nrow = 2, byrow = TRUE))
  } else {
    p <- p +
      geom_point(data = cl$labels, aes(x = x, y = y),
                 shape = 21, size = 1.8, fill = "black", color = "black", stroke = STROKE_STD) +
      geom_text(data = cl$labels, aes(x = x, y = y - tree_height * 0.03, label = Sample),
                family = FONT, angle = 90, hjust = 1, vjust = 0.5,
                size = pt_to_text(SIZE_MIN), fontface = "bold", color = "black") +
      scale_y_continuous(expand = expansion(mult = c(0.35, 0.08))) +
      labs(x = NULL, y = y_label) +
      theme_publication() +
      theme(panel.grid.major.x = element_blank(), axis.text.x = element_blank(),
            axis.ticks.x = element_blank(), legend.position = "none")
  }
  p
}

# all PCoA axes
message(sprintf("  -> dendrogram on %d PCoA axes (Manhattan, UPGMA)", ncol(pcoa_res$points)))
clusters_all_axes <- cluster_samples(pcoa_res$points, N_CLUSTERS, "PCoA_BrayCurtis_16S_Clusters_Composition.tsv")
save_figure(
  plot_dendrogram(clusters_all_axes, "Dissimilarity height (Manhattan)",
                  title    = "Hierarchical clustering of the microbiome (PCoA, all axes)",
                  subtitle = "Space: PCoA (all axes) | Distance: Manhattan | Linkage: Average (UPGMA)"),
  "PCoA_BrayCurtis_16S_Dendrogram", width_mm = WIDTH_DOUBLE, height_mm = 105
)

# PCoA axes 1 and 2 only (colour + black and white)
clusters_2d <- cluster_samples(pcoa_res$points[, 1:2], N_CLUSTERS, "Dendrogram_PCoA2D_Manhattan_Average_16S_Clusters.tsv")
save_figure(
  plot_dendrogram(clusters_2d, "Dissimilarity height",
                  title    = "Hierarchical Clustering of the Microbiome",
                  subtitle = "Space: PCoA (Axes 1 & 2) | Distance: Manhattan | Linkage: Average (UPGMA)"),
  "Dendrogram_PCoA2D_Manhattan_Average_16S", width_mm = WIDTH_DOUBLE, height_mm = 105
)
save_figure(plot_dendrogram(clusters_2d, "Dissimilarity height", colour = FALSE),
            "Dendrogram_PCoA2D_Manhattan_Average_16S_NB", width_mm = WIDTH_DOUBLE, height_mm = 105)


# ==============================================================================
# 10. FIGURES - MIRROR PLOTS (greyscale, 165 mm)
# ==============================================================================
# Larvae on the left, the other group on the right, genus names in the
# middle. Bars are mean +/- SE; stars come from a Wilcoxon test per genus,
# BH-corrected. The legend is drawn by hand above each side so each label
# sits over its own half, whatever its length.


GAP_SPINE      <- 18                 # half-width of the central genus corridor
VAL_BREAKS     <- c(10, 20, 30)
BREAKS_X_SPINE <- c(-VAL_BREAKS - GAP_SPINE, VAL_BREAKS + GAP_SPINE)
LABELS_X_SPINE <- c(paste0(VAL_BREAKS, "%"), paste0(VAL_BREAKS, "%"))
SIZE_MIRROR_LABEL <- 8

plot_mirror <- function(stages_1, stages_2, label_1, label_2, colour_1, colour_2,
                        genera, title, file_name) {

  df_norm <- normalise_with_stage(df_16s %>% filter(Condition %in% c(stages_1, stages_2)), "Genus") %>%
    mutate(Stage = factor(ifelse(Condition %in% stages_1, label_1, label_2), levels = c(label_1, label_2)))

  # genera missing from a sample count as 0, otherwise the SE would be wrong
  samples_kept <- df_norm %>% distinct(Sample, Stage)
  df_full <- df_norm %>%
    filter(Genus %in% genera) %>%
    select(Sample, Genus, Relative_Abundance) %>%
    complete(Sample, Genus = genera, fill = list(Relative_Abundance = 0)) %>%
    left_join(samples_kept, by = "Sample")

  df_stats <- df_full %>%
    group_by(Genus) %>%
    summarise(
      Mean_G1 = mean(Relative_Abundance[Stage == label_1]),
      Mean_G2 = mean(Relative_Abundance[Stage == label_2]),
      p_raw   = tryCatch(wilcox.test(Relative_Abundance ~ Stage, exact = FALSE)$p.value,
                         error = function(e) 1),
      .groups = "drop"
    ) %>%
    mutate(
      Shift = Mean_G2 - Mean_G1,
      p_adj = p.adjust(p_raw, method = "BH"),
      Sig   = case_when(p_adj < 0.01 ~ "**", p_adj < 0.05 ~ "*", TRUE ~ "")
    )

  # genera ordered by the difference between the two groups
  df_plot <- df_full %>%
    group_by(Stage, Genus) %>%
    summarise(MeanAbund = mean(Relative_Abundance),
              SEAbund   = sd(Relative_Abundance) / sqrt(n()), .groups = "drop") %>%
    left_join(df_stats %>% select(Genus, Shift, Sig), by = "Genus") %>%
    mutate(Genus      = fct_reorder(Genus, Shift),
           Label_Text = ifelse(MeanAbund > 0 & MeanAbund < 0.05, "<0.1%", sprintf("%.1f%%", MeanAbund)))

  # bars start at +/- GAP_SPINE, the left side is mirrored to negative x
  df_bars <- df_plot %>%
    mutate(
      Genus_num     = as.numeric(Genus),
      X_min         = ifelse(Stage == label_1, -MeanAbund - GAP_SPINE, GAP_SPINE),
      X_max         = ifelse(Stage == label_1, -GAP_SPINE, MeanAbund + GAP_SPINE),
      Err_Min       = ifelse(Stage == label_1, X_min - SEAbund, pmax(GAP_SPINE, X_max - SEAbund)),
      Err_Max       = ifelse(Stage == label_1, pmin(-GAP_SPINE, X_min + SEAbund), X_max + SEAbund),
      Label_Pct_X   = ifelse(Stage == label_1, X_min - SEAbund - 1.5, X_max + SEAbund + 1.5),
      Label_Pct_Hj  = ifelse(Stage == label_1, 1, 0)
    )

  df_names <- df_stats %>%
    mutate(Genus        = factor(Genus, levels = levels(df_plot$Genus)),
           Genus_num    = as.numeric(Genus),
           Label_Center = trimws(paste0(Genus, " ", Sig)))

  # hand-made legend
  n_genera <- nlevels(df_plot$Genus)
  y_bottom <- 0.40
  y_top    <- n_genera + 0.55
  y_legend <- n_genera + 1.25
  key_w    <- 3.2    # legend key width (x units)
  key_h    <- 0.28   # legend key half-height (y units)

  df_grid   <- data.frame(x = BREAKS_X_SPINE)
  df_spines <- data.frame(x = c(-GAP_SPINE, GAP_SPINE))
  df_keys   <- data.frame(Stage = factor(c(label_1, label_2), levels = c(label_1, label_2)),
                          xmin  = c(-GAP_SPINE - key_w, GAP_SPINE),
                          xmax  = c(-GAP_SPINE,         GAP_SPINE + key_w),
                          ymin  = y_legend - key_h, ymax = y_legend + key_h)
  df_key_text <- data.frame(x = c(-GAP_SPINE - key_w - 1.5, GAP_SPINE + key_w + 1.5),
                            y = y_legend, label = c(label_1, label_2), hjust = c(1, 0))

  p <- ggplot() +
    geom_segment(data = df_grid, aes(x = x, xend = x, y = y_bottom, yend = y_top),
                 color = "grey80", linetype = "dotted", linewidth = LW_THIN) +
    geom_segment(data = df_spines, aes(x = x, xend = x, y = y_bottom, yend = y_top),
                 color = "black", linewidth = LW_STD) +
    geom_rect(data = df_bars, aes(xmin = X_min, xmax = X_max,
                                  ymin = Genus_num - 0.35, ymax = Genus_num + 0.35, fill = Stage),
              color = "black", linewidth = LW_STD) +
    geom_errorbarh(data = df_bars, aes(y = Genus_num, xmin = Err_Min, xmax = Err_Max),
                   height = 0.25, color = "black", linewidth = LW_STD) +
    geom_text(data = df_names, aes(x = 0, y = Genus_num, label = Label_Center),
              family = FONT, fontface = "bold.italic", size = pt_to_text(SIZE_MIRROR_LABEL), color = "black") +
    geom_text(data = df_bars, aes(x = Label_Pct_X, y = Genus_num, label = Label_Text, hjust = Label_Pct_Hj),
              family = FONT, fontface = "plain", size = pt_to_text(7.5), color = "black") +
    geom_rect(data = df_keys, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = Stage),
              color = "black", linewidth = LW_STD) +
    geom_text(data = df_key_text, aes(x = x, y = y, label = label, hjust = hjust),
              family = FONT, fontface = "bold", size = pt_to_text(SIZE_SECONDARY), color = "black") +
    scale_fill_manual(values = setNames(c(colour_1, colour_2), c(label_1, label_2)), guide = "none") +
    scale_x_continuous(breaks = BREAKS_X_SPINE, labels = LABELS_X_SPINE, expand = c(0, 0)) +
    scale_y_continuous(breaks = NULL, name = NULL, expand = c(0, 0)) +
    coord_cartesian(xlim = c(-64, 64), ylim = c(y_bottom, y_legend + 0.55), clip = "off") +
    labs(title    = title_if_enabled(title),
         subtitle = title_if_enabled("Mean relative abundance ± SE & FDR-adjusted Wilcoxon Test (*p<0.05, **p<0.01)"),
         x        = "Mean relative abundance (%)") +
    theme_publication() +
    theme(panel.border = element_blank(), panel.grid.major = element_blank(),
          axis.line.x  = element_line(color = "black", linewidth = LW_STD),
          axis.ticks.y = element_blank(),
          plot.margin  = margin(3, 5, 3, 5, unit = "mm"))

  save_figure(p, file_name, width_mm = WIDTH_DOUBLE, height_mm = max(98, n_genera * 6.5 + 26))
  invisible(list(plot = p, stats = df_stats))
}

colour_larvae    <- "#181818ff"   # near black
colour_adults    <- "#696666ff"   # mid grey
colour_substrate <- "#D9D9D9"     # light grey

genera_vs_adults <- c(
  "Staphylococcus", "Enterococcus", "Lactococcus", "Enterobacillus",
  "Spiroplasma", "Mammaliicoccus", "Weissella", "Brevibacterium",
  "Corynebacterium", "Serratia", "Brachybacterium", "Latilactobacillus",
  "Pediococcus", "Leuconostoc"
)
genera_vs_substrate <- c(
  "Staphylococcus", "Enterococcus", "Lactococcus", "Enterobacter",
  "Spiroplasma", "Mammaliicoccus", "Weissella", "Brevibacterium",
  "Corynebacterium", "Brachybacterium", "Pantoea", "Paenibacillus", "Massilia"
)

mirror_adults <- plot_mirror(
  larval_stages, "Mature_adults", "Larval microbiota", "Mature adult microbiota",
  colour_larvae, colour_adults, genera_vs_adults,
  title = "Taxonomic comparison of the larval and the adult microbiota",
  file_name = "Comparison_Mirror_Plot_Spine"
)
mirror_substrate <- plot_mirror(
  larval_stages, "Raw_substrate", "Larval microbiota", "Raw substrate",
  colour_larvae, colour_substrate, genera_vs_substrate,
  title = "Taxonomic comparison of the larval microbiota and the raw substrate",
  file_name = "Comparison_Mirror_Plot_Spine_Substrate"
)

# --- Both mirror plots together (same panel titles as the quadrants) ---
PANEL_TITLE_MIRROR_A <- "A"
PANEL_TITLE_MIRROR_B <- "B"

mirror_A <- mirror_adults$plot    + labs(title = PANEL_TITLE_MIRROR_A) + panel_title_style
mirror_B <- mirror_substrate$plot + labs(title = PANEL_TITLE_MIRROR_B) + panel_title_style
height_A <- max(98, length(genera_vs_adults)    * 6.5 + 26)
height_B <- max(98, length(genera_vs_substrate) * 6.5 + 26)

# stacked, panel heights follow the number of genera (capped at 225 mm)
p_mirror_stacked <- (mirror_A / mirror_B) +
  plot_layout(heights = c(length(genera_vs_adults) + 2, length(genera_vs_substrate) + 2)) +
  plot_annotation(theme = theme_publication())
save_figure(p_mirror_stacked, "Comparison_Mirror_Plots_AB",
            width_mm = WIDTH_DOUBLE, height_mm = min(225, height_A + height_B))

# side by side: each panel needs its own 165 mm or the genus corridor gets unreadable
p_mirror_side <- (mirror_A | mirror_B) +
  plot_layout(widths = c(1, 1)) +
  plot_annotation(theme = theme_publication())
save_figure(p_mirror_side, "Comparison_Mirror_Plots_AB_side",
            width_mm = WIDTH_DOUBLE * 2, height_mm = max(height_A, height_B))


# ==============================================================================
# 11. FIGURE - DIVERSITY AND BACTERIAL LOAD ALONG DEVELOPMENT (B&W, 165 mm)
# ==============================================================================
# Top panel   : Shannon (left axis) and within-stage Bray-Curtis (right axis)
# Bottom panel: relative bacterial load from qPCR (log10)
# No colour, so each axis title starts with the symbol of its curve
# (circle = Shannon, triangle = Bray-Curtis, square = load), and the right axis
# is grey like the Bray-Curtis curve.

BRAY_ON_SQRT <- TRUE   # Bray-Curtis on square-root abundances, as in charge_bacterial.R

COL_SHANNON <- "#000000ff"
COL_BRAY    <- "#6d6c6cff"
COL_LOAD    <- "#2e2e2eff"
LW_CURVE    <- pt_to_lw(0.75)

SYM_SHANNON <- "\u25CF"
SYM_BRAY    <- "\u25B2"
SYM_LOAD    <- "\u25A0"

# Significance letters, in the order of insect_stages
LETTERS_SHANNON <- c("bcd", "abc", "abcd", "ab", "ab", "a", "d", "cd", "abc")
LETTERS_LOAD    <- c("a", "a", "b", "b", "ab", "ab", "c", "a", "a")
SIZE_LETTERS    <- SIZE_MIN
LETTER_GAP      <- 0.04   # space above the error bar 

SHANNON_LETTER_POSITION <- c("haut", "haut", "haut", "haut", "haut", "haut", "haut", "haut", "haut")

# fixed height on the Shannon axis for a given letter (NA = automatic)
SHANNON_LETTER_Y        <- c(2.75, NA, NA, NA, NA, NA, NA, NA, NA)

if (!file.exists(load_file)) {
  warning("Bacterial load file not found: ", load_file, " -> Load_bacterial skipped.")
} else {
  suppressPackageStartupMessages(library(readxl))

  df_insect_only <- df_16s %>% filter(Condition %in% insect_stages)

  # Shannon: same per-sample values as section 4
  df_alpha_load <- alpha_by_stage %>%
    filter(Condition %in% insect_stages) %>%
    transmute(Condition = as.character(Condition), MeanShannon, SD_Shannon)

  df_beta_load <- bind_rows(lapply(insect_stages, function(cond) {
    df_c <- df_insect_only %>% filter(Condition == cond, Genus != "Unassigned")
    if (n_distinct(df_c$Sample) < 2) return(NULL)
    vals <- within_stage_bray(df_c, sqrt_first = BRAY_ON_SQRT)
    data.frame(Condition = cond, Beta_Mean = mean(vals),
               Beta_SD = ifelse(length(vals) > 1, sd(vals), 0))
  }))

  # sample names in the Excel file have spaces/accents to clean up
  df_load <- read_excel(load_file) %>%
    select(Sample_Raw = 1, Load_Log10 = `Log 10`) %>%
    mutate(
      Load_Log10 = as.numeric(str_replace(as.character(Load_Log10), ",", ".")),
      Sample     = recode(str_replace_all(Sample_Raw, c(" " = "", "é" = "e")), !!!trad_samples)
    ) %>%
    filter(!is.na(Load_Log10))

  df_load_stage <- meta %>%
    inner_join(df_load %>% select(Sample, Load_Log10), by = "Sample") %>%
    filter(Condition %in% insect_stages) %>%
    group_by(Condition) %>%
    summarise(Mean_Load = mean(Load_Log10, na.rm = TRUE),
              SD_Load   = ifelse(sum(!is.na(Load_Log10)) > 1, sd(Load_Log10, na.rm = TRUE), 0),
              .groups = "drop")

  # one column of equal width per stage, stage names on two lines
  two_line_label <- function(x) {
    x <- str_replace_all(x, "_", " ")
    ifelse(grepl("\\(", x), sub(" \\(", "\n(", x), sub(" ", "\n", x))
  }

  df_columns <- data.frame(Condition = insect_stages) %>%
    mutate(x_mid = row_number(), Label = two_line_label(Condition))

  if (length(LETTERS_SHANNON) != length(insect_stages) || length(LETTERS_LOAD) != length(insect_stages))
    warning("The number of significance letters does not match the number of stages (", length(insect_stages), ").")

  df_curves <- df_columns %>%
    left_join(df_alpha_load, by = "Condition") %>%
    left_join(df_beta_load,  by = "Condition") %>%
    left_join(df_load_stage %>% mutate(Condition = as.character(Condition)), by = "Condition") %>%
    mutate(Groupe         = "traj",
           Letter_Shannon = LETTERS_SHANNON[match(Condition, insect_stages)],
           Letter_Load    = LETTERS_LOAD[match(Condition, insect_stages)],
           Letter_Pos     = SHANNON_LETTER_POSITION[match(Condition, insect_stages)],
           Letter_Y       = SHANNON_LETTER_Y[match(Condition, insect_stages)])

  # Bray-Curtis is drawn on the Shannon scale and converted back on the right axis
  bray_factor <- max(df_curves$MeanShannon, na.rm = TRUE) / max(df_curves$Beta_Mean, na.rm = TRUE)

  stage_separators <- geom_vline(data = data.frame(x = head(df_columns$x_mid, -1) + 0.5),
                                 aes(xintercept = x), color = "grey75", linewidth = LW_THIN)
  stage_x_scale <- scale_x_continuous(limits = c(0.5, length(insect_stages) + 0.5), expand = c(0, 0),
                                      breaks = df_columns$x_mid, labels = df_columns$Label)
  theme_no_grid <- theme(axis.title.x = element_blank(),
                         panel.grid.major = element_blank(), panel.grid.minor = element_blank())

  # top panel 
  shannon_letter_rise <- function(d) LETTER_GAP * diff(range(c(d$MeanShannon - d$SD_Shannon,
                                                                d$MeanShannon + d$SD_Shannon), na.rm = TRUE))

  p_diversity <- ggplot(df_curves, aes(x = x_mid)) +
    stage_separators + stage_x_scale +
    geom_errorbar(aes(ymin = (Beta_Mean - Beta_SD) * bray_factor, ymax = (Beta_Mean + Beta_SD) * bray_factor),
                  color = COL_BRAY, width = 0.12, linewidth = LW_STD) +
    geom_errorbar(aes(ymin = MeanShannon - SD_Shannon, ymax = MeanShannon + SD_Shannon),
                  color = COL_SHANNON, width = 0.12, linewidth = LW_STD) +
    geom_line(aes(y = Beta_Mean * bray_factor, group = Groupe,
                  color = "Heterogeneity (Bray-Curtis)", linetype = "Heterogeneity (Bray-Curtis)"),
              linewidth = LW_CURVE) +
    geom_point(aes(y = Beta_Mean * bray_factor,
                   color = "Heterogeneity (Bray-Curtis)", shape = "Heterogeneity (Bray-Curtis)"), size = 2) +
    geom_line(aes(y = MeanShannon, group = Groupe,
                  color = "Diversity (Shannon)", linetype = "Diversity (Shannon)"), linewidth = LW_CURVE) +
    geom_point(aes(y = MeanShannon, color = "Diversity (Shannon)", shape = "Diversity (Shannon)"), size = 2.2) +

    geom_text(data = function(d) d %>%
                filter(Letter_Pos == "haut") %>%
                mutate(y_letter = ifelse(!is.na(Letter_Y), Letter_Y,
                                         MeanShannon + SD_Shannon + shannon_letter_rise(.))),
              aes(y = y_letter, label = Letter_Shannon),
              family = FONT, size = pt_to_text(SIZE_LETTERS), color = COL_SHANNON,
              vjust = 0, na.rm = TRUE, show.legend = FALSE) +

    geom_text(data = function(d) d %>% filter(Letter_Pos == "gauche"),
              aes(x = x_mid - 0.1, y = MeanShannon, label = Letter_Shannon),
              family = FONT, size = pt_to_text(SIZE_LETTERS), color = COL_SHANNON,
              hjust = 1, vjust = 0.5, na.rm = TRUE, show.legend = FALSE) +
    scale_y_continuous(
      name     = paste(SYM_SHANNON, "Shannon index"),
      sec.axis = sec_axis(~ . / bray_factor,
                          name   = paste0(SYM_BRAY, " Bray-Curtis dissimilarity\n(between replicates)"),
                          breaks = scales::pretty_breaks(n = 5))
    ) +
    scale_color_manual(values = c("Diversity (Shannon)" = COL_SHANNON,
                                  "Heterogeneity (Bray-Curtis)" = COL_BRAY), name = NULL) +
    scale_linetype_manual(values = c("Diversity (Shannon)" = "solid",
                                     "Heterogeneity (Bray-Curtis)" = "dashed"), name = NULL) +
    scale_shape_manual(values = c("Diversity (Shannon)" = 16,
                                  "Heterogeneity (Bray-Curtis)" = 17), name = NULL) +
    theme_publication() + theme_no_grid +
    theme(axis.text.x        = element_blank(),
          axis.ticks.x       = element_blank(),
          # vjust = 0 pushes the title against its axis; patchwork gives this
          # column the width of the 3-line load title below
          axis.title.y.left  = element_text(vjust = 0, margin = margin(r = 4)),
          axis.title.y.right = element_text(color = COL_BRAY, face = "bold", size = SIZE_BASE,
                                            lineheight = 1.05, hjust = 0.5),
          axis.text.y.right  = element_text(color = COL_BRAY, size = SIZE_SECONDARY),
          axis.ticks.y.right = element_line(color = COL_BRAY, linewidth = LW_STD),
          plot.margin        = margin(0, 0, 1, 0, unit = "mm"))

  # bottom panel 
  p_load <- ggplot(df_curves, aes(x = x_mid)) +
    stage_separators + stage_x_scale +
    geom_errorbar(aes(ymin = Mean_Load - SD_Load, ymax = Mean_Load + SD_Load),
                  color = COL_LOAD, width = 0.12, linewidth = LW_STD, na.rm = TRUE) +
    geom_line(aes(y = Mean_Load, group = Groupe,
                  color = "Relative bacterial load (log10)", linetype = "Relative bacterial load (log10)"),
              linewidth = LW_CURVE, na.rm = TRUE) +
    geom_point(aes(y = Mean_Load, color = "Relative bacterial load (log10)",
                   shape = "Relative bacterial load (log10)"), size = 2, na.rm = TRUE) +
    geom_text(aes(y = Mean_Load + SD_Load + LETTER_GAP * 2.2, label = Letter_Load),
              family = FONT, size = pt_to_text(SIZE_LETTERS), color = COL_LOAD,
              vjust = 0, na.rm = TRUE, show.legend = FALSE) +
    scale_y_continuous(
      name   = bquote(displaystyle(atop(
                 bold(.(paste0(SYM_LOAD, " Relative bacterial load"))),
                 displaystyle(atop(bold("(log10 (bacterial 16S copies /"),
                                   bolditalic("T. molitor") * bold(" GAPDH genes))")))))),
      limits = c(1, 3.2), breaks = c(1, 2, 3), oob = scales::squish
    ) +
    coord_cartesian(clip = "off") +
    scale_color_manual(values = c("Relative bacterial load (log10)" = COL_LOAD), name = NULL) +
    scale_linetype_manual(values = c("Relative bacterial load (log10)" = "dotted"), name = NULL) +
    scale_shape_manual(values = c("Relative bacterial load (log10)" = 15), name = NULL) +
    theme_publication() + theme_no_grid +
    theme(axis.text.x       = element_text(size = SIZE_MIN, face = "bold", lineheight = 0.9, color = "black"),
          axis.title.y.left = element_text(family = FONT, size = SIZE_BASE, color = "black",
                                           margin = margin(r = 4)),
          plot.margin       = margin(1, 0, 3, 0, unit = "mm"))

  p_load_bacterial <- (p_diversity / p_load) +
    plot_layout(heights = c(1.2, 0.95), guides = "collect") &
    theme(legend.position  = "top",
          legend.box       = "horizontal",
          legend.text      = element_text(family = FONT, size = SIZE_SECONDARY),
          legend.key.width = unit(10, "mm"))

  save_figure(p_load_bacterial, "Load_bacterial", width_mm = WIDTH_DOUBLE, height_mm = 130)
  outline_eps_text(file.path(fig_dir, "Load_bacterial.eps"))
}


# ==============================================================================
# 12. CATALOGUE DATA (16S + SHOTGUN)
# ==============================================================================


# SILVA 138.2 and Kraken2 do not always agree on families and orders, so a few
# are merged and gaps are filled from the rank below. Genera are left as they
# are (the genus merges are kept below, switched off, for reference).
harmonize_taxonomy <- function(tab) {
  tab %>%
    mutate(
      Genus = case_when(
        #Genus %in% c("Escherichia", "Shigella", "Escherichia-Shigella", "Escherichia/Shigella") ~ "Escherichia-Shigella",
        #Genus %in% c("Mycobacterium", "Mycolicibacterium", "Mycolicibacter", "Mycobacteroides", "Mycolicibacillus") ~ "Mycobacterium",
        #Genus %in% c("Bacillus", "Cytobacillus", "Mesobacillus", "Neobacillus", "Peribacillus", "Alkalihalobacillus", "Litchfieldia", "Metabacillus", "Priestia") ~ "Bacillus",
        #Genus %in% c("Pseudomonas", "Halopseudomonas", "Neopseudomonas") ~ "Pseudomonas",
        #Genus %in% c("Burkholderia", "Cupriavidus", "Paraburkholderia", "Caballeronia", "Trinickia") ~ "Burkholderia",
        #Genus %in% c("Mycoplasma", "Mesomycoplasma", "Metamycoplasma", "Mycoplasmopsis", "Mycoplasmoides", "Malacoplasma", "Ureaplasma", "Williamsoniiplasma") ~ "Mycoplasma",
        #Genus %in% c("Pantoea", "Erwinia", "Tatumella") ~ "Pantoea",
        #Genus %in% c("Mixta", "Dickeya", "Leclercia", "Mangrovibacter", "Enterobacillus", "Jejubacter", "Pluralibacter", "Klebsiella", "Raoultella") ~ "Enterobacter",
        #Genus %in% c("Vagococcus") ~ "Enterococcus",
        #Genus %in% c("Enhydrobacter") ~ "Moraxella",
        TRUE ~ Genus
      )
    ) %>%
    mutate(
      Family = case_when(
        Family %in% c("Enterobacteriaceae", "Erwiniaceae", "Pectobacteriaceae", "Morganellaceae", "Yersiniaceae", "Hafniaceae", "Budviciaceae") ~ "Enterobacteriaceae",
        Family %in% c("Burkholderiaceae", "Oxalobacteraceae") ~ "Burkholderiaceae",
        Family %in% c("Lactobacillaceae", "Leuconostocaceae") ~ "Lactobacillaceae",
        Family %in% c("Spiroplasmataceae", "Metamycoplasmataceae", "Mycoplasmoidaceae") ~ "Mycoplasmataceae",
        Family == "Unassigned" & Genus == "Exiguobacterium" ~ "Bacillaceae",
        Family == "Unassigned" & Genus %in% c("Baumannia", "Nardonella", "Profftella", "Steffania") ~ "Enterobacteriaceae",
        Family == "Unassigned" & Genus == "Chloracidobacterium" ~ "Blastocatellaceae",
        Family == "Unassigned" & Genus == "Staphylococcus" ~ "Staphylococcaceae",
        Family == "Unassigned" & Genus != "Unassigned" ~ paste0("Family_of_", Genus),
        TRUE ~ Family
      )
    ) %>%
    mutate(
      Order = case_when(
        Family == "Staphylococcaceae"  ~ "Staphylococcales",
        Family == "Enterobacteriaceae" ~ "Enterobacterales",
        Family == "Mycoplasmataceae"   ~ "Mycoplasmatales",
        Family == "Lactobacillaceae"   ~ "Lactobacillales",
        Family == "Moraxellaceae"      ~ "Pseudomonadales",
        Family == "Bacillaceae"        ~ "Bacillales",
        Order %in% c("Betaproteobacteriales") ~ "Burkholderiales",
        Order %in% c("Enterobacteriales")     ~ "Enterobacterales",
        Order == "Unassigned" & Family != "Unassigned" ~ paste0("Order_of_", str_remove(Family, "^Family_of_")),
        TRUE ~ Order
      )
    ) %>%
    mutate(
      Class = case_when(
        Order %in% c("Staphylococcales", "Bacillales", "Lactobacillales", "Mycoplasmatales") ~ "Bacilli",
        Order %in% c("Enterobacterales", "Pseudomonadales", "Burkholderiales", "Alteromonadales", "Oceanospirillales") ~ "Gammaproteobacteria",
        Class == "Betaproteobacteria"    ~ "Gammaproteobacteria",
        Class == "Epsilonproteobacteria" ~ "Campylobacteria",
        Class == "Actinomycetes"         ~ "Actinobacteria",
        Class == "Mollicutes"            ~ "Bacilli",
        Class == "Unassigned" & Order != "Unassigned" ~ paste0("Class_of_", str_remove(Order, "^Order_of_")),
        TRUE ~ Class
      )
    ) %>%
    mutate(
      Phylum = case_when(
        Class == "Bacilli"             ~ "Bacillota",
        Class == "Gammaproteobacteria" ~ "Pseudomonadota",
        Class == "Actinobacteria"      ~ "Actinomycetota",
        Class == "Campylobacteria"     ~ "Campylobacterota",
        Phylum %in% c("Pseudomonadota", "Proteobacteria") ~ "Pseudomonadota",
        Phylum %in% c("Bacillota", "Firmicutes", "Mycoplasmatota", "Tenericutes") ~ "Bacillota",
        Phylum %in% c("Bacteroidota", "Bacteroidetes") ~ "Bacteroidota",
        Phylum %in% c("Actinomycetota", "Actinobacteria", "Actinobacteriota") ~ "Actinomycetota",
        Phylum %in% c("Campylobacterota", "Epsilonbacteraeota") ~ "Campylobacterota",
        Phylum %in% c("Cyanobacteria", "Cyanobacteriota") ~ "Cyanobacteriota",
        Phylum == "Unassigned" & Class != "Unassigned" ~ paste0("Phylum_of_", str_remove(Class, "^Class_of_")),
        TRUE ~ Phylum
      )
    ) %>%
    # species written in full: "Genus epithet"
    mutate(
      Species = case_when(
        Species == "Unassigned" ~ "Unassigned",
        Genus == "Unassigned"   ~ str_replace_all(Species, "_", " "),
        str_detect(str_to_lower(Species), fixed(str_to_lower(Genus))) ~ str_replace_all(Species, "_", " "),
        TRUE ~ paste(Genus, str_replace_all(Species, "_", " "), sep = " ")
      )
    )
}

# 16S: stages from the sample dictionary, taxonomy harmonised ---
catalog_16s <- harmonize_taxonomy(long_16s) %>%
  mutate(Condition = s16_sample_to_condition[Sample]) %>%
  filter(!is.na(Condition)) %>%
  mutate(Sample = ifelse(Sample %in% names(trad_samples), trad_samples[Sample], Sample))

# samples missing from the dictionary are dropped above, so say which ones
dropped_samples <- setdiff(unique(long_16s$Sample), names(s16_sample_to_condition))
if (length(dropped_samples) > 0) {
  message(sprintf("   -> WARNING: %d 16S sample(s) have no stage in raw_sample_to_stage and were dropped: %s",
                  length(dropped_samples), paste(dropped_samples, collapse = ", ")))
}

# Shotgun: bacteria and archaea only ---
if (file.exists(shotgun_file)) {
  catalog_shotgun <- read_qiime_like_tsv(shotgun_file) %>%
    pivot_longer(cols = -Taxonomy, names_to = "Sample", values_to = "Count") %>%
    filter(Count > 0) %>%
    filter(!grepl("Chloroplast|Mitochondria|Mitochondrion", Taxonomy, ignore.case = TRUE)) %>%
    mutate(
      Domain  = vapply(Taxonomy, extract_rank, character(1), "d__"),
      Phylum  = vapply(Taxonomy, extract_rank, character(1), "p__"),
      Class   = vapply(Taxonomy, extract_rank, character(1), "c__"),
      Order   = vapply(Taxonomy, extract_rank, character(1), "o__"),
      Family  = vapply(Taxonomy, extract_rank, character(1), "f__"),
      Genus   = vapply(Taxonomy, extract_rank, character(1), "g__"),
      Species = vapply(Taxonomy, extract_rank, character(1), "s__")
    ) %>%
    mutate(Condition = shotgun_sample_to_condition[Sample]) %>%
    filter(!is.na(Condition)) %>%
    filter(Domain %in% c("Bacteria", "Archaea")) %>%
    harmonize_taxonomy()
} else {
  catalog_shotgun <- tibble(Sample = character(), Count = numeric(), Condition = character(),
                            Phylum = character(), Class = character(), Order = character(),
                            Family = character(), Genus = character(), Species = character())
}


# =============================================================================
# 13. EXCEL CATALOGUE 
# =============================================================================

ranks_to_report <- c("1_Phylum" = "Phylum", "2_Class" = "Class", "3_Order" = "Order",
                     "4_Family" = "Family", "5_Genus" = "Genus", "6_Species" = "Species")

wb <- createWorkbook()

# cell styles 
xl_style <- function(...) createStyle(fontName = "Arial", border = "TopBottomLeftRight", ...)

style_header_16s   <- xl_style(fontSize = 11, fontColour = "white", fgFill = "#2E7D32", halign = "CENTER", textDecoration = "bold")
style_header_shot  <- xl_style(fontSize = 11, fontColour = "white", fgFill = "#C62828", halign = "CENTER", textDecoration = "bold")
style_header_taxon <- xl_style(fontSize = 11, fontColour = "white", fgFill = "#2E4057", halign = "CENTER", textDecoration = "bold")
style_num          <- xl_style(fontSize = 10, numFmt = "0.00", halign = "RIGHT")
style_txt          <- xl_style(fontSize = 10)
style_total        <- xl_style(fontSize = 10, textDecoration = "bold", fgFill = "#D9E8F5", halign = "RIGHT")
style_total_txt    <- xl_style(fontSize = 10, textDecoration = "bold", fgFill = "#D9E8F5")
style_na_num       <- xl_style(fontSize = 10, fontColour = "#900C3F", fgFill = "#FADBD8", numFmt = "0.00", textDecoration = "bold", halign = "RIGHT")
style_na_txt       <- xl_style(fontSize = 10, fontColour = "#900C3F", fgFill = "#FADBD8", textDecoration = c("bold", "italic"))

# number of replicates carrying the taxon: green 4+, yellow 3, orange 2, red 1
style_rep <- list(
  "4" = xl_style(fontSize = 10, fontColour = "#000000", fgFill = "#C3E6CB", halign = "CENTER", textDecoration = "bold"),
  "3" = xl_style(fontSize = 10, fontColour = "#000000", fgFill = "#FFEEBA", halign = "CENTER", textDecoration = "bold"),
  "2" = xl_style(fontSize = 10, fontColour = "#FFFFFF", fgFill = "#FD7E14", halign = "CENTER", textDecoration = "bold"),
  "1" = xl_style(fontSize = 10, fontColour = "#FFFFFF", fgFill = "#DC3545", halign = "CENTER", textDecoration = "bold")
)

# One 16S sheet: for each rank, mean abundance, number of replicates where
# the taxon is found, then one column per replicate and a total row.
write_16s_sheet <- function(wb, sheet_name, df_subset, ranks) {
  if (nrow(df_subset) == 0) return(invisible(NULL))

  addWorksheet(wb, sheet_name)
  row <- 1
  n_samples <- length(unique(df_subset$Sample))

  for (rank in ranks) {
    norm_df <- normalise_to_100(df_subset, rank)

    mean_df <- norm_df %>% group_by(Taxon = !!sym(rank)) %>%
      summarise(Average_16S = sum(Relative_Abundance) / n_samples, .groups = "drop")
    presence_df <- norm_df %>% filter(Relative_Abundance > 0) %>%
      group_by(Taxon = !!sym(rank)) %>% summarise(Replicate_Count = n(), .groups = "drop")
    wide_df <- norm_df %>% select(Sample, Taxon = !!sym(rank), Relative_Abundance) %>%
      pivot_wider(names_from = Sample, values_from = Relative_Abundance, values_fill = 0)

    sheet_df <- mean_df %>%
      left_join(presence_df, by = "Taxon") %>%
      left_join(wide_df, by = "Taxon") %>%
      mutate(Replicate_Count = replace_na(Replicate_Count, 0)) %>%
      arrange(Taxon == "Unassigned", desc(Average_16S))

    value_cols <- setdiff(names(sheet_df), c("Taxon", "Replicate_Count"))
    sheet_df <- sheet_df %>% mutate(across(all_of(value_cols), ~ round(.x, 3)))

    total_row <- sheet_df %>%
      summarise(across(all_of(value_cols), sum)) %>%
      mutate(Taxon = "Total (%)", Replicate_Count = NA_real_) %>%
      select(Taxon, Average_16S, Replicate_Count, everything())
    sheet_df <- bind_rows(sheet_df, total_row)

    writeData(wb, sheet_name, x = paste0("■ RANK: ", rank), startRow = row)
    addStyle(wb, sheet_name, style_header_taxon, rows = row, cols = 1)
    row <- row + 1

    writeData(wb, sheet_name, sheet_df, startRow = row, keepNA = FALSE)
    addStyle(wb, sheet_name, style_header_16s, rows = row, cols = 2:ncol(sheet_df), gridExpand = TRUE)

    n_rows   <- nrow(sheet_df)
    body     <- (row + 1):(row + n_rows - 1)
    num_cols <- c(2, 4:ncol(sheet_df))
    addStyle(wb, sheet_name, style_txt, rows = body, cols = 1)
    addStyle(wb, sheet_name, style_num, rows = body, cols = num_cols, gridExpand = TRUE)

    rep_class <- as.character(pmin(sheet_df$Replicate_Count, 4))
    for (k in names(style_rep)) {
      idx <- which(rep_class == k)
      if (length(idx) > 0) addStyle(wb, sheet_name, style_rep[[k]], rows = row + idx, cols = 3)
    }

    na_idx <- which(sheet_df$Taxon == "Unassigned")
    if (length(na_idx) > 0) {
      addStyle(wb, sheet_name, style_na_txt, rows = row + na_idx, cols = 1)
      addStyle(wb, sheet_name, style_na_num, rows = row + na_idx, cols = num_cols, gridExpand = TRUE)
    }

    addStyle(wb, sheet_name, style_total_txt, rows = row + n_rows, cols = 1)
    addStyle(wb, sheet_name, style_total, rows = row + n_rows, cols = c(2, 4:ncol(sheet_df)), gridExpand = TRUE)
    addStyle(wb, sheet_name, style_total, rows = row + n_rows, cols = 3)

    row <- row + n_rows + 2   # one empty row between ranks
  }

  setColWidths(wb, sheet_name, cols = 1, widths = 45)
  setColWidths(wb, sheet_name, cols = 2, widths = 15)
  setColWidths(wb, sheet_name, cols = 3, widths = 12)
  setColWidths(wb, sheet_name, cols = 4:(3 + max(n_samples, 12)), widths = 12)
}

# One shotgun sheet: one library per stage, so only the abundance column.
write_shotgun_sheet <- function(wb, sheet_name, df_subset, ranks) {
  if (nrow(df_subset) == 0) return(invisible(NULL))

  addWorksheet(wb, sheet_name)
  row <- 1

  for (rank in ranks) {
    sheet_df <- normalise_to_100(df_subset, rank) %>%
      group_by(Taxon = !!sym(rank)) %>%
      summarise(Shotgun_Abundance = sum(Relative_Abundance), .groups = "drop") %>%
      arrange(Taxon == "Unassigned", desc(Shotgun_Abundance)) %>%
      mutate(Shotgun_Abundance = round(Shotgun_Abundance, 3))

    total_row <- sheet_df %>%
      summarise(Shotgun_Abundance = sum(Shotgun_Abundance)) %>%
      mutate(Taxon = "Total (%)") %>%
      select(Taxon, everything())
    sheet_df <- bind_rows(sheet_df, total_row)

    writeData(wb, sheet_name, x = paste0("■ RANK: ", rank), startRow = row)
    addStyle(wb, sheet_name, style_header_taxon, rows = row, cols = 1)
    row <- row + 1

    writeData(wb, sheet_name, sheet_df, startRow = row)
    addStyle(wb, sheet_name, style_header_shot, rows = row, cols = 2, gridExpand = TRUE)

    n_rows <- nrow(sheet_df)
    body   <- (row + 1):(row + n_rows - 1)
    addStyle(wb, sheet_name, style_txt, rows = body, cols = 1)
    addStyle(wb, sheet_name, style_num, rows = body, cols = 2, gridExpand = TRUE)

    na_idx <- which(sheet_df$Taxon == "Unassigned")
    if (length(na_idx) > 0) {
      addStyle(wb, sheet_name, style_na_txt, rows = row + na_idx, cols = 1)
      addStyle(wb, sheet_name, style_na_num, rows = row + na_idx, cols = 2, gridExpand = TRUE)
    }

    addStyle(wb, sheet_name, style_total_txt, rows = row + n_rows, cols = 1)
    addStyle(wb, sheet_name, style_total, rows = row + n_rows, cols = 2, gridExpand = TRUE)

    row <- row + n_rows + 2
  }

  setColWidths(wb, sheet_name, cols = 1, widths = 45)
  setColWidths(wb, sheet_name, cols = 2, widths = 20)
}

# one 16S sheet and one shotgun sheet per stage (sheet names max 31 characters)
catalog_stages <- intersect(unname(trad_conditions), unique(c(catalog_16s$Condition, catalog_shotgun$Condition)))
message("   -> stages in the export: ", paste(catalog_stages, collapse = " | "))

for (stage in catalog_stages) {
  write_16s_sheet(wb, substr(paste0("16S_", stage), 1, 31),
                  catalog_16s %>% filter(Condition == stage), ranks_to_report)
  write_shotgun_sheet(wb, substr(paste0("Shot_", stage), 1, 31),
                      catalog_shotgun %>% filter(Condition == stage), ranks_to_report)
}

# pooled sheets: the 20 larval samples, all insect stages, insect + raw substrate
write_16s_sheet(wb, "16S_Larval_Stage",
                catalog_16s %>% filter(Condition %in% larval_stages), ranks_to_report)
write_16s_sheet(wb, "16S_Average_By_Condition",
                catalog_16s %>% filter(Condition %in% setdiff(unname(trad_conditions), c("Raw_substrate", "Final_substrate"))),
                ranks_to_report)
write_16s_sheet(wb, "16S_Average_With_Substrate",
                catalog_16s %>% filter(Condition %in% setdiff(unname(trad_conditions), "Final_substrate")),
                ranks_to_report)

if (length(names(wb)) > 0) {
  saveWorkbook(wb, excel_file, overwrite = TRUE)
  message("   -> Excel file written: ", excel_file)
} else {
  message("   -> nothing to export.")
}


# ==============================================================================
# 14. TABLES - PHYLUM COMPOSITION AND TAXONOMIC RICHNESS (gt)
# ==============================================================================
# Same light style as the QC tables: Arial 8 pt, thin black rules at the top,
# under the header and at the bottom, nothing between rows.



# gt table -> .svg + .eps at the exact size of the table. Chrome (chromote)
# prints a PDF the size of the table, then Inkscape (or pdftocairo) converts
# it. Anything failing here only gives a warning.
export_gt_vector <- function(gt_obj, path_base, width_px = 1400) {
  tmp_dir <- tempfile("gt_vector_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  f_html <- file.path(tmp_dir, "table.html")
  f_pdf  <- file.path(tmp_dir, "table.pdf")
  f_svg  <- paste0(path_base, ".svg")
  f_eps  <- paste0(path_base, ".eps")

  page <- paste0(
    '<!DOCTYPE html><html><head><meta charset="utf-8"><style>',
    '@page { margin: 0; } html, body { margin: 0; padding: 0; background: white; }',
    'div.bloc { display: inline-block; padding: 2px; }',
    'div.bloc table { margin: 0 !important; }',
    '</style></head><body><div class="bloc">',
    as.character(as_raw_html(gt_obj, inline_css = TRUE)),
    '</div></body></html>')
  con <- file(f_html, open = "w", encoding = "UTF-8"); writeLines(page, con); close(con)

  pdf_ok <- tryCatch({
    b <- chromote::ChromoteSession$new(width = width_px, height = 1200)
    on.exit(try(b$close(), silent = TRUE), add = TRUE)
    p <- b$Page$loadEventFired(wait_ = FALSE)
    b$Page$navigate(paste0("file://", normalizePath(f_html)), wait_ = FALSE)
    b$wait_for(p)
    dims <- b$Runtime$evaluate(
      "document.fonts.ready.then(() => { const r = document.querySelector('div.bloc').getBoundingClientRect(); return Math.ceil(r.width) + ',' + Math.ceil(r.height); })",
      awaitPromise = TRUE)$result$value
    wh <- as.numeric(strsplit(dims, ",")[[1]]) + 2
    b$screenshot_pdf(filename = f_pdf, pagesize = wh / 96, margins = 0, units = "in", print_background = TRUE)
    file.exists(f_pdf)
  }, error = function(e) {
    warning(sprintf("No intermediate PDF for '%s': %s", basename(path_base), conditionMessage(e)))
    FALSE
  })
  if (!isTRUE(pdf_ok)) return(invisible(FALSE))

  if (nzchar(Sys.which("inkscape"))) {
    r_svg <- system2("inkscape", c(shQuote(f_pdf), "--export-type=svg", "--export-area-page",
                                   paste0("--export-filename=", shQuote(f_svg))), stdout = FALSE, stderr = FALSE)
    r_eps <- system2("inkscape", c(shQuote(f_pdf), "--export-type=eps", "--export-area-page", "--export-text-to-path",
                                   paste0("--export-filename=", shQuote(f_eps))), stdout = FALSE, stderr = FALSE)
  } else if (nzchar(Sys.which("pdftocairo"))) {
    r_svg <- system2("pdftocairo", c("-svg", shQuote(f_pdf), shQuote(f_svg)), stdout = FALSE, stderr = FALSE)
    r_eps <- system2("pdftocairo", c("-eps", shQuote(f_pdf), shQuote(f_eps)), stdout = FALSE, stderr = FALSE)
  } else {
    warning("No SVG/EPS: neither inkscape nor pdftocairo is installed ",
            "(sudo apt install inkscape  or  sudo apt install poppler-utils)")
    return(invisible(FALSE))
  }
  if (r_svg != 0 || !file.exists(f_svg)) warning("SVG conversion failed: ", f_svg)
  if (r_eps != 0 || !file.exists(f_eps)) warning("EPS conversion failed: ", f_eps)
  message(sprintf("      -> %s.svg / .eps", basename(path_base)))
  invisible(TRUE)
}

# options shared by both tables
gt_light_style <- function(gt_obj, side_padding) {
  gt_obj %>%
    opt_table_font(font = "Arial") %>%
    tab_options(
      table.font.size                   = "8pt",
      column_labels.font.size           = "8pt",
      column_labels.font.weight         = "bold",
      data_row.padding                  = px(2),
      data_row.padding.horizontal       = px(side_padding),
      column_labels.padding.horizontal  = px(side_padding),
      table_body.hlines.style           = "hidden",
      table.border.top.color            = "black", table.border.top.width            = px(1),
      table.border.bottom.color         = "black", table.border.bottom.width         = px(1),
      column_labels.border.top.color    = "black", column_labels.border.top.width    = px(1),
      column_labels.border.bottom.color = "black", column_labels.border.bottom.width = px(1),
      table_body.border.bottom.color    = "black", table_body.border.bottom.width    = px(1),
      heading.title.font.size           = "9pt",
      heading.padding                   = px(2),
      heading.border.bottom.style       = "hidden"
    )
}

# 14.a Phylum composition 
# Mean relative abundance per stage (Microlarvae to L4, then mature adults), with the mean of the 20 larval samples inserted after L4. 
# Phyla that never reach 0.01 % are dropped; Unassigned goes last
phylum_stages <- c(larval_stages, "Mature_adults")
LARVAL_MEAN   <- "Larval Stage (Mean)"

phylum_per_sample <- catalog_16s %>%
  filter(Condition %in% phylum_stages) %>%
  mutate(Phylum = ifelse(is.na(Phylum) | trimws(Phylum) == "", "Unassigned", Phylum)) %>%
  group_by(Sample, Condition, Phylum) %>%
  summarise(Count = sum(Count), .groups = "drop") %>%
  group_by(Sample) %>%
  mutate(Relative_Abundance = (Count / sum(Count)) * 100) %>%
  ungroup()

phylum_by_stage <- phylum_per_sample %>%
  group_by(Condition, Phylum) %>%
  summarise(Relative_Abundance = mean(Relative_Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Condition, values_from = Relative_Abundance, values_fill = 0)

phylum_larval_mean <- phylum_per_sample %>%
  filter(Condition %in% larval_stages) %>%
  group_by(Phylum) %>%
  summarise(!!LARVAL_MEAN := mean(Relative_Abundance), .groups = "drop")

phylum_table <- full_join(phylum_by_stage, phylum_larval_mean, by = "Phylum") %>%
  mutate(across(where(is.numeric), ~ replace_na(., 0))) %>%
  rowwise() %>%
  mutate(Max_Score = max(c_across(where(is.numeric)))) %>%
  ungroup() %>%
  filter(Max_Score > 0.01) %>%
  mutate(Global_Mean = rowMeans(select(., where(is.numeric), -Max_Score))) %>%
  arrange(Phylum == "Unassigned", desc(Global_Mean)) %>%
  select(-Global_Mean, -Max_Score)

column_order <- c("Phylum", larval_stages, LARVAL_MEAN, "Mature_adults")
phylum_table <- phylum_table %>% select(all_of(intersect(column_order, colnames(phylum_table))))

write.table(phylum_table, file.path(catalog_dir, "Table_Phyla_16S_Individual_Samples.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

value_cols <- setdiff(names(phylum_table), "Phylum")
header_labels <- setNames(as.list(gsub("_", " ", value_cols)), value_cols)
header_labels[["Phylum"]] <- "Bacterial phylum"
if (LARVAL_MEAN %in% value_cols) header_labels[[LARVAL_MEAN]] <- "Larval stage (mean)"

gt_phyla <- phylum_table %>%
  gt() %>%
  cols_label(.list = header_labels) %>%
  fmt_percent(columns = all_of(value_cols), decimals = 2, scale_values = FALSE) %>%
  cols_align(align = "right", columns = all_of(value_cols)) %>%
  cols_align(align = "left",  columns = Phylum) %>%
  tab_style(style = cell_text(style = "italic"), locations = cells_body(columns = Phylum)) %>%
  tab_style(style = cell_text(color = "#727171", style = "normal"),     # Unassigned in grey, upright
            locations = cells_body(columns = everything(), rows = Phylum == "Unassigned")) %>%
  gt_light_style(side_padding = 5)

if (LARVAL_MEAN %in% value_cols) {
  gt_phyla <- gt_phyla %>%
    tab_style(style = cell_text(weight = "bold"), locations = cells_body(columns = all_of(LARVAL_MEAN)))
}

gt_phyla <- gt_phyla %>%
  tab_header(title = md("**16S phylum composition**")) %>%
  opt_align_table_header(align = "left")

gtsave(gt_phyla, file.path(catalog_dir, "Table_Phyla_16S_Individual_Samples.png"),
       vwidth = max(900, 90 * ncol(phylum_table)), zoom = 3)
export_gt_vector(gt_phyla, file.path(catalog_dir, "Table_Phyla_16S_Individual_Samples"))

# 14b. Taxonomic richness
# Number of distinct sequences and taxa per rank, for each stage, for the 20 larval samples together

# placeholders are not real taxa
count_taxa <- function(x) n_distinct(x[!x %in% c("Unassigned", "Non Assigné", "")])

summarise_richness <- function(df) {
  df %>% summarise(
    Samples     = n_distinct(Sample),
    N_Sequences = n_distinct(Taxonomy),
    Phyla       = count_taxa(Phylum),
    Classes     = count_taxa(Class),
    Orders      = count_taxa(Order),
    Families    = count_taxa(Family),
    Genera      = count_taxa(Genus),
    Species     = count_taxa(Species),
    .groups     = "drop"
  )
}

df_richness <- catalog_16s %>%
  filter(Count > 0, Condition != "Final_substrate")

# row order of the table; slot 8 is the larval total, 12 the whole data set
richness_order <- c("Raw_substrate" = 1, "Tiny_larvae (2 mg)" = 2, "Microlarvae (7 mg)" = 3,
                    "Larvae_L1 (14 mg)" = 4, "Larvae_L2 (40 mg)" = 5, "Larvae_L3 (65 mg)" = 6,
                    "Larvae_L4 (100 mg)" = 7, "Pupae" = 9, "Young_adults" = 10, "Mature_adults" = 11)

richness_table <- bind_rows(
  df_richness %>% group_by(Condition) %>% summarise_richness() %>%
    mutate(Sort_Index = unname(richness_order[Condition])),
  df_richness %>% filter(Condition %in% larval_stages) %>% summarise_richness() %>%
    mutate(Condition = "↳ TOTAL LARVAL STAGES (Microlarvae to Larvae_L4)", Sort_Index = 8),
  df_richness %>% summarise_richness() %>%
    mutate(Condition = "GLOBAL DATASET (Host + Substrate)", Sort_Index = 12)
) %>%
  filter(!is.na(Sort_Index)) %>%
  arrange(Sort_Index) %>%
  select(Condition, Samples, N_Sequences, Phyla, Classes, Orders, Families, Genera, Species) %>%
  rename(Groupe = Condition)

write.table(richness_table, file.path(catalog_dir, "Taxonomic_Richness_Summary_Unified.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

# Display version: the larval block is framed by two thin rules (above
# Microlarvae, under the larval total), the total is bold on light grey, the
# whole data set row is bold with a rule above it. The TSV keeps the raw labels.
richness_display <- richness_table %>%
  mutate(
    Type = case_when(
      Groupe %in% larval_stages              ~ "larva",
      grepl("TOTAL LARVAL STAGES", Groupe)   ~ "subtotal",
      grepl("^GLOBAL DATASET", Groupe)       ~ "global",
      TRUE                                   ~ "stage"
    ),
    Groupe = case_when(
      Type == "subtotal" ~ "↳ TOTAL LARVAL STAGES (Microlarvae to Larvae L4)",
      Type == "global"   ~ "GLOBAL DATASET (host + substrate)",
      TRUE               ~ gsub("_", " ", Groupe)
    )
  )

# The rule under the larval total is drawn as a top border of the next row:
# a bottom border on the total itself is hidden by the "hidden" row lines
# (in CSS, "hidden" always wins over a collapsed border).
row_after_total <- min(which(richness_display$Type == "subtotal") + 1, nrow(richness_display))

gt_richness <- richness_display %>%
  gt() %>%
  tab_header(title = md("**Taxonomic richness summary (16S)**")) %>%
  opt_align_table_header(align = "left") %>%
  cols_hide(columns = Type) %>%
  cols_label(Groupe = "Developmental stage", Samples = "Samples (n)", N_Sequences = "MATAM-ASVs",
             Phyla = "Phyla", Classes = "Classes", Orders = "Orders", Families = "Families",
             Genera = "Genera", Species = "Species") %>%
  fmt_number(columns = N_Sequences, decimals = 0, use_seps = TRUE) %>%
  cols_align(align = "center",
             columns = c(Samples, N_Sequences, Phyla, Classes, Orders, Families, Genera, Species)) %>%
  cols_align(align = "left", columns = Groupe) %>%
  tab_style(style = cell_borders(sides = "top", color = "black", weight = px(1)),
            locations = cells_body(rows = Type == "larva" & grepl("Microlarvae", Groupe))) %>%
  tab_style(style = cell_borders(sides = "top", color = "black", weight = px(1)),
            locations = cells_body(rows = row_after_total)) %>%
  tab_style(style = list(cell_text(weight = "bold"), cell_fill(color = "#EFEFEF")),
            locations = cells_body(rows = Type == "subtotal")) %>%
  tab_style(style = cell_text(weight = "bold"),
            locations = cells_body(rows = Type == "global")) %>%
  tab_style(style = cell_borders(sides = "top", color = "black", weight = px(1)),
            locations = cells_body(rows = Type == "global")) %>%
  gt_light_style(side_padding = 6)

gtsave(gt_richness, file.path(catalog_dir, "Taxonomic_Richness_Table_Unified.png"), vwidth = 900, zoom = 3)
export_gt_vector(gt_richness, file.path(catalog_dir, "Taxonomic_Richness_Table_Unified"))

message("=> All figures and tables written.")
