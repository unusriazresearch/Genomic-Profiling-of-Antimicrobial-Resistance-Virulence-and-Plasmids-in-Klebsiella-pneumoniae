# =====================================================================
# KpSC Bangladesh genomic survey - reproducible analysis script
# Save as: D:/AMR_Project/scripts/analysis.R
# Run in a fresh R session:  source("D:/AMR_Project/scripts/analysis.R")
# NOTE: assembled from the steps run interactively; first full run may
# need small fixes. Check the printed checks (CHECK) after each section.
# =====================================================================

library(tidyverse)
library(pheatmap)
library(RColorBrewer)

# Set this to the project folder on your computer (or set env var KPSC_PROJ)
proj    <- Sys.getenv("KPSC_PROJ", "D:/AMR_Project")
raw_dir <- file.path(proj, "data/raw")
gen_dir <- file.path(proj, "data/genomes")
res_dir <- file.path(proj, "results")
fig_dir <- file.path(proj, "figures")
meta_fn <- file.path(proj, "data/metadata/bvbrc_kp_bangladesh.csv")
dir.create(gen_dir, showWarnings = FALSE)
dir.create(fig_dir, showWarnings = FALSE)

read_chr <- function(f) read_csv(f, col_types = cols(.default = col_character()),
                                 show_col_types = FALSE)
read_group <- function(prefix) {
  fs <- list.files(res_dir, pattern = paste0("^", prefix), full.names = TRUE)
  fs |> set_names(str_extract(basename(fs), "K[pvq]")) |>
    map_dfr(read_chr, .id = "species_group")
}
save_pheat <- function(p, file, w = 2400, h = 2400) {
  png(file, width = w, height = h, res = 300)
  grid::grid.newpage(); grid::grid.draw(p$gtable); dev.off()
}

# ---------------------------------------------------------------------
# 1. Genome sizes (used to restore identifiers truncated in Pathogenwatch)
#    - If results/genome_sizes.csv exists, it is used and no FASTA is needed.
#    - Otherwise the BV-BRC multi-FASTA in data/raw is split per genome,
#      sizes are computed, and genome_sizes.csv is written for reuse.
# ---------------------------------------------------------------------
sizes_fn <- file.path(res_dir, "genome_sizes.csv")
if (file.exists(sizes_fn)) {
  sizes <- read_csv(sizes_fn, col_types = cols(true_id = col_character(),
                                               fa_size = col_double()))
  message("Read genome sizes from ", sizes_fn, " (", nrow(sizes), " genomes)")
} else {
  if (length(list.files(gen_dir, pattern = "\\.fna$")) == 0) {
    fa <- list.files(raw_dir, pattern = "\\.(fna|fasta|fa)$", recursive = TRUE,
                     full.names = TRUE)[1]
    stopifnot(!is.na(fa))   # need FASTA in data/raw, or provide genome_sizes.csv
    con <- file(fa, "r"); out <- NULL; cur <- ""
    repeat {
      chunk <- readLines(con, n = 100000)
      if (length(chunk) == 0) break
      for (ln in chunk) {
        if (startsWith(ln, ">")) {
          gid <- strsplit(substring(ln, 2), "|", fixed = TRUE)[[1]][1]
          if (gid != cur) {
            if (!is.null(out)) close(out)
            out <- file(file.path(gen_dir, paste0(gid, ".fna")), "a"); cur <- gid
          }
        }
        writeLines(ln, out)
      }
    }
    if (!is.null(out)) close(out); close(con)
  }
  files <- list.files(gen_dir, pattern = "\\.fna$", full.names = TRUE)
  message("CHECK genomes split: ", length(files), " (expected 103)")
  genome_len <- function(f) { x <- readLines(f); sum(nchar(x[!startsWith(x, ">")])) }
  sizes <- tibble(true_id = sub("\\.fna$", "", basename(files)),
                  fa_size = map_dbl(files, genome_len))
  write_csv(sizes, sizes_fn)
}
stopifnot(!anyDuplicated(sizes$fa_size))

# ---------------------------------------------------------------------
# 2. Kleborate (Pathogenwatch) and identifier repair
# ---------------------------------------------------------------------
kl <- read_group("kleborate") |>
  rename(pw_id = `Genome ID`, bvbrc_id_trunc = `Genome Name`) |>
  select(-any_of(c("resistance_class_count", "resistance_gene_count", "clonal_complex"))) |>
  mutate(across(c(contig_count, N50, largest_contig, total_size,
                  virulence_score, resistance_score), as.numeric),
         across(where(is.character), ~ na_if(.x, "-")),
         species_short = str_remove(species, "Klebsiella "))

kl <- kl |>
  left_join(sizes, by = c("total_size" = "fa_size")) |>
  rename(bvbrc_id = true_id)
stopifnot(nrow(kl) == 103, !anyNA(kl$bvbrc_id))

# ---------------------------------------------------------------------
# 3. Metadata join
# ---------------------------------------------------------------------
meta <- read_chr(meta_fn)
dat <- kl |>
  left_join(meta, by = c("bvbrc_id" = "genome_id")) |>
  mutate(collection_year = as.numeric(collection_year))
message("CHECK rows: ", nrow(dat), "; missing year: ", sum(is.na(dat$collection_year)))

# ---------------------------------------------------------------------
# 4. Derived variables
# ---------------------------------------------------------------------
dat <- dat |>
  mutate(
    sp = case_when(str_detect(species_short, "^pneumoniae") ~ "K. pneumoniae",
                   str_detect(species_short, "^quasi")      ~ "K. quasipneumoniae",
                   TRUE                                      ~ "K. variicola"),
    carb = !is.na(Bla_Carb_acquired),
    esbl = !is.na(Bla_ESBL_acquired),
    hv   = virulence_score >= 3,
    bla_any = !is.na(Bla_acquired) | !is.na(Bla_ESBL_acquired) |
      !is.na(Bla_Carb_acquired) | !is.na(Bla_inhR_acquired) |
      !is.na(Bla_ESBL_inhR_acquired),
    iuc_pos = !is.na(Aerobactin),
    src = str_to_lower(isolation_source),
    host_grp = case_when(
      host_common_name == "Human"            ~ "Human",
      !is.na(host_common_name)               ~ "Animal",
      str_detect(src, "human")               ~ "Human",   # 1 genome, assigned from source text
      str_detect(src, "water|soil|sediment") ~ "Environment",
      TRUE                                   ~ "Not reported"),
    src_grp = case_when(
      is.na(src)                                  ~ "Not reported",
      str_detect(src, "urine")                    ~ "Urine",
      str_detect(src, "blood")                    ~ "Blood",
      str_detect(src, "pus|wound")                ~ "Pus/wound",
      str_detect(src, "sputum|tracheal")          ~ "Respiratory",
      str_detect(src, "rectal|stool|feces|rumen") ~ "Gut/rectal/faecal",
      str_detect(src, "milk")                     ~ "Milk",
      str_detect(src, "water|soil|sediment")      ~ "Environmental",
      TRUE                                        ~ "Other"),
    period = case_when(collection_year <= 2018 ~ "2016-2018",
                       collection_year <= 2021 ~ "2019-2021",
                       TRUE                    ~ "2022-2024"))

other_cols <- c("AGly_acquired","Flq_acquired","Phe_acquired","Rif_acquired",
                "Sul_acquired","Tet_acquired","Tmt_acquired","MLS_acquired",
                "Fcyn_acquired","Col_acquired","Tgc_acquired")
dat <- dat |>
  mutate(n_classes = rowSums(across(all_of(other_cols), ~ !is.na(.x))) + bla_any,
         mdr  = n_classes >= 3,          # genotypic MDR, all beta-lactamases = 1 class
         conv = mdr & iuc_pos)

# ---------------------------------------------------------------------
# 5. LIN codes / cgMLST summary
# ---------------------------------------------------------------------
lin2 <- read_group("lin") |>
  select(pw_id = `Genome ID`, lin_code = `LIN code`,
         sublineage = Sublineage, clonal_group = `Clonal Group`)
dat <- dat |> left_join(lin2, by = "pw_id")
message("CHECK genomes without LIN code: ", sum(is.na(dat$lin_code)), " (2 expected)")

# ---------------------------------------------------------------------
# 6. PlasmidFinder replicons (>=90% identity, >=60% coverage)
# ---------------------------------------------------------------------
pf <- read_group("plasmidfinder") |>
  mutate(across(c(`Percent Identity`, `Match Coverage`), as.numeric))
rep_long <- pf |>
  filter(`Percent Identity` >= 90, `Match Coverage` >= 60) |>
  distinct(pw_id = `Genome ID`, replicon = `Inc Match`)
message("CHECK genomes with >=1 replicon: ", n_distinct(rep_long$pw_id), " (expected 100)")

# ---------------------------------------------------------------------
# 7. Tables
# ---------------------------------------------------------------------
make_tab <- function(df, var, label) {
  df |> count(sp, level = {{ var }}) |>
    pivot_wider(names_from = sp, values_from = n, values_fill = 0) |>
    mutate(Total = rowSums(across(where(is.numeric))), variable = label, .before = 1)
}
table1 <- bind_rows(make_tab(dat, host_grp, "Host"),
                    make_tab(dat, src_grp,  "Isolation source"),
                    make_tab(dat, period,   "Collection period")) |>
  select(variable, level, starts_with("K."), Total)
write_csv(table1, file.path(res_dir, "table1_counts.csv"))

fmt <- function(x, n) sprintf("%d (%.1f%%)", sum(x), 100 * sum(x) / n)
summ <- function(d) d |> summarise(
  `Genomes (n)`                 = as.character(n()),
  `ESBL gene`                   = fmt(esbl, n()),
  `Carbapenemase gene`          = fmt(carb, n()),
  `ESBL + carbapenemase`        = fmt(esbl & carb, n()),
  `Genotypic MDR (>=3 classes)` = fmt(mdr, n()),
  `Yersiniabactin`              = fmt(!is.na(Yersiniabactin), n()),
  `Aerobactin`                  = fmt(iuc_pos, n()),
  `Virulence score >=3`         = fmt(hv, n()),
  `MDR + aerobactin`            = fmt(conv, n()))
table2 <- bind_rows(dat |> group_by(Group = sp) |> summ(),
                    dat |> mutate(Group = "All KpSC") |> group_by(Group) |> summ()) |>
  pivot_longer(-Group, names_to = "Characteristic") |>
  pivot_wider(names_from = Group, values_from = value)
write_csv(table2, file.path(res_dir, "table2_amr_virulence.csv"))

# Supplementary table S1: per-genome results
tableS1 <- dat |>
  select(bvbrc_id, assembly_accession, bioproject_accession, sp, ST, K_locus, O_locus,
         collection_year, isolation_source, host_common_name, virulence_score,
         resistance_score, Bla_ESBL_acquired, Bla_Carb_acquired, n_classes, mdr,
         contig_count, N50, total_size, lin_code)
write_csv(tableS1, file.path(res_dir, "tableS1_per_genome.csv"))

# ---------------------------------------------------------------------
# 8. Sensitivity analyses
# ---------------------------------------------------------------------
qc_bad <- dat |>
  filter(N50 < 50000 | (contig_count > 300 & N50 < 1e6) |
           total_size < 4.8e6 | total_size > 6.2e6) |> pull(bvbrc_id)
message("CHECK low-quality assemblies flagged: ", length(qc_bad), " (8 expected)")

sens <- function(d, label) d |> summarise(set = label, n = n(),
  mdr = round(100*mean(mdr),1), carb = round(100*mean(carb),1), esbl = round(100*mean(esbl),1))
sens_tab <- bind_rows(
  sens(dat, "All"),
  sens(filter(dat, bioproject_accession != "PRJNA659108"), "Excl. PRJNA659108"),
  sens(filter(dat, bioproject_accession == "PRJNA659108"), "PRJNA659108 only"),
  sens(filter(dat, !bvbrc_id %in% qc_bad), "Excl. low-quality assemblies"),
  sens(filter(dat, ST != "ST771"), "Excl. ST771 cluster"),
  sens(filter(dat, ST == "ST771"), "ST771 cluster only"))
print(sens_tab)
write_csv(sens_tab, file.path(res_dir, "sensitivity_analyses.csv"))

# ---------------------------------------------------------------------
# 9. Figures
# ---------------------------------------------------------------------
sp_cols <- c("K. pneumoniae" = "#1F78B4", "K. quasipneumoniae" = "#FF7F00",
             "K. variicola" = "#6A3D9A")

## Fig 1: sequence types
top_st <- dat |> count(ST) |> filter(n >= 2) |> pull(ST)
f1 <- dat |> filter(ST %in% top_st) |> mutate(ST = fct_reorder(ST, ST, length))
p1 <- ggplot(f1, aes(y = ST, fill = sp)) + geom_bar() +
  scale_fill_manual(values = sp_cols) +
  labs(x = "Number of genomes", y = "Sequence type (Pasteur MLST)", fill = "Species") +
  theme_minimal(base_size = 12)
ggsave(file.path(fig_dir, "fig1_ST_distribution.png"), p1, width = 7, height = 5, dpi = 300)

## Fig 2: acquired resistance by drug class
m2 <- dat |> transmute(
  pw_id, Aminoglycoside = !is.na(AGly_acquired), Fluoroquinolone = !is.na(Flq_acquired),
  Phenicol = !is.na(Phe_acquired), Rifampicin = !is.na(Rif_acquired),
  Sulfonamide = !is.na(Sul_acquired), Tetracycline = !is.na(Tet_acquired),
  Trimethoprim = !is.na(Tmt_acquired), Macrolide = !is.na(MLS_acquired),
  Fosfomycin = !is.na(Fcyn_acquired), Colistin = !is.na(Col_acquired),
  `Other beta-lactamase` = !is.na(Bla_acquired), ESBL = esbl, Carbapenemase = carb)
mm <- as.matrix(m2[, -1]) * 1; rownames(mm) <- m2$pw_id
ann2 <- data.frame(Species = factor(dat$sp, levels = names(sp_cols)), row.names = dat$pw_id)
p2 <- pheatmap(mm, color = c("white", "#B2182B"), legend = FALSE,
               annotation_row = ann2, annotation_colors = list(Species = sp_cols),
               show_rownames = FALSE, clustering_method = "ward.D2",
               fontsize_col = 10, silent = TRUE)
save_pheat(p2, file.path(fig_dir, "fig2_amr_classes.png"), 2200, 2400)

## Fig 3: plasmid replicons (present in >=5 genomes)
rep_top <- rep_long |> count(replicon) |> filter(n >= 5) |> pull(replicon)
mat <- rep_long |> filter(replicon %in% rep_top) |> mutate(v = 1) |>
  pivot_wider(names_from = replicon, values_from = v, values_fill = 0) |>
  right_join(select(dat, pw_id, sp, carb), by = "pw_id") |>
  mutate(across(all_of(rep_top), ~ replace_na(.x, 0)))
m3 <- as.matrix(mat[, rep_top]); rownames(m3) <- mat$pw_id
ann3 <- data.frame(
  Carbapenemase = factor(ifelse(mat$carb, "Yes", "No"), levels = c("No", "Yes")),
  Species = factor(mat$sp, levels = names(sp_cols)), row.names = mat$pw_id)
p3 <- pheatmap(m3, color = c("white", "#2c7fb8"), legend = FALSE,
               annotation_row = ann3,
               annotation_colors = list(Carbapenemase = c("No" = "#E31A1C", "Yes" = "#006400"),
                                        Species = sp_cols),
               show_rownames = FALSE, clustering_method = "ward.D2",
               fontsize_col = 9, silent = TRUE)
save_pheat(p3, file.path(fig_dir, "fig3_replicons.png"), 2400, 2400)

## Fig 4: virulence loci, K and O loci (fixed order, no clustering)
mv <- dat |> transmute(pw_id, Yersiniabactin = !is.na(Yersiniabactin),
                       Aerobactin = iuc_pos, Salmochelin = !is.na(Salmochelin),
                       RmpADC = !is.na(RmpADC), Colibactin = !is.na(Colibactin))
mv <- as.matrix(mv[, -1]) * 1; rownames(mv) <- dat$pw_id
top_k <- dat |> count(K_locus, sort = TRUE) |> slice_head(n = 6) |> pull(K_locus)
top_o <- dat |> count(O_locus, sort = TRUE) |> slice_head(n = 4) |> pull(O_locus)
ann4 <- data.frame(
  Species   = factor(dat$sp, levels = names(sp_cols)),
  `K locus` = factor(if_else(dat$K_locus %in% top_k, dat$K_locus, "Other")),
  `O locus` = factor(if_else(dat$O_locus %in% top_o, dat$O_locus, "Other")),
  MDR = factor(if_else(dat$mdr, "Yes", "No"), levels = c("No", "Yes")),
  row.names = dat$pw_id, check.names = FALSE)
ord <- order(dat$sp, -dat$virulence_score, dat$ST)
cols4 <- list(
  Species = sp_cols, MDR = c("No" = "#D9D9D9", "Yes" = "#252525"),
  `K locus` = setNames(c(brewer.pal(7, "Set2")[1:6], "#BDBDBD"), c(top_k, "Other")),
  `O locus` = setNames(c(brewer.pal(4, "Dark2"), "#BDBDBD"), c(top_o, "Other")))
p4 <- pheatmap(mv[ord, ], color = c("white", "#B2182B"), legend = FALSE,
               annotation_row = ann4[ord, ], annotation_colors = cols4,
               cluster_rows = FALSE, cluster_cols = FALSE,
               show_rownames = FALSE, fontsize_col = 10, silent = TRUE)
save_pheat(p4, file.path(fig_dir, "fig4_virulence.png"), 2400, 2400)

# ---------------------------------------------------------------------
# 10. Key numbers quoted in the manuscript (CHECK against the text)
# ---------------------------------------------------------------------
print(count(dat, sp))
print(dat |> summarise(across(c(mdr, carb, esbl, conv, iuc_pos), sum)))
print(dat |> filter(ST == "ST771") |>
        count(bioproject_accession, collection_year, isolation_source))
print(dat |> filter(iuc_pos) |> count(ST, K_locus))
print(n_distinct(dat$bioproject_accession))

saveRDS(dat, file.path(res_dir, "dat_final.rds"))
writeLines(capture.output(sessionInfo()), file.path(res_dir, "sessionInfo.txt"))
message("Done. Outputs in: ", res_dir, " and ", fig_dir)
