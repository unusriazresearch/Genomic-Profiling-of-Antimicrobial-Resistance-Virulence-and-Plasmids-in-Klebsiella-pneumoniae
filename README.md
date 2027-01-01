# Genomic-Profiling-of-Antimicrobial-Resistance-Virulence-and-Plasmids-in-Klebsiella-pneumoniae
Genomic characterisation of antimicrobial resistance, virulence and plasmid content in Klebsiella pneumoniae species complex isolates from Bangladesh
# KpSC Bangladesh genomic survey

Code and derived data for: "Genomic characterisation of antimicrobial resistance,
virulence and plasmid content in Klebsiella pneumoniae species complex isolates
from Bangladesh" [DOI:10.5281/zenodo.25859108].

## Data
103 public genomes from BV-BRC; IDs, assembly accessions and per-genome results
are in `results/tableS1_per_genome.csv`. Genomes were analysed in Pathogenwatch
(Kleborate v3.2.4, Kaptive, PlasmidFinder, LIN codes) in December 2026; the
downloaded result files are in `results/`.

## Run
1. Install R 4.6 and the packages tidyverse, pheatmap, RColorBrewer.
2. Set the project folder: change `proj` at the top of `scripts/analysis.R`
   (or set the environment variable KPSC_PROJ).
3. Run: `source("scripts/analysis.R")`

`results/genome_sizes.csv` lets the script run without the FASTA files. To rebuild
it, download the 103 genomes from BV-BRC (contig FASTA) into `data/raw` and delete
`genome_sizes.csv`.

## Licence
Code: MIT. Derived tables: CC BY 4.0.
