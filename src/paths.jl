# Input and output locations (included by prelude.jl).
#
# Paths are relative to the repository root, which prelude.jl makes the working directory, so a script in a
# subdirectory finds them wherever it is run from. Data live in ../../dicty_data (see README, "Data").

const DATA_DIR = "../../dicty_data"
data_path(parts...) = joinpath(DATA_DIR, parts...)

# Outputs
const SER_DIR = mkpath(data_path("julia_serialized"))   # cached peak data and serialized plot traces
const FILTERED_DIR = data_path("filtered")               # filtered gene, pair and expression tables
const STATS_DIR = mkpath(data_path("stats"))              # every reported statistic, as CSV
const FIG_DIR = mkpath(data_path("figures"))              # manuscript figures (PDF)
const HTML_DIR = mkpath(data_path("saved_figures"))       # exploratory HTML plots
const TE_DENSITY_DIR = data_path("te_density")           # BED files for the TE density and overlap steps

# D. discoideum (Ensembl Protists 52)
const DICTY_REF_DIR = data_path("AX4/genome_ver_2_7/ensembl_52")
const DICTY_GFF = joinpath(DICTY_REF_DIR, "Dictyostelium_discoideum.dicty_2.7.52.gff3")
const DICTY_CHROM_LENGTHS = joinpath(DICTY_REF_DIR, "chromosome_lengths_ensembl.txt")
const DICTY_CDS_IDS = joinpath(DICTY_REF_DIR, "cds_ids.txt")
const DICTY_BIOMART_PARALOGS = data_path("AX4/genome_ver_2_7/biomart/genes_v52/d_disc_paralogs_biomart_ensembl_protist_ver_52.txt")
const DICTY_CHIP_DIR = data_path("wang_et_al/processed/run_1_ensembl52")  # H3K27ac, H3K4me3, H3K9me3
const DICTY_ATAC_DIR = data_path("wang_et_al/processed/run_2_ensembl52")
const DICTY_RAW_EXPR = data_path("wang_et_al/RNA/kallisto_output_ensembl52/normalized_tpm_gene_names.tsv")
const DICTY_EXPR = joinpath(FILTERED_DIR, "expr_data_filt_kallisto_ensembl52_single.tsv")
const DICTY_EXPR_WITH_TES = joinpath(FILTERED_DIR, "expr_data_filt_kallisto_ensembl52_single_with_TEs.tsv")
const DICTY_EXPR_ADJ = joinpath(FILTERED_DIR, "expr_data_filt_adj.tsv")
const DICTY_PAIRS = joinpath(FILTERED_DIR, "paralog_filt.tsv")
const DICTY_SINGLETONS = joinpath(FILTERED_DIR, "singleton_filt.tsv")
const FINAL_GENE_LIST = joinpath(FILTERED_DIR, "final_gene_list.txt")  # written by enrichment_vs_expression.jl
const DICTY_PREDICTED_TES = data_path("rm_genomes/ensembl_52/full/results_v3/onecodetofindthemall",
                                      "Dictyostelium_discoideum.dicty_2.7.dna.toplevel_aggregated_compat.csv")
const DICTY_TE_IDS = "blacklists/ensembl_te_ids_with_predicted.tsv"  # annotated and predicted TE genes
const DICTY_CDS_BLACKLIST = "blacklists/cds_blacklist_full.tsv"
const DICTY_TE_DISTANCE = data_path("te_distance.csv")
const DICTY_TE_DENSITY = joinpath(TE_DENSITY_DIR, "te_density.csv")

# Human (Ensembl 99, GRCh38)
const HUMAN_DIR = data_path("mammals/primates/h_sapiens")
const HUMAN_REF_DIR = joinpath(HUMAN_DIR, "Ensembl_99")
const HUMAN_GFF = joinpath(HUMAN_REF_DIR, "Homo_sapiens.GRCh38.99.gff3")
const HUMAN_CHROM_LENGTHS = joinpath(HUMAN_REF_DIR, "chromosome_lengths.txt")
const HUMAN_CDS_IDS = joinpath(HUMAN_REF_DIR, "CDS_IDs.txt")
const HUMAN_NMD_IDS = joinpath(HUMAN_REF_DIR, "nmd_candidate_ids.txt")
const HUMAN_CDS_FASTA = joinpath(HUMAN_REF_DIR, "Homo_sapiens.GRCh38.cds.all.fa.gz")
const HUMAN_TRANSCRIPTS_BED = joinpath(HUMAN_REF_DIR, "Homo_sapiens.GRCh38.99_transcripts.bed")
const HUMAN_BIOMART_PARALOGS = joinpath(HUMAN_REF_DIR, "paralog_info_GRCh38_ensembl_99.txt")
const HUMAN_ENCODE_DIR = joinpath(HUMAN_DIR, "ENCODE_histone_mods")
const HUMAN_RMSK = joinpath(HUMAN_DIR, "GRCh38_UCSC_rmsk.tsv.gz")  # UCSC RepeatMasker table
const HUMAN_PAIRS = joinpath(FILTERED_DIR, "human_paralog_info_filt.csv")
const HUMAN_SINGLETONS = joinpath(FILTERED_DIR, "human_singletons_filt.csv")
const HUMAN_MAIN_CHROMS = [string.(1:22); "X"; "Y"]
const HUMAN_MAIN_CHROM_CDS_IDS = data_path("cds_ids_num_chroms.txt")  # written by te_distance_human.jl
const HUMAN_TE_DISTANCE = data_path("te_distance_human_TE.csv")
const HUMAN_TE_DENSITY = joinpath(TE_DENSITY_DIR, "te_density_human.csv")
const HUMAN_DOSAGE = data_path("lift_over_data_filtered.csv")  # grch37_lift_over.R
const HUMAN_K9_CACHE = joinpath(SER_DIR, "human_h3k9me3_exper.jls")
# 2R ohnolog pairs, OHNOLOGS v2 (Singh & Isambert 2020), human, intermediate confidence; Ensembl gene IDs
const HUMAN_OHNOLOGS = joinpath(HUMAN_DIR, "ohnologs", "hsapiens.Pairs.Intermediate.2R.txt")
