# Where the human H3K9me3 peaks lie: the fraction of the genome they cover, and the fractions of H3K9me3
# bases in exons, TEs, other repeats and coding genes (Results, human H3K9me3). Reads the outputs of
# te_type_enrichment_human.jl and enrichment_exons.jl; writes stats/h3k9me3_distribution_human.csv.
include("../prelude.jl")

# Load the h3k9me3 peak data
peak_data = load_human_k9_peaks()

# Load the exon coverage data (enrichment_exons.jl)
exon_coverage = CSV.read(data_path("human_h3k9me3_exon_enrichment.csv"), DataFrame)

# Load the repeat and coding gene coverage data (te_type_enrichment_human.jl)
repeat_coverage = CSV.read(data_path("h3k9me3_coverage_all.csv"), DataFrame)

# Average the peak data:
peak_data = average_peak_replicate_groups(peak_data)

total_h3k9me3_bases = 
mapreduce(
    chr -> count(i -> i > 0, chr.signal),
    +,
    peak_data.samples[1].chroms
)

# Calculate the total number of bases in numbered chromosomes:
chrom_len_df = CSV.read(HUMAN_CHROM_LENGTHS, DataFrame, header=false)
filter!(row -> string(row[1]) in HUMAN_MAIN_CHROMS, chrom_len_df)
total_chrom_bases = sum(chrom_len_df[!,2])

# Fraction of bases covered by h3k9me3 in at least one sample:
fraction_h3k9me3 = total_h3k9me3_bases / total_chrom_bases

# Fraction of H3K9me3 peaks present in at least one sample that cover an exon:
exon_coverage_n = mapreduce(
    pair -> round(pair[1] * pair[2]),
    +,
    zip(exon_coverage.Length, exon_coverage.OverlapPerc)
)

fraction_exon_coverage = exon_coverage_n / total_h3k9me3_bases

# Fraction of H3K9me3 peaks present in at least one sample that cover a TE:
TE_types = ["LINE", "SINE", "DNA", "Retroposon", "LTR", "RC"]
te_coverage = filter(row -> row.Type in TE_types, repeat_coverage)
te_coverage_n = mapreduce(
    pair -> round(pair[1] * pair[2]),
    +,
    zip(te_coverage.TotalBases, te_coverage.Coverage)
)

fraction_te_coverage = te_coverage_n / total_h3k9me3_bases

# Fraction of H3K9me3 peaks present in at least one sample that cover a non-TE repeat:
non_te_coverage = filter(row -> row.Type ∉ [TE_types..., "CDS", "Unknown"], repeat_coverage)

non_te_coverage_n = mapreduce(
    pair -> round(pair[1] * pair[2]),
    +,
    zip(non_te_coverage.TotalBases, non_te_coverage.Coverage)
)

fraction_non_te_coverage = non_te_coverage_n / total_h3k9me3_bases

# Fraction of H3K9me3 peaks present in at least one sample that cover a CDS:
cds_coverage_n = only(repeat_coverage.Coverage[repeat_coverage.Type .== "CDS"]) * only(repeat_coverage.TotalBases[repeat_coverage.Type .== "CDS"])
fraction_cds_coverage = cds_coverage_n / total_h3k9me3_bases

# Fraction of genic peaks covering exons:
genic_exon_coverage = exon_coverage_n / only(repeat_coverage.TotalBases[repeat_coverage.Type .== "CDS"])

# Fraction of exon bases covered by H3K9me3 in at least one sample
fraction_exon_bases = sum(exon_coverage.OverlapPerc .* exon_coverage.Length) / sum(exon_coverage.Length)

write_stats("h3k9me3_distribution_human", DataFrame(
    Statistic = ["Genome bases (main chromosomes)", "H3K9me3 bases (any sample)", "Fraction of the genome with H3K9me3",
                 "Fraction of H3K9me3 bases in exons", "Fraction of H3K9me3 bases in TEs",
                 "Fraction of H3K9me3 bases in other repeats", "Fraction of H3K9me3 bases in coding genes",
                 "Fraction of genic H3K9me3 bases in exons", "Fraction of exon bases with H3K9me3"],
    Value = [total_chrom_bases, total_h3k9me3_bases, fraction_h3k9me3, fraction_exon_coverage, fraction_te_coverage,
             fraction_non_te_coverage, fraction_cds_coverage, genic_exon_coverage, fraction_exon_bases]))
