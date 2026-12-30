include("../prelude.jl")

# Gene counts for Table 1. "Reference" counts are protein-coding genes in the Ensembl reference used in the
# analysis (D. discoideum: Ensembl Protists 52; human: Ensembl 99, excluding NMD candidates as in
# human_paralog_filt.jl), split by whether BioMart lists any paralog for the gene. "Analysed" counts are the
# singletons and paralog-pair members that enter the analyses (every pair; pairs are ranked by duplicate
# age, src/duplicate_age.jl, so no dS cutoff applies).

nonmissing_unique(v) = unique(collect(skipmissing(v)))

# D. discoideum
dicty_coding = Set(read_ids(DICTY_CDS_IDS))
dicty_biomart = CSV.read(DICTY_BIOMART_PARALOGS, DataFrame, delim='\t')
dicty_with_paralog = Set(dicty_biomart[.!ismissing.(dicty_biomart[!, 15]), 1]) ∩ dicty_coding
dicty_pairs = CSV.read(DICTY_PAIRS, DataFrame)
dicty_singletons = CSV.read(DICTY_SINGLETONS, DataFrame).GeneID
dicty_te_dist = CSV.read(DICTY_TE_DISTANCE, DataFrame)

# Human
human_nmd = Set(read_ids(HUMAN_NMD_IDS))
human_coding = setdiff(Set(read_ids(HUMAN_CDS_IDS)), human_nmd)
human_biomart = CSV.read(HUMAN_BIOMART_PARALOGS, DataFrame)
human_with_paralog = Set(human_biomart[.!ismissing.(human_biomart[!, 11]), 1]) ∩ human_coding
human_pairs = CSV.read(HUMAN_PAIRS, DataFrame)
human_singletons = CSV.read(HUMAN_SINGLETONS, DataFrame).GeneID
human_te_dist = CSV.read(HUMAN_TE_DISTANCE, DataFrame)

counts = DataFrame(Species = String[], Category = String[], Reference = Int[], Analysed = Int[])
for (species, coding, with_paralog, pairs, singletons) in [
        ("D. discoideum", dicty_coding, dicty_with_paralog, dicty_pairs, dicty_singletons),
        ("H. sapiens", human_coding, human_with_paralog, human_pairs, human_singletons)]
    n_paralog_genes = length(nonmissing_unique(vcat(pairs.GeneID, pairs.ParalogID)))
    n_singletons = length(unique(singletons))
    push!(counts, (species, "Singletons", length(coding) - length(with_paralog), n_singletons))
    push!(counts, (species, "Paralogs", length(with_paralog), n_paralog_genes))
    push!(counts, (species, "Total", length(coding), n_singletons + n_paralog_genes))
end
write_stats("gene_counts", counts)

# Genes overlapping a TE, among the coding genes in the TE distance analysis (D. discoideum: non-TE,
# non-blacklisted coding genes; human: coding genes on the main chromosomes)
te_overlap = DataFrame(
    Species = ["D. discoideum", "H. sapiens"],
    GenesOverlappingTE = [count(isequal(0), skipmissing(df.Distance)) for df in (dicty_te_dist, human_te_dist)],
    GenesTested = [nrow(dicty_te_dist), nrow(human_te_dist)])
te_overlap.Percent = te_overlap.GenesOverlappingTE ./ te_overlap.GenesTested .* 100
write_stats("genes_overlapping_te", te_overlap)
