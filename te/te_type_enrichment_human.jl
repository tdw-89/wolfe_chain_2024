# Human H3K9me3 coverage of each RepeatMasker family and class, and of coding genes: the fraction of bases
# covered by a peak in at least one sample, and the fraction of elements overlapping one
# (h3k9me3_coverage_all.csv, h3k9me3_coverage_type.csv). Reads the peak cache written by
# enrichment_vs_te_dist_human.jl.
include("../prelude.jl")

using FastaIO

# Load the peak data and average it over all samples
peak_data = average_peak_replicate_groups(load_human_k9_peaks())

# Are there any peaks on non-numbered chromosomes? A: No
main_chroms = HUMAN_MAIN_CHROMS
peak_data.samples[1].chroms = filter(chr -> chr.name in main_chroms, peak_data.samples[1].chroms)
sample_chrom_names = [chr.name for chr in peak_data.samples[1].chroms]

# Load the repeat df
te_df = CSV.read(HUMAN_RMSK, DataFrame)

# Filter out low-confidence classes
all_classes = filter(class -> !contains(class, "?"), unique(te_df.repClass))
filter!(row -> row.repClass in all_classes, te_df)

# Select and rename
select!(te_df, [6, 7, 8, 12, 13])
rename!(te_df, [:Chromosome, :Start, :End, :Type, :Family])
te_df.Start = te_df.Start .+ 1 # Convert to 1-based indexing
te_df.Chromosome = map(chr -> String(split(chr, "chr")[2]), te_df.Chromosome)

# Filter to only include the main chromosomes
filter!(row -> row.Chromosome in main_chroms, te_df)

# Calculate the % of each TE family overlapping an h3k9me3 peak
class_family_pairs = unique(zip(te_df.Type, te_df.Family))
coverage_df_family = DataFrame(
                        "Type" => [pair[1] for pair in class_family_pairs],
                        "Family" => [pair[2] for pair in class_family_pairs],
                        "Coverage" => zeros(length(class_family_pairs)),
                        "Overlap" => zeros(length(class_family_pairs)),
                        # "TotalBases" => zeros(Int, length(all_classes)),
                        "TotalN" => zeros(Int, length(class_family_pairs)),
                        "TotalBases" => zeros(Int, length(class_family_pairs))
)

Threads.@threads for i in eachindex(class_family_pairs)
    family = class_family_pairs[i][2]
    family_inds = findall(te_df.Family .== family)
    family_df = te_df[family_inds, :]
    total_n = nrow(family_df)
    coverage_df_family.TotalN[i] = total_n
    overlap_count = 0
    total_signal_sum = 0
    total_bases = sum(family_df.End .- family_df.Start .+ 1)
    coverage_df_family.TotalBases[i] = total_bases

    for (ind, (te_chrom, te_start, te_end, te_type)) in enumerate(zip(family_df.Chromosome, family_df.Start, family_df.End, family_df.Type))
        has_k9me3 = false
        chrom_ind = findfirst(sample_chrom_names .== te_chrom)
        chrom = peak_data.samples[1].chroms[chrom_ind]

        if te_end > length(chrom.signal) # Truncate the TE if it extends past the Y chromosome end
            signal_sum = sum(view(chrom.signal, te_start:length(chrom.signal)))
            has_k9me3 = signal_sum > 0
            overlap_count += has_k9me3
            total_signal_sum += signal_sum
            
        else
            signal_sum = sum(view(chrom.signal, te_start:te_end))
            has_k9me3 = signal_sum > 0
            overlap_count += has_k9me3
            total_signal_sum += signal_sum

        end
    end
    
    overlap_avg = overlap_count / total_n
    coverage_df_family.Overlap[i] = overlap_avg
    coverage_df_family.Coverage[i] = total_signal_sum / total_bases

end

sort!(coverage_df_family, :Coverage, rev=true)

# Caclulate overlap proportion for coding genes:

# Load the reference
human_ref = load_human_genome()

# Get the CDS IDs
cds_ids = String[]
FastaReader(HUMAN_CDS_FASTA) do fr
    for (name, seq) in fr
        if occursin("gene_biotype:protein_coding", name) # Excludes T-cell receptor genes, Imunnoglobin genes, and 'processed_pseudogenes'
            push!(cds_ids, match(r"gene:[A-Za-z0-9]+", name).match[6:end])
        
        end
    end
end

# Collect the CDS genes from the reference object
cds_genes = collect(skipmissing(get(human_ref, unique(cds_ids))))
cds_genes = filter(gene -> gene.scaffold.name ∈ main_chroms, cds_genes)

# Calculate the % of all coding sequences covered by h3k9me3 peaks
push!(coverage_df_family, ["CDS", "CDS", 0.0, 0.0, 0, 0])
overlap_count = 0
total_signal_sum = 0
total_bases = sum([gene.gene_end - gene.gene_start + 1 for gene in cds_genes])
coverage_df_family.TotalBases[end] = total_bases
coverage_df_family.TotalN[end] = length(cds_genes)

for gene in cds_genes
    gene_start = gene.gene_start
    gene_end = gene.gene_end
    gene_chrom = gene.scaffold.name
    chrom_ind = findfirst(sample_chrom_names .== gene_chrom)
    chrom = peak_data.samples[1].chroms[chrom_ind]
    
    if gene_end > length(chrom.signal) # Truncate the TE if it extends past the Y chromosome end
        signal_sum = sum(view(chrom.signal, gene_start:length(chrom.signal)))
        
    else
        signal_sum = sum(view(chrom.signal, gene_start:gene_end))
        
    end

    global overlap_count += signal_sum > 0
    global total_signal_sum += signal_sum

end

coverage_df_family.Coverage[end] = total_signal_sum / coverage_df_family.TotalBases[end]
coverage_df_family.Overlap[end] = overlap_count / coverage_df_family.TotalN[end]
# sort!(coverage_df_family, :Coverage, rev=true)
CSV.write(data_path("h3k9me3_coverage_all.csv"), coverage_df_family)

coverage_gdf_family = groupby(coverage_df_family, :Type)
coverage_df_type = DataFrames.combine(coverage_gdf_family, [:Coverage, :Overlap, :TotalN, :TotalBases] => ((c, o, n, b) -> (Coverage=mean(c, Weights(n)), Overlap=mean(o, Weights(b)), TotalN=sum(n), TotalBases=sum(b)) ) => AsTable)
sort!(coverage_df_type, :Coverage, rev=true)
CSV.write(data_path("h3k9me3_coverage_type.csv"), coverage_df_type)