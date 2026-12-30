# BED files of the union of the vegetative, mound and fruiting-body H3K9me3 peaks (for te_windows.sh and
# h3k9me3_te_dist.py) and of the non-TE D. discoideum genes.
include("../prelude.jl")

peak_data = binpeaks(filter(fn -> contains(basename(fn), "K9me3"), dicty_peak_files()), DICTY_CHROM_LENGTHS)

for i in 1:length(peak_data.samples[1].chroms)
    sig1 = peak_data.samples[1].chroms[i].signal
    sig2 = peak_data.samples[2].chroms[i].signal
    sig3 = peak_data.samples[3].chroms[i].signal
    sig_union = sig1 .| sig2 .| sig3
    peak_data.samples[1].chroms[i].signal = sig_union
end
sig_union = deepcopy(peak_data.samples[1])
peak_data = nothing

# Load genome data
ref_genome = load_dicty_genome()
te_ids = read_ids(DICTY_TE_IDS)

peak_bed = DataFrame(:chrom=>String[], :start=>Int[], :end=>Int[])
for chrom in sig_union.chroms
    chrom_name = chrom.name
    signal = chrom.signal
    in_peak = false
    peak_start = 0
    for pos in 1:length(signal)
        if signal[pos] && !in_peak
            in_peak = true
            peak_start = pos
        elseif !signal[pos] && in_peak
            in_peak = false
            push!(peak_bed, (chrom_name, peak_start, pos - 1))
        end
    end
    # Handle case where we end in a peak
    if in_peak
        push!(peak_bed, (chrom_name, peak_start, length(signal)))
    end
end
# 3-column BED of the V/M/F H3K9me3 union (was written to the directory path). The existing
# te_density/h3k9me3_union.narrowPeak has this format; h3k9me3_te_dist.py reads its sorted/merged copy.
CSV.write(joinpath(TE_DENSITY_DIR, "h3k9me3_union.narrowPeak"), peak_bed, delim='\t', header=false)

# Create bed file for non-TE coding genes
gene_bed = DataFrame(:chrom=>String[], :start=>Int[], :end=>Int[])
for (chrom_name, chrom) in ref_genome.scaffolds
    for gene in chrom.genes
        if gene.id ∈ te_ids
            continue
        end
        gene_start = gene.gene_start
        gene_end = gene.gene_end
        push!(gene_bed, (chrom_name, gene_start, gene_end))
    end
end
CSV.write(data_path("non_te_coding_genes.bed"), gene_bed, delim='\t', header=false)
