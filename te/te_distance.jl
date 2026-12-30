# Distance from each D. discoideum coding gene (TE genes and blacklisted genes excluded) to the nearest TE,
# predicted or annotated (te_distance.csv), and the gene and TE BED files for te_windows.sh.
include("../prelude.jl")

using .RepeatUtils

# Load genome data
ref_genome = load_dicty_genome()

# Get CDS genes not in blacklist and not in TE list:
cds_ids = read_ids(DICTY_CDS_IDS)
te_ids = read_ids(DICTY_TE_IDS)
blacklist_ids = read_ids(DICTY_CDS_BLACKLIST)[2:end]  # first line is the header

cds_genes = [gene for gene in ref_genome.genes[2] if gene.id in cds_ids && gene.id ∉ te_ids && gene.id ∉ blacklist_ids]

# Load the predicted TE coordinates:
pred_te_df = CSV.read(DICTY_PREDICTED_TES, DataFrame)

# Add the predicted TEs to the reference genome object:
convert_to_repeats!(ref_genome, pred_te_df, allow_missing_scaffolds=true)

# Load the TE overlap data:
te_overlap = CSV.read(data_path("te_overlap_perc_dicty.csv"), DataFrame)  # blacklists/te_mapping_predicted.jl
@assert (te_overlap.GeneID |> unique |> length) == (te_overlap |> nrow) "Non-unique GeneIDs in overlap df!"

# Convert TE genes to 'repeats' in the reference genome object:
te_genes_list = [gene for gene in ref_genome.genes[2] if gene.id in te_ids]
move_to_repeats!(ref_genome, te_genes_list)
te_genes_list = nothing
GC.gc()

# Write combined TE coordinates to BED file:
te_bed_file = joinpath(TE_DENSITY_DIR, "te_coordinates.bed")
open(te_bed_file, "w") do file
    for (scaffold_name, scaffold) in ref_genome.scaffolds
        for repeat in scaffold.repeats
            println(file, "$(scaffold_name)\t$(repeat.repeat_start)\t$(repeat.repeat_end)\t$(repeat.type)")
        end
    end
end

# Write non-TE CDS gene coordinates to BED file:
cds_bed_file = joinpath(TE_DENSITY_DIR, "cds_coordinates.bed")
open(cds_bed_file, "w") do file
    for gene in cds_genes
        println(file, "$(gene.scaffold.name)\t$(gene.gene_start)\t$(gene.gene_end)\t$(gene.id)\t0\t$(gene.strand)")
    end
end

# Calculate the distance to the nearest TE for each CDS gene. If no TE is found on the same scaffold, 
# the distance is set to Inf.
te_dist_df = DataFrame(GeneID = [gene.id for gene in cds_genes],
    Scaffold = [gene.scaffold.name for gene in cds_genes],
    Distance = Vector{Union{Missing, Float64}}(zeros(Missing, length(cds_genes))),
    TE_start = Vector{Union{Missing, Float64}}(zeros(Missing, length(cds_genes))),
    TE_end = Vector{Union{Missing, Float64}}(zeros(Missing, length(cds_genes))))

for (i, gene) in enumerate(cds_genes)

    target_scaffold = gene.scaffold
    te_dist_df[i, :GeneID] = gene.id
    te_dist_df[i, :Scaffold] = target_scaffold.name
    distance = Inf
    te_start = Inf
    te_end = Inf

    # The nearest TE (an overlapping one, if any): its distance and coordinates
    for repeat_elem in target_scaffold.repeats
        if GenomeTypes.hasoverlap(repeat_elem.repeat_start, gene.gene_start, repeat_elem.repeat_end, gene.gene_end)
            distance = 0
            te_start, te_end = repeat_elem.repeat_start, repeat_elem.repeat_end
            break
        end
        repeat_dist = min(abs(repeat_elem.repeat_start - gene.gene_end), abs(gene.gene_start - repeat_elem.repeat_end))
        if repeat_dist < distance
            distance = repeat_dist
            te_start, te_end = repeat_elem.repeat_start, repeat_elem.repeat_end
        end
    end

    te_dist_df[i, :Distance] = distance
    te_dist_df[i, :TE_start] = te_start
    te_dist_df[i, :TE_end] = te_end
end

leftjoin!(te_dist_df, te_overlap, on=:GeneID)

CSV.write(DICTY_TE_DISTANCE, te_dist_df)