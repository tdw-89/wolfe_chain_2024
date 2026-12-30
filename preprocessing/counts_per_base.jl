include("../prelude.jl")

using Serialization

# Input bam directory
bam_dir = get(ENV, "INPUT_BAM_DIR", data_path("wang_et_al/bams/"))  # de-duplicated input-DNA BAMs

# Output directory
serial_dir = SER_DIR

# Read in the bam file paths
input_bam_files = filter(fn -> contains(lowercase(fn), "input") && endswith(fn, ".bam"),readdir(bam_dir, join=true))

input_count_experiment = getallcountvectors(input_bam_files)
input_count_experiment = average_bam_replicate_groups(input_count_experiment)
GC.gc()

serialize(joinpath(serial_dir, "input_count_experiment.jls"), input_count_experiment)
