# Exploratory: the human H3K9me3 peaks averaged over all samples, as a BED file for karyoplot_human.R.
include("../prelude.jl")

using .MiscUtils

peak_data_avg = average_peak_replicate_groups(load_human_k9_peaks())
bed_df = sample_to_bed_df(peak_data_avg.samples[1])
CSV.write(data_path("human_h3k9me3_avg.bed"), bed_df, delim='\t', header=false)
