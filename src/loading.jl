# Loading reference genomes, peak data and gene lists (included by prelude.jl).

"""Lines of a plain-text ID list."""
read_ids(file) = readlines(file)

load_dicty_genome() = loadgenome(DICTY_GFF, DICTY_CHROM_LENGTHS)
load_human_genome() = loadgenome(HUMAN_GFF, HUMAN_CHROM_LENGTHS)

const DICTY_STAGES = ("All", "V", "M", "F")

"""
    dicty_peak_files(stage = "All")

The D. discoideum peak files, ChIP-seq before ATAC-seq, each in file-name order (fruiting body, mound,
vegetative; H3K27ac, H3K4me3, H3K9me3 within a stage). "All" is the vegetative, mound and fruiting-body
ChIP-seq samples and the streaming, mound and fruiting-body ATAC-seq samples (12 files; streaming ChIP-seq is
left out). A single stage is that stage's files only; there is no vegetative ATAC-seq sample.
"""
function dicty_peak_files(stage = "All")
    stage in DICTY_STAGES || error("Invalid stage \"$stage\"; use one of $(join(DICTY_STAGES, ", "))")
    files = [filter(fn -> !contains(basename(fn), r"_S[AB]_"), readdir(DICTY_CHIP_DIR, join=true));
             readdir(DICTY_ATAC_DIR, join=true)]
    filter!(endswith(".narrowPeak"), files)
    stage == "All" || filter!(fn -> contains(basename(fn), Regex("_$(stage)[AB]?_")), files)
    return files
end

load_dicty_peaks(stage = "All") = binpeaks(dicty_peak_files(stage), DICTY_CHROM_LENGTHS)

const MARKS = ["H3K27ac", "H3K4me3", "H3K9me3", "ATAC"]

"""
    mark_sample_inds(stage = "All")

The sample indices of each mark (in `MARKS` order) in `load_dicty_peaks(stage)`. The vegetative stage has
no ATAC-seq sample, so it has three marks.
"""
function mark_sample_inds(stage = "All")
    stage == "All" && return [[1, 4, 7], [2, 5, 8], [3, 6, 9], [10, 11, 12]]
    stage == "V" && return [[1], [2], [3]]
    stage in ("M", "F") && return [[1], [2], [3], [4]]
    error("Invalid stage \"$stage\"; use one of $(join(DICTY_STAGES, ", "))")
end

"""
    load_dicty_expression(stage = "All"; file = DICTY_EXPR)

Expression of each D. discoideum gene as log2(TPM + 0.5): the stage's TPM, or for "All" the mean TPM over the
vegetative, mound and fruiting-body samples (the stages with ChIP-seq data). Returns `GeneID` and `Avg`.
"""
function load_dicty_expression(stage = "All"; file = DICTY_EXPR)
    stage in DICTY_STAGES || error("Invalid stage \"$stage\"; use one of $(join(DICTY_STAGES, ", "))")
    expr = rename!(CSV.read(file, DataFrame), ["GeneID", "V", "S", "M", "F"])
    stages = stage == "All" ? ["V", "M", "F"] : [stage]
    return DataFrame(GeneID = expr.GeneID, Avg = log2.(mean.(eachrow(expr[:, stages])) .+ 0.5))
end

"""The human H3K9me3 peak files (EN-TEx tissues, ENCODE): every .bed.gz under an h3k9me3 folder."""
function human_k9_peak_files()
    files = String[]
    for (root, _, names) in walkdir(HUMAN_ENCODE_DIR)
        basename(root) == "h3k9me3" || continue
        append!(files, [joinpath(root, name) for name in names if endswith(name, ".bed.gz")])
    end
    return files
end

"""
    load_human_k9_peaks(; reload = false)

The human H3K9me3 peaks, from the cache in `HUMAN_K9_CACHE` unless `reload` is set or there is no cache, in
which case they are read from the peak files and the cache is rewritten.
"""
function load_human_k9_peaks(; reload = false)
    (reload || !isfile(HUMAN_K9_CACHE)) || return deserialize(HUMAN_K9_CACHE)
    peak_data = binpeaks(human_k9_peak_files(), HUMAN_CHROM_LENGTHS)
    serialize(HUMAN_K9_CACHE, peak_data)
    return peak_data
end

"""Whether `gene` has a peak anywhere in `range` in any of the samples `inds`."""
has_signal(gene, inds; range = GENE_WINDOW) = any(ind -> sum(getsiginrange(gene, range, ind)) > 0, inds)

"""
    load_ohnolog_pairs()

The human 2R ohnolog pairs (`HUMAN_OHNOLOGS`): a `Set` of ID pairs, each sorted, and a `Set` of the genes in
them. Every listed pair is kept, whatever its duplication time (nearly all are Vertebrata).
"""
function load_ohnolog_pairs()
    ohnologs = CSV.read(HUMAN_OHNOLOGS, DataFrame; delim = '\t')
    pairs = Set(Tuple(sort([String(a), String(b)])) for (a, b) in zip(ohnologs.Ohno1, ohnologs.Ohno2))
    genes = Set(String.(vcat(ohnologs.Ohno1, ohnologs.Ohno2)))
    return pairs, genes
end

const OHNOLOG_CLASSES = ["Ohnolog pair", "SSD of ohnolog", "No ohnolog"]

"""
    ohnolog_class(gid, pid, ohno_pairs, ohno_genes)

"Ohnolog pair" if the two genes are a 2R ohnolog pair, "SSD of ohnolog" if either is an ohnolog but they are
not ohnologs of each other (a later small-scale duplication of an ohnolog gene), otherwise "No ohnolog".
"""
function ohnolog_class(gid, pid, ohno_pairs, ohno_genes)
    Tuple(sort([String(gid), String(pid)])) in ohno_pairs && return "Ohnolog pair"
    (gid in ohno_genes || pid in ohno_genes) && return "SSD of ohnolog"
    return "No ohnolog"
end
