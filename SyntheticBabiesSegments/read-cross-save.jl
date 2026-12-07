using DataFrames, Arrow
using Statistics
using Serialization
using SQLite
using FASTX
using ParseHelper # this module can be found in the repo https://github.com/ArndtLab/IBSpector-human-data-preprocess

# Usage: julia --project read-cross-save.jl [--recompute]
#   Always writes the sample list (panel_samples.txt).
#   panel.arrow is recomputed and overwritten only with --recompute.
recompute = "--recompute" in ARGS

datadir = "/project/HetDisterPublication/human"
@assert isdir(datadir)
outdir = "/project/minus3-simulation-data/SyntheticBabies"

function get_baby_ils(sample1::AbstractString, gt1::Int, sample2::AbstractString, gt2::Int;
    db, masks::Vector{<: AbstractMask})

    interval_lengths(db, sample1, gt1, sample2, gt2; masks = masks)
end

panel = DataFrame(Arrow.Table(joinpath(datadir, "hetDister_human_panel_Pass.arrow")); copycols=false);
indpool = []
samples_by_pop = []
PEL = [
    "HG01983",
    "HG02425",
    "HG02348",
    "HG02285",
    "HG02266",
    "HG02262"
]
MXL = [
    "NA19682",
    "NA19734",
    "NA19735",
    "NA19740",
    "NA19752",
    "NA19758"
]
# pick first 6
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        if df_.pop[1] == "PEL"
            samples = PEL
        elseif df_.pop[1] == "MXL"
            samples = MXL
        else
            samples = df_[1:6,:sample]
        end
        append!(indpool, samples)
        push!(samples_by_pop, df_.pop[1] => samples)
    end
end

# one line per population: POP<TAB>sample<TAB>sample...
open("panel_samples.txt", "w") do io
    for (pop, samples) in samples_by_pop
        println(io, join([pop; samples], '\t'))
    end
end

function make_crossings(indpool, db, masks; gt1 = 1, gt2 = 1)
    segments = []
    for i in 1:length(indpool)-1
        for j in i+1:length(indpool)
            ibs_segments = get_baby_ils(indpool[i], gt1, indpool[j], gt2; db, masks)
            push!(segments, (
                sample1=indpool[i],
                sample2=indpool[j],
                intervallengths=ibs_segments
            ))
        end
    end

    df = DataFrame(segments)
    Arrow.write(joinpath(outdir, "panel.arrow"), df)
end

if recompute
    db = connect_to_db(joinpath(datadir, "hetDister_human_new.db"))
    masks = deserialize(joinpath(datadir, "masks.jls"))
    seqs = deserialize(joinpath(datadir, "seqs.jls"))

    @assert sum(length, masks) == sum(length, seqs)
    masking_strategy = !=('P') # masking all but 'P' (Pass) positions
    masks = map(masks) do m
        generate_mask(map(masking_strategy, collect(m)))
    end

    make_crossings(indpool, db, masks)
end