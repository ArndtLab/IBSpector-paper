# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

project = "/project/minus3-simulation/code/fit-and-plot"
# jobdir = ""
lockfile = "/project/minus3-simulation-data/archaic-degradation/.io_lock"
groupname = "16101012"
cpu = 8
mem = "10G"
time = "7h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/archaic/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram
using Random

out_path = "/project/minus3-simulation-data/archaic-degradation"
mu = 1.25e-8
rho = 1e-8
locuts = [40]
degradation = [0.0, 0.01, 0.03, 0.05, 0.1]
ids = ["stationary", "archaic"]

function get_pos(hetpos::String)
    pos = Int.(CSV.read(hetpos, DataFrame; delim="\t", header=0)[:,1])
    return pos
end

function add_mut(pos::AbstractVector{<:Real}, fraction::Real)
    Random.seed!(1234)
    n = length(pos)
    nmut = Int(round(n * fraction))
    mutpos = rand(1:pos[end], nmut)
    pos_ = copy(pos)
    append!(pos_, mutpos)
    sort!(pos_)
    return pos_
end

segs = []
for id in ids
    tmp = get_pos(joinpath(out_path, "$id-hetpos.tsv"))
    for deg in degradation
        pos = add_mut(tmp, deg)
        seg = diff(pos)
        push!(segs, seg)
        serialize(joinpath(out_path, "seg-$id-deg$deg"), seg)
    end
end

histograms = adapt_histogram.(segs)

Ltots = map(segs) do s
    sum(s)
end
nhets = map(segs) do s
    length(s)
end

for locut in locuts
    jobs = map(histograms, Ltots, nhets) do h, L, nhet
        (; h, L, nhet, mu, rho, locut)
    end

    touch(lockfile)
    for (p,j) in zip(Base.Iterators.product(degradation, ids), jobs)
        deg, id = p
        path = joinpath(out_path,"j$id-deg$deg-$locut")
        !isfile(path) && serialize(path,j)
    end

    for p in Base.Iterators.product(degradation, ids)
        deg, id = p
        result = joinpath(out_path,"result-j$id-deg$deg-$locut")
        if !isfile(result)
            open("$out_path/j$id-deg$deg-$locut.sh", "w") do io
                println(io, "#!/bin/bash")
                println(io, "export JULIA_CPU_TARGET=generic")
                println(io, "$julia --proj=$project --threads=$cpu $script $out_path j$id-deg$deg-$locut $lockfile")
            end
            run(pipeline(
                `mxqsub -o $out_path/j$id-deg$deg-$locut.log
                -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
                bash $out_path/j$id-deg$deg-$locut.sh`
            ),wait=false)
        end
    end
end