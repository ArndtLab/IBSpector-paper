# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

project = "/project/minus3-simulation/code/fit-and-plot"
# jobdir = ""
lockfile = "/project/minus3-simulation-data/SyntheticBabies/.io_lock"
groupname = "0112953"
cpu = 7
mem = "10G"
time = "10h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/synthetic-babies/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, Arrow
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram

panel = DataFrame(Arrow.Table("/project/minus3-simulation-data/SyntheticBabies/panel.arrow"))
metapanel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"))
out_path = "/project/minus3-simulation-data/SyntheticBabies"
mu = 1.25e-8
rho = 1e-8
locut = 40

segs = []
cols = []
pops = []
ids = []
popnames = []
for r in eachrow(panel)
    if r.sample1 == r.sample2
        continue
    end
    i1 = findfirst(==(r.sample1), metapanel.sample)
    i2 = findfirst(==(r.sample2), metapanel.sample) 
    push!(segs, r.intervallengths)
    push!(cols, (metapanel[i1,:PopulationColor], metapanel[i2,:PopulationColor]))
    push!(pops, (metapanel[i1,:pop], metapanel[i2,:pop]))
    push!(ids, (r.sample1, r.sample2))
    push!(popnames, (metapanel[i1,:PopulationShort], metapanel[i2,:PopulationShort]))
end

if !isfile("/project/minus3-simulation-data/cached_histograms/synthetic")
    histograms = adapt_histogram.(segs)
    serialize("/project/minus3-simulation-data/cached_histograms/synthetic", histograms)
else
    histograms = deserialize("/project/minus3-simulation-data/cached_histograms/synthetic")
end

Ltots = map(segs) do s
    sum(s)
end
nhets = map(segs) do s
    length(s)
end
jobs = map(histograms, Ltots, nhets) do h, L, nhet
    (; h, L, nhet, mu, rho, locut)
end

for (p,i) in zip(pops,ids)
    try
        mkdir(joinpath(out_path, p[1]))
    catch e
    end
    try
        mkdir(joinpath(out_path, p[1], i[1]))
    catch e
    end
end

# Prepare and submit jobs

touch(lockfile)
for (j,pop,id) in zip(jobs,pops,ids)
    jobdir = joinpath(out_path, pop[1], id[1])
    path = joinpath(jobdir, "j$(id[1])$(id[2])")
    !isfile(path) && serialize(path,j)
end

# mask =
for (pop,id) in zip(pops,ids)
    jobdir = joinpath(out_path, pop[1], id[1])
    result = joinpath(jobdir, "result-j$(id[1])$(id[2])")
    if !isfile(result)
        open("$jobdir/j$(id[1])$(id[2]).sh", "w") do io
            println(io, "#!/bin/bash")
            println(io, "export JULIA_CPU_TARGET=generic")
            println(io, "$julia --proj=$project --threads=$cpu $script $jobdir j$(id[1])$(id[2]) $lockfile")
        end
        run(pipeline(
            `mxqsub
            -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
            bash $jobdir/j$(id[1])$(id[2]).sh`
        ),wait=false)
    end
end