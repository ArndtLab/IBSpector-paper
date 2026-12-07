# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

project = "/project/minus3-simulation/code/fit-and-plot"
# jobdir = ""
lockfile = "/project/minus3-simulation-data/fit-modern/.io_lock"
groupname = "30111044"
cpu = 9
mem = "10G"
time = "7h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/single/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, Arrow
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
mu = 1.25e-8
rho = 1e-8

segs = []
cols = []
pops = []
ids = []
popnames = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(segs, df_[:,"intervallengths"])
        append!(cols, df_[:,:PopulationColor])
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(popnames, df_[:,:PopulationShort])
    end
end

if !isfile("/project/minus3-simulation-data/cached_histograms/single")
    histograms = adapt_histogram.(segs)
    serialize("/project/minus3-simulation-data/cached_histograms/single", histograms)
else
    histograms = deserialize("/project/minus3-simulation-data/cached_histograms/single")
end

# Fit from 1 and 40 bp onwards
ops = [
    "/project/minus3-simulation-data/fit-modern",
    "/project/minus3-simulation-data/fit-modern-40on"
]
los = [1, 40]
for (out_path, locut) in zip(ops, los)
    Ltots = map(segs) do s
        sum(s)
    end
    nhets = map(segs) do s
        length(s)
    end
    jobs = map(histograms, Ltots, nhets) do h, L, nhet
        (; h, L, nhet, mu, rho, locut)
    end

    for p in unique(pops)
        try 
            mkdir(joinpath(out_path, p)) 
        catch e
            continue
        end
    end

    # Prepare and submit jobs

    touch(lockfile)
    for (j,pop,id) in zip(jobs,pops,ids)
        jobdir = joinpath(out_path,pop)
        path = joinpath(jobdir,"j$id")
        !isfile(path) && !isfile(joinpath(jobdir,"result-j$id")) && serialize(path,j)
    end

    mask = 1:2589
    for (pop,id) in zip(pops[mask],ids[mask])
        jobdir = joinpath(out_path,pop)
        result = joinpath(jobdir,"result-j$id")
        if !isfile(result)
            open("$jobdir/j$id.sh", "w") do io
                println(io, "#!/bin/bash")
                println(io, "export JULIA_CPU_TARGET=generic")
                println(io, "$julia --proj=$project --threads=$cpu $script $jobdir j$id $lockfile")
            end
            run(pipeline(
                `mxqsub -o $jobdir/j$id.log
                -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
                bash $jobdir/j$id.sh`
            ),wait=false)
        end
    end
end