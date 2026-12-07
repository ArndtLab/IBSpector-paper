# usage:
# jobdir contains both serialized jobs, results and temp .sh for mxq
# (remove it later by hand)
# jobs are saved only if absent, result are computed only if absent

project = "/project/minus3-simulation/code/fit-and-plot"
# jobdir = ""
lockfile = "/project/minus3-simulation-data/Turtles/.io_lock"
groupname = "04111027"
cpu = 8
mem = "10G"
time = "7h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/turtles/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, Arrow
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram

panel = DataFrame(Arrow.Table("/project/minus3-simulation-data/Turtles/panel.arrow"));
out_path = "/project/minus3-simulation-data/Turtles"
mu = 7.9e-9
rho = mu / 5 # -r5 parameter in psmc, defined in psmc/cli.c
locuts = [1, 40]
g = [15, 15, 25]
segs = panel.intervallengths
ids = panel.species
cols = ["lightcoral", "olive", "skyblue"]
pops = ["P.cas", "E.sub", "M.tub"]
popnames = ["Pelusios castaneus", "Emydura subglobosa", "Mesoclemmys tubercolata"]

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
    for (j,id) in zip(jobs,ids)
        path = joinpath(out_path,"j$id-$locut")
        !isfile(path) && serialize(path,j)
    end

    for id in ids
        result = joinpath(out_path,"result-j$id-$locut")
        if !isfile(result)
            open("$out_path/j$id-$locut.sh", "w") do io
                println(io, "#!/bin/bash")
                println(io, "export JULIA_CPU_TARGET=generic")
                println(io, "$julia --proj=$project --threads=$cpu $script $out_path j$id-$locut $lockfile")
            end
            run(pipeline(
                `mxqsub
                -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
                bash $out_path/j$id-$locut.sh`
            ),wait=false)
        end
    end
end