project = "/project/minus3-simulation/code/fit-and-plot"
lockfile = "/project/minus3-simulation/code/fit-and-plot/mnms/.io_lock"
groupname = "06111522"
cpu = 8
mem = "10G"
time = "6h"
sizedir = "5G"
script = "/project/minus3-simulation/code/fit-and-plot/mnms/compute.jl"
julia = joinpath(Sys.BINDIR, "julia")

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings
using Serialization
using IBSpector: adapt_histogram

mu = 1.25e-8 / 2
rho = 1e-8

segs = deserialize("seg-opp")

h = adapt_histogram(segs)
job = (; h, L=sum(segs), nhet=length(segs), mu, rho)
jobdir = "/project/minus3-simulation/code/fit-and-plot/mnms"

touch(lockfile)
path = joinpath(jobdir,"job")
serialize(path,job)

open("$jobdir/job.sh", "w") do io
    println(io, "#!/bin/bash")
    println(io, "export JULIA_CPU_TARGET=generic")
    println(io, "$julia --proj=$project --threads=$cpu $script $jobdir job $lockfile")
end
run(pipeline(
    `mxqsub
    -j $cpu -m $mem --tmpdir=$sizedir -t $time --group-name $groupname
    bash $jobdir/job.sh`
),wait=false)