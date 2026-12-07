i = parse(Int, ARGS[1])

include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

println(ENV["JULIA_CPU_TARGET"])
println(Base.active_project())
println(Threads.nthreads())

using IBSpector, StatsBase, Serialization, CSV, DataFrames

function fit_mld(seg, mu, rho)
    h = adapt_histogram(seg)
    fop = FitOptions(sum(seg), length(seg), mu, rho)
    wallsec = @elapsed(res = demoinfer(h, 1:6, fop))
    return (;
        res...,
        fop,
        wallsec,
        ho = gethostname(),
        nthr = Threads.nthreads()
    )
end

tmpdir = ENV["TMPDIR"]
cd(tmpdir)

run(pipeline(
    `flock $lockfile -c
    "cp $simdir/segs$i.tsv ./"`
))

seg = Int.(CSV.read("segs$i.tsv", DataFrame; delim="\t", header=0)[:,1])
result = fit_mld(seg, mu, rho)
serialize("result-j$i", result)

run(pipeline(
    `flock $lockfile -c
    "cp result-j$i $infdir/; rm $infdir/j$i.sh"`
))
