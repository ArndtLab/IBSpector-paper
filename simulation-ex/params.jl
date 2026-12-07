# Common parameters of the simulation example, shared by the schedulers
# and the workers. Usage:
#   include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

project = "/project/minus3-simulation/code/fit-and-plot"
out_path = "/project/minus3-simulation-data/simulation-example"
simdir = joinpath(out_path, "sims")
infdir = joinpath(out_path, "inf")
lockfile = joinpath(out_path, ".io_lock")

mu = 1.25e-8
rho = 1e-8
L = 3_000_000_000

# eu-like population: tn = [N, T, N, T, ..., N0], durations T are in
# generations, the last entry is the present size
tn = [20000, 60000, 8000, 8000, 16000, 1600, 2000, 400, 10000]
times = [0.0]
sizes = [tn[end]]
for i in 0:3
    push!(times, times[end] + tn[end-1-2i])
    push!(sizes, tn[end-2-2i])
end

# independent replicates, seed = replicate index
reps = 100
# simulated replicates; only 1:reps are fitted. Replicates above 100 also
# save ibd$i.tsv and use a separate mutation seed (see simulate.py)
simreps = 400
