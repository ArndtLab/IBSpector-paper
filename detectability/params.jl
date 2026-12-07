# Common parameters of the detectability experiment, shared by the schedulers
# and the plotting scripts. Usage:
#   include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

using Serialization

project = "/project/minus3-simulation/code/fit-and-plot"
out_path = "/project/minus3-simulation-data/detectability"
lockfile = "/project/minus3-simulation-data/detectability/.io_lock"

# true history, see defhist.jl
times, sizes = deserialize("/project/minus3-simulation/code/fit-and-plot/detectability/truemodel")
mu = 1.25e-8
rho = 1e-8

# simulated genome lengths (bp), from shortest to longest
lengths = Dict("30M" => 30_000_000, "3G" => 3_000_000_000, "300G" => 300_000_000_000)
lnorder = sort(collect(keys(lengths)); by = ln -> lengths[ln])

# replicates: odd ones are fitted, each fit is then tested on the following
# (even) replicate, which is held out
reps = 100
fitreps = 1:2:reps
testreps = 2:2:reps
testrep(i) = i < reps ? i + 1 : 1
