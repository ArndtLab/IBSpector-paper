project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using StatsBase, HistogramBinnings, HypothesisTests
using DataFrames, Arrow, CSV
using IBSpector
using LinearAlgebra
using PopSim
using Serialization
using Random
using Printf
using Logging

include("../DemoPlots.jl")
using .DemoPlots

@pyimport matplotlib.backends.backend_pdf as backend_pdf

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_path = "/project/minus3-simulation-data/fit-modern-40on"
mu = 1.25e-8
rho = 1e-8
g = 1

cols = []
pops = []
ids = []
popnames = []
suppop = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(cols, df_[:,:PopulationColor])
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(popnames, df_[:,:PopulationShort])
        append!(suppop, df_[:,:super_pop])
    end
end

function get_changes(ids, pops, out_path)
    tbc = 0
    changes = []
    for (id,pop) in zip(ids,pops)
        path = joinpath(out_path, pop, "result-j$id")
        if !isfile(path)
            tbc += 1
            push!(changes, [])
            continue
        end
        res = deserialize(path)
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(res.fits) 
        end
        p = get_para(f)
        tmp = [IBSpector.Spectra.getts(p, i) for i in 2:f.nepochs]
        push!(changes, tmp)
    end
    println("To be computed: $tbc")
    return changes
end

changes = get_changes(ids, pops, out_path)

fig, ax = subplots(1,1,figsize=(7,3))
top = 0
for sup in unique(suppop)
    mask = findall(suppop .== sup)
    tmp = reduce(vcat, changes[mask])
    h = Histogram(LogEdgeVector(; lo=1, hi=1e7, nbins=400))
    append!(h, tmp)
    x = midpoints(h.edges[1]) * g
    y = h.weights
    global top = max(top, maximum(y))
    ax.plot(x, y; lw=0.7, color=cols[mask][300], label=sup)
    ax.set_xscale("log")
    ax.set_xlabel("times of N_e changes (generations ago)")
    ax.set_ylabel("counts")
    ax.set_title("separate superpopulations")
    ax.legend(loc="upper left", frameon=false)
    ax.spines.top.set_visible(false)
    ax.spines.right.set_visible(false)
end
top += 10
ax.set_ylim(0, top)
ax.set_xlim(1, 1e6)

afbot = [7e4, 2e5] # africa bottleneck
afgr = [1e4, 5e4] # africa growth
ooabo = [2e3, 1e4] # out of africa bottleneck
ooagr = [3e2, 2e3] # out of africa growth

ax.vlines(afbot, 0, top; color="grey", lw=0.5, ls="--")
ax.vlines(afgr, 0, top; color="grey", lw=0.5, ls="--")
ax.vlines(ooagr, 0, top; color="grey", lw=0.5, ls="--")

savefig("time-changes.pdf", bbox_inches = "tight")
close()