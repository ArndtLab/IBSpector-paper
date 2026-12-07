include("/project/minus3-simulation/code/fit-and-plot/detectability/params.jl")

Base.set_active_project(project)
using PyPlot
using StatsBase, HistogramBinnings
using Distributions, HypothesisTests, Statistics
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

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

fig, ax = subplots(3,2,figsize=(8,9),gridspec_kw=Dict("width_ratios"=>[1,1],"wspace"=>0.3, "hspace"=>0.35))

tbc = 0
# number of fits plotted for each length
nfits = Dict(ln => 0 for ln in lnorder)
for (j,ln) in enumerate(lnorder)
    temp = Float64[]
    for i in fitreps
        resfile = "/project/minus3-simulation-data/detectability/inf-$ln/result-j$i"
        if !isfile(resfile)
            global tbc += 1
            continue
        end
        nfits[ln] += 1
        res = deserialize(resfile)
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(res.fits) 
        end
        if f.nepochs == length(res.fits)
            println("ceil $(f.nepochs) epochs inferred for $ln, j$i")
        end
        x, y = xy(res.h_obs)
        ax[j].scatter(x, y; s=4, alpha=0.5, color="grey")

        resid = res.resid[f.nepochs]
        ax[j+3].scatter(x, resid; s=4, alpha=0.1, color="grey")

        ax[j].set_xscale("log")
        ax[j].set_yscale("log")
        ax[j].set_ylabel("density of counts")
        ax[j].spines.top.set_visible(false)
        ax[j].spines.right.set_visible(false)
        
        ax[j+3].set_ylim(-5, 5)
        ax[j+3].set_xscale("log")
        ax[j+3].set_ylabel("residuals z-scores")
        ax[j+3].spines.top.set_visible(false)
        ax[j+3].spines.right.set_visible(false)
    end
end
ax[3].set_xlabel("IBS length (bp)")
ax[6].set_xlabel("IBS length (bp)")
println("to be computed (fit): $tbc")

# row titles, centered above each row of panels (counts on the left, residuals on the right)
for (j, ln) in enumerate(lnorder)
    left = ax[j].get_position().x0
    right = ax[j+3].get_position().x1
    top = ax[j].get_position().y1
    fig.text((left + right) / 2, top + 0.015, "Genome length $ln (n = $(nfits[ln]))",
        ha="center", va="bottom", fontsize=8, fontweight="bold")
end

savefig("detectability-supp.png", bbox_inches="tight", dpi=600)
close()