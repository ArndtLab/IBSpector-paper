project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, CSV
using HistogramBinnings
using Serialization
using IBSpector
using PyPlot

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

segmat = deserialize("/project/minus3-simulation/code/fit-and-plot/mnms/seg-mat")
segpat = deserialize("/project/minus3-simulation/code/fit-and-plot/mnms/seg-pat")
segopp = deserialize("/project/minus3-simulation/code/fit-and-plot/mnms/seg-opp")

hopp = adapt_histogram(segopp; nbins=90)
hmat = HistogramBinnings.Histogram(hopp.edges)
append!(hmat, segmat)
hpat = HistogramBinnings.Histogram(hopp.edges)
append!(hpat, segpat)

fig, ax = subplots(2,2,figsize=(7,5),gridspec_kw=Dict("wspace"=>0.2,"hspace"=>0.4))

x, y = xy(hmat)
ax[1].scatter(x, y, s=4, label="maternal lineage", color="tab:blue", alpha=0.5)
x, y = xy(hpat)
ax[1].scatter(x, y, s=4, label="paternal lineage", color="tab:red", alpha=0.5)
x, y = xy(hopp)
ax[1].scatter(x, y, s=4, label="opposite lineages", color="grey")
ax[1].set_ylabel("density of counts")
ax[1].set_xlabel("IBS length (bp)")
ax[1].set_xscale("log")
ax[1].set_yscale("log")
ax[1].legend(frameon=false, loc="lower left")
ax[1].spines.top.set_visible(false)
ax[1].spines.right.set_visible(false)
ax[1].text(-0.18, 1.12, "a", transform=ax[1].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

vars = hmat.weights .+ hopp.weights
resid = (hmat.weights .- hopp.weights) ./ sqrt.(vars)
resid[(vars .== 0) .| (hopp.weights .== 0) .| (hmat.weights .== 0)] .= 0
ax[3].scatter(x, resid; s=4, color="tab:blue", alpha=0.5, label="maternal vs opposite")
vars = hpat.weights .+ hopp.weights
resid = (hpat.weights .- hopp.weights) ./ sqrt.(vars)
resid[(vars .== 0) .| (hopp.weights .== 0) .| (hpat.weights .== 0)] .= 0
ax[3].scatter(x, resid; s=4, color="tab:red", alpha=0.5, label="paternal vs opposite")
ax[3].vlines(40, minimum(resid), maximum(resid); color="black", linestyle="--", lw=1)
ax[3].set_xscale("log")
ax[3].set_xlabel("IBS length (bp)")
ax[3].set_ylabel("z-scores")
ax[3].legend(frameon=false, loc="upper right")
ax[3].spines.top.set_visible(false)
ax[3].spines.right.set_visible(false)
ax[3].text(-0.15, 1.12, "b", transform=ax[3].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

res = deserialize("/project/minus3-simulation/code/fit-and-plot/mnms/result-job")
best = compare_models(res.fits)
plot_demography(best, ax[2]; g=1, max_t=1e7, color="grey", label="fit opposite lineage spectrum")
res = deserialize("/project/minus3-simulation-data/fit-modern/GBR/result-jHG00097")
best = compare_models(res.fits)
plot_demography(best, ax[2]; g=1, max_t=1e7, color="tab:orange", alpha=0.4, label="fit whole spectrum")
res = deserialize("/project/minus3-simulation-data/fit-modern-40on/GBR/result-jHG00097")
best = compare_models(res.fits)
plot_demography(best, ax[2]; g=1, max_t=1e7, color="tab:pink", alpha=0.4, label="fit >40bp spectrum")

ax[2].set_xlim(1, 1e7)
ax[2].set_ylim(1e1, 1e8)
ax[2].set_xscale("log")
ax[2].set_yscale("log")
ax[2].set_ylabel(L"N_e(t)")
ax[2].set_xlabel("time (generations in the past)")
ax[2].legend(frameon=false, loc="upper left")
ax[2].spines.top.set_visible(false)
ax[2].spines.right.set_visible(false)
ax[2].text(-0.18, 1.12, "c", transform=ax[2].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

res = deserialize("/project/minus3-simulation/code/fit-and-plot/mnms/result-job")
best = compare_models(res.fits)
resid = res.resid[best.nepochs]
x, _ = xy(res.h_obs)
ax[4].scatter(x, resid; s=4, color="grey")
ax[4].set_xscale("log")
ax[4].set_xlabel("IBS length (bp)")
ax[4].set_ylabel("residuals z-scores")
ax[4].spines.top.set_visible(false)
ax[4].spines.right.set_visible(false)
ax[4].text(-0.15, 1.12, "d", transform=ax[4].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

savefig("mnms.pdf", bbox_inches="tight")
close()