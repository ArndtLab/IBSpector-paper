include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

Base.set_active_project(project)
using PyPlot
using StatsBase, HistogramBinnings
using IBSpector
using LinearAlgebra
using Serialization
using CSV, DataFrames

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

# first replicate with an existing fit
rep = findfirst(i -> isfile(infdir * "/result-j$i"), 1:reps)
res = deserialize(infdir * "/result-j$rep")
fits = res.fits

TN = [L; tn]

segs = Int.(CSV.read(simdir * "/segs$rep.tsv", DataFrame; delim="\t", header=0)[:,1])
tcoal = CSV.read(simdir * "/times$rep.tsv", DataFrame; delim="\t", header=0)[:,1]
h_obs = Histogram(LogEdgeVector(lo=1, hi=1_000_000, nbins=150))
append!(h_obs, segs)
hcoal = Histogram(LinEdgeVector(lo=1, hi=3_000_000, nbins=3_000_000))
append!(hcoal, tcoal)

b = compare_models(fits).nepochs

cmap = matplotlib.colormaps.get_cmap(:Blues)
palette = [cmap(i) for i in range(0, stop=1, length=length(fits)+1)][2:end]
# palette = ["#0e2f59", "#bfa004", "#bf9004", "#d97925", "#d9483b", "#ac8186"]

fig = figure(figsize=(8.3, 5))
# Adjust GridSpec to reduce vertical spacing
gs = matplotlib.gridspec.GridSpec(1, 2, wspace=0.3, figure=fig)
gs0 = gs[1, 1].subgridspec(2, 1, hspace=0.1)
gs1 = gs[1, 2].subgridspec(2, 1, hspace=0.2, height_ratios=[1, 3])
gs12 = gs1[2, 1].subgridspec(2, 1, hspace=0.1, height_ratios=[1, 2])
gs22 = gs1[1, 1].subgridspec(1, 1)

ax = Dict()
ax["A"] = fig.add_subplot(gs0[1, 1])
ax["E"] = fig.add_subplot(gs12[2, 1])
ax["B"] = fig.add_subplot(gs0[2, 1])
ax["D"] = fig.add_subplot(gs12[1, 1])
ax["C"] = fig.add_subplot(gs22[1, 1])

x, y = xy(h_obs)
ax["A"].scatter(x, y; s = 3, color="grey", label="simulation")
ax["A"].set_ylabel("density of counts")
ax["A"].set_yscale("log")
ax["A"].set_xscale("log")
ax["A"].set_xlim(0.5, 1.5e6)
ax["A"].set_xticks([1, 10, 1e2, 1e3, 1e4, 1e5, 1e6], [])
ax["A"].set_xticks([], minor=true)
ax["A"].spines.top.set_visible(false)
ax["A"].spines.right.set_visible(false)
ax["A"].text(-0.17, 1, "a", transform=ax["A"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

x = midpoints(res.h_obs.edges[1])
for (i,f) in enumerate(fits)
    if i == b
        ybest = mldsmcp(x, res.h_obs.edges[1], mu, rho, f.para) ./ diff(res.h_obs.edges[1])
        ax["A"].plot(x, ybest; linewidth=1, color=palette[i], label="fit $(f.nepochs) epochs")
    end
    resid = res.resid[i]
    ax["B"].scatter(x[1:end], resid[1:end]; s = 4, color=palette[i], label="fit $(f.nepochs) epochs")
end
# best model of each replicate
for i in 1:reps
    path = infdir * "/result-j$i"
    isfile(path) || continue
    plot_demography(compare_models(deserialize(path).fits), ax["E"]; g=1, color=palette[b], alpha=0.3, alphapatch=0.05)
end
ax["E"].plot([], []; color=palette[b], lw=1, label="fit") # opaque legend entry
plot_input(TN, ax["E"]; g=1, color="black", linestyle=":", zorder=12, label="simulation")
ax["B"].hlines(0, 1, 1e6, color="grey", linestyle=":", lw=1)

ax["A"].legend(loc="upper right", frameon=false)

x, y = xy(hcoal)
ax["D"].scatter(x, y; s=3, color="grey", alpha=0.01)
x = logrange(1, 3e6, length=10_000)
y = lineages(x, get_para(fits[b]), rho)
ax["D"].plot(x, y; color=palette[b], lw=1)

evidences = evd.(fits)
lls = map(x->maximum(res.lls[x]), eachindex(res.fits))
evidences = evidences .- evidences[b] .- 1
lls = lls .- lls[end] .- 1
ax["C"].plot(1:length(fits), evidences; 
    color = "black", label = "evidence log-ratio", marker="o", lw=0.5
)
ax["C"].plot(1:length(fits), lls; 
    color = "black", label = "likelihood log-ratio", marker="v", lw=0.5
)
for i in 1:length(fits)
    ax["C"].plot(i, evidences[i]; marker="o", markersize=6, color=palette[i])
    ax["C"].plot(i, lls[i]; marker="v", markersize=6, color=palette[i])
end
re = matplotlib.patches.Rectangle((b-0.2, -1e5), 0.4, 1+1e5; 
    facecolor=palette[b], edgecolor="none", alpha=0.1, zorder=0)
ax["C"].add_patch(re)

ax["D"].set_ylabel("coalescence events\nper generation")
# ax["D"].ticklabel_format(style="plain", axis="y")
ax["D"].set_xscale("log")
ax["D"].set_xlim(1, 3e6)
ax["D"].set_xticks([1e0,1e1,1e2,1e3,1e4,1e5,1e6],[])
ax["D"].spines.top.set_visible(false)
ax["D"].spines.right.set_visible(false)
ax["D"].text(-0.22, 1, "d", transform=ax["D"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

ax["B"].set_xscale("log")
ax["B"].set_xlabel("IBS length (bp)")
ax["B"].set_ylabel("residuals (z-scores)")
ax["B"].set_ylim(-15, 40)
ax["B"].set_xlim(0.5, 1.5e6)
ax["B"].set_xticks([1, 10, 1e2, 1e3, 1e4, 1e5, 1e6], ["1", "10", L"10^2", L"10^3", L"10^4", L"10^5", L"10^6"])
ax["B"].set_xticks([], minor=true)
ax["B"].legend(loc="upper left", frameon=false)
ax["B"].spines.top.set_visible(false)
ax["B"].spines.right.set_visible(false)
ax["B"].text(-0.17, 1, "b", transform=ax["B"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

ax["E"].set_xlim(1, 3e6)
ax["E"].set_ylim(1e3, 1e5)
ax["E"].set_xscale("log")
ax["E"].set_yscale("log")
ax["E"].set_ylabel(L"N_e(t)")
ax["E"].set_xlabel("time (generations ago)")
ax["E"].legend(loc="lower right", frameon=false)
ax["E"].spines.top.set_visible(false)
ax["E"].spines.right.set_visible(false)
ax["E"].text(-0.22, 1, "e", transform=ax["E"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

ax["C"].set_xlabel("number of epochs")
ax["C"].set_ylabel("log-ratio - 1")
ax["C"].set_yscale("symlog")
ax["C"].set_ylim(-5e4, -1e-1)
ax["C"].set_xticks(1:1:length(fits))
ax["C"].legend(loc="upper left", frameon=false)
ax["C"].spines.top.set_visible(false)
ax["C"].spines.right.set_visible(false)
ax["C"].text(-0.22, 1, "c", transform=ax["C"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

savefig("overview.png", dpi=600, bbox_inches="tight")
close()