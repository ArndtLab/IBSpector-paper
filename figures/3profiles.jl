project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot
using StatsBase, HistogramBinnings
using DataFrames, Arrow, CSV
using IBSpector
using LinearAlgebra
using PopSim
using Serialization
using Random
using Printf

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

mu = 1.25e-8
rho = 1e-8
gen = 1
panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));

fig = figure(figsize=(8.3, 2.5))
ax = fig.subplot_mosaic([["A","B"]])

pick = [("ITU","HG04212"),("TSI","NA20504"),("ESN","HG03514")]
cols = []
pops = []
ids = []
popnames = []
segs = []
for (p,i) in pick
    sd = panel[panel.pop .== p,:]
    r = sd[sd.sample .== i, :][1, :]
    push!(ids, r.sample)
    push!(cols, r.PopulationColor)
    push!(pops, r.pop)
    push!(popnames, r.PopulationDescription)
    push!(segs, r.intervallengths)
end

for (id,c,pop,pname,seg) in zip(ids,cols,pops,popnames,segs)
    path = joinpath("/project/minus3-simulation-data/fit-modern", pop, "result-j$id")
    fits = deserialize(path)
    f = compare_models(fits.fits)
    plot_demography(f, ax["B"]; g=gen, color=c, 
        alphapatch=0.3
    )
    
    h = adapt_histogram(seg; nbins=90, tailthr=0)
    x, y = xy(h)
    ax["A"].scatter(x[x .>40], y[x .>40]; s=3, color=c, label="$pname ($id)")
    ax["A"].scatter(x[x .<=40], y[x .<=40]; s=4, color=c, marker="x", linewidths=0.5)
end
path = joinpath("/project/minus3-simulation-data/fit-modern", "ITU", "result-j$(ids[1])")
fits = deserialize(path)
x, _ = xy(fits.h_obs)
y = mldsmcp(x, fits.h_obs.edges[1], mu, rho, fits.fits[1].para) ./ diff(fits.h_obs.edges[1])
ax["A"].plot(x, y; color="black", ls="--", lw=0.5, label="constant N fit to ITU")
plot_demography(fits.fits[1], ax["B"]; g=gen, color="black", ls="--", linewidth=0.7, alphapatch=0)

ax["B"].set_xlim(gen, gen*2e7)
ax["B"].set_ylim(1e1, 1e8)
ax["B"].set_xscale("log")
ax["B"].set_yscale("log")
ax["B"].set_ylabel(L"N_e(t)")
ax["B"].set_xlabel("time (generations in the past)")
ax["B"].legend(ax["A"].get_legend_handles_labels()...; loc="upper left", frameon=false)
ax["B"].spines.top.set_visible(false)
ax["B"].spines.right.set_visible(false)
ax["B"].text(-0.15, 1, "b", transform=ax["B"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

ax["A"].set_xscale("log")
ax["A"].set_yscale("log")
ax["A"].set_xlim(0.5, 1e7)
# ax["A"].set_yticks([], minor=true)
tk = map(j->[10^i for i in 0:6] .* j, [2,3,4,5,6,7,8,9])
ax["A"].set_xticks(vcat(tk...), minor=true)
ax["A"].set_ylabel("density of counts")
ax["A"].set_xlabel("IBS length (bp)")
ax["A"].spines.top.set_visible(false)
ax["A"].spines.right.set_visible(false)
ax["A"].text(-0.15, 1, "a", transform=ax["A"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

savefig("3profiles.pdf", bbox_inches="tight")