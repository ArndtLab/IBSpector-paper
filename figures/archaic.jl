project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, Arrow
using Statistics, StatsBase, MultivariateStats
using HistogramBinnings
using IBSpector
using Serialization
using PyPlot, PyCall
using Logging

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

panel = DataFrame(Arrow.Table("/project/minus3-data/ArchaicHumans/panel.arrow"));
out_path = "/project/minus3-simulation-data/fit-archaic"
mu = 1.25e-8
rho = 1e-8
g = 29

densegs = panel.intervalsMasked[1]
neasegs = panel.intervalsMasked[2]
dencol = "tab:pink"
neacol = "tab:grey"

fig, ax = subplots(1,3,figsize=(8, 2), gridspec_kw=Dict("wspace"=>0.35))

hden = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
append!(hden, densegs)
hnea = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
append!(hnea, neasegs)

path = joinpath(out_path, "result-j$(panel.species[1])-40")
resden = deserialize(path)
fden = compare_models(resden.fits)
pden = fden.para[1:end-2]
hiden = fden.opt.ci_high[1:end-2]
loden = fden.opt.ci_low[1:end-2]
path = joinpath(out_path, "result-j$(panel.species[2])-40")
resnea = deserialize(path)
fnea = compare_models(resnea.fits)
pnea = fnea.para[1:end-2]
hinea = fnea.opt.ci_high[1:end-2]
lonea = fnea.opt.ci_low[1:end-2]

h_y = Histogram(IBSpector.CustomEdgeVector(lo=1, hi=2_000_000, nbins=800))
rs = midpoints(h_y.edges[1])

x, y = xy(hden)
ax[1].scatter(x, y; color=dencol, s=3)
x, y = xy(hnea)
ax[1].scatter(x, y; color=neacol, s=3)

y1 = mldsmcp(rs, h_y.edges[1], mu, rho, pden) ./ diff(h_y.edges[1])
y2 = mldsmcp(rs, h_y.edges[1], mu, rho, get_para(fden)) ./ diff(h_y.edges[1])
ax[1].plot(rs, y2; lw=1, color=dencol, label="Denisova w/o degr")
ax[1].fill_between(rs, y1, y2; color=dencol, alpha=0.2)
volden = sum(abs.(y2 .- y1) .* diff(h_y.edges[1]))

y1 = mldsmcp(rs, h_y.edges[1], mu, rho, pnea) ./ diff(h_y.edges[1])
y2 = mldsmcp(rs, h_y.edges[1], mu, rho, get_para(fnea)) ./ diff(h_y.edges[1])
ax[1].plot(rs, y2; lw=1, color=neacol, label="Neanderthal w/o degr")
ax[1].fill_between(rs, y1, y2; color=neacol, alpha=0.2)
volnea = sum(abs.(y2 .- y1) .* diff(h_y.edges[1]))

ax[1].set_xscale("log")
ax[1].set_yscale("log")
ax[1].set_yticks([], minor=true)
ax[1].set_xticks([], minor=true)
ax[1].set_ylabel("density of counts")
ax[1].set_xlabel("IBS length (bp)")
# ax[1].legend(loc="lower left", frameon=false)
ax[1].spines.top.set_visible(false)
ax[1].spines.right.set_visible(false)
# ax[1].grid(visible=true, which="major", axis="x", lw=0.5, alpha=0.3)
ax[1].text(-0.3, 1, "a", transform=ax[1].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

open("degr-volumes.txt", "w") do io
    println(io, "Denisova: $volden / $(sum(hden.weights)) = $(volden/sum(hden.weights))")
    println(io, "Neanderthal: $volnea / $(sum(hnea.weights)) = $(volnea/sum(hnea.weights))")
end

x = midpoints(hden.edges[1])
factor = sum(hden.weights) / sum(hnea.weights)
vars = hden.weights .+ factor^2 .* hnea.weights
resid = (hden.weights .- factor .* hnea.weights) ./ sqrt.(vars)
resid[(vars .== 0) .| (hden.weights .== 0) .| (hnea.weights .== 0)] .= 0
ax_inset = ax[1].inset_axes([0.25, 0.25, 0.45, 0.35])
ax_inset.scatter(x, resid; s=1, color="tab:purple")
ax_inset.set_xscale("log")
ax_inset.set_xlabel("IBS length (bp)", fontsize=5)
ax_inset.set_ylabel("z-score", fontsize=5)
ax_inset.tick_params(labelsize=5)
ax_inset.spines.top.set_visible(false)
ax_inset.spines.right.set_visible(false)

plot_demography(fden, ax[2]; g=1, max_t=2e8, color=dencol, label="Denisova")
plot_demography(fnea, ax[2]; g=1, max_t=2e8, color=neacol, label="Neanderthal")
ax[2].set_xscale("log")
ax[2].set_yscale("log")
ax[2].set_xlim(1, 1e7)
ax[2].set_ylim(1e1, 1e8)
ax[2].set_xlabel("time (generations before death)")
ax[2].set_ylabel(L"N_e(t)")
ax[2].legend(loc="lower right", ncols=1, frameon=false)
ax[2].spines.top.set_visible(false)
ax[2].spines.right.set_visible(false)
ax[2].text(-0.25, 1, "b", transform=ax[2].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

plot_demography(pden, loden, hiden, ax[3];
    g, shift = 65_000/g, eshift = 0., max_t=2e8, color=dencol, label="Denisova")
plot_demography(pnea, lonea, hinea, ax[3];
    g, shift = 120_000/g, eshift = 0., max_t=2e8, color=neacol, label="Neanderthal")
# Denisova 3: tentatively 30-50 kya (Meyer et al 2012), revised to 56400-67600 kya (Higham 2019, HAL)
# Altai Neanderthal: Pruefer et al 2014 77-114 kya and layer > 50 kya, Pruefer et al 2017 122 kya

panelmodern = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));

pick = [("TSI",1)]
cols = []
pops = []
ids = []
popnames = []
segs = []
for (p,i) in pick
    r = panelmodern[panelmodern.pop .== p,:][i,:]
    push!(ids, r.sample)
    push!(cols, r.PopulationColor)
    push!(pops, r.pop)
    push!(popnames, r.PopulationShort)
    push!(segs, r.intervallengths)
end

for (id,c,pop,seg) in zip(ids,cols,pops,segs)
    local path = joinpath("/project/minus3-simulation-data/fit-modern-40on", pop, "result-j$id")
    fits = deserialize(path)
    f = compare_models(fits.fits)
    plot_demography(f, ax[3]; g, color=c, label="$pop ($id)", alpha=0.2)
end

ax[3].set_xlim(29, 2e8)
ax[3].set_ylim(1e1, 1e8)
ax[3].set_xscale("log")
ax[3].set_yscale("log")
ax[3].set_ylabel(L"N_e(t)")
ax[3].set_xlabel("time (years in the past)")
ax[3].legend(loc="lower left", ncols=1, frameon=false)
ax[3].spines.top.set_visible(false)
ax[3].spines.right.set_visible(false)
ax[3].text(-0.25, 1, "c", transform=ax[3].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

savefig("archaic.pdf", bbox_inches="tight")
close()