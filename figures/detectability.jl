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
using IBSpector.Spectra.CoalescentBase: lin2N

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

palette = ["#d9b341", "#a62d2d", "#5483bf"]

# example for each length: the first fitted replicate with a result, together
# with the segments and coalescence times simulated for the same replicate
function load_example(ln)
    for i in fitreps
        resfile = out_path * "/inf-$ln/result-j$i"
        segfile = out_path * "/sims-$ln/segs$i.tsv"
        coalfile = out_path * "/sims-$ln/times$i.tsv"
        if isfile(resfile) && isfile(segfile) && isfile(coalfile)
            println("example $ln: j$i")
            res = deserialize(resfile)
            f = compare_models(res.fits)
            println("p ", res.p[f.nepochs])
            seg = Int.(CSV.read(segfile, DataFrame; delim="\t", header=0)[:,1])
            coal = CSV.read(coalfile, DataFrame; delim="\t", header=0)[:,1]
            return res, f, seg, coal
        end
    end
    error("no example available for $ln")
end

res30M, f30M, seg30M, coal30M = load_example("30M")
res3G, f3G, seg3G, coal3G = load_example("3G")
res300G, f300G, seg300G, coal300G = load_example("300G")

fig, axd = matplotlib.pyplot.subplot_mosaic(
    [["a", "a", "b", "b"],
     ["a", "a", "b", "b"],
     ["a", "a", "b", "b"],
     [".", ".", ".", "."],   # spacer row, hosts the shared legend
     ["c", "d", "e", "f"],
     ["c", "d", "e", "f"]];
    figsize=(8, 5.0),
    gridspec_kw=Dict("wspace"=>0.4, "hspace"=>4.0, "height_ratios"=>[1, 1, 1, 0.2, 1, 1])
)

x = 1:1e6
ht = Histogram(LinEdgeVector(lo=1, hi=1_000_000, nbins=1_000_000))

ht.weights .= 0
append!(ht, coal30M)
ht.weights[1] = 0
Nsam = lin2N(x, ht.weights, rho, lengths["30M"])
axd["b"].plot(x, Nsam; color=palette[1], lw=0.5, alpha=0.2)
axd["a"].errorbar(x, ht.weights, sqrt.(ht.weights);
    color=palette[1], alpha=0.05, fmt="o", markersize=1, label="true coalescences 30 Mb", zorder=0
)
p = get_para(f30M)
lin30m = lineages(logrange(1,1e6,1000), p, rho)

ht.weights .= 0
append!(ht, coal3G)
Nsam = lin2N(x, ht.weights, rho, lengths["3G"])
axd["b"].plot(x, Nsam; color=palette[2], lw=0.5, alpha=0.2)
axd["a"].errorbar(x, ht.weights, sqrt.(ht.weights);
    color=palette[2], alpha=0.05, fmt="o", markersize=1, label="true coalescences 3 Gb", zorder=1
)
p = get_para(f3G)
lin3G = lineages(logrange(1,1e6,1000), p, rho)

ht.weights .= 0
append!(ht, coal300G)
Nsam = lin2N(x, ht.weights, rho, lengths["300G"])
axd["b"].plot(x, Nsam; color=palette[3], lw=0.5, alpha=0.3)
axd["a"].errorbar(x, ht.weights, sqrt.(ht.weights);
    color=palette[3], alpha=0.05, fmt="o", markersize=1, label="true coalescences 300 Gb", zorder=2
)
p = get_para(f300G)
lin300G = lineages(logrange(1,1e6,1000), p, rho)

axd["a"].plot(logrange(1,1e6,1000), lin30m; color="white", lw=1.3, zorder=3)
axd["a"].plot(logrange(1,1e6,1000), lin3G; color="white", lw=1.3, zorder=4)
axd["a"].plot(logrange(1,1e6,1000), lin300G; color="white", lw=1.3, zorder=5)
axd["a"].plot(logrange(1,1e6,1000), lin30m; color=palette[1], lw=1, label="inferred from 30 Mb", zorder=6)
axd["a"].plot(logrange(1,1e6,1000), lin3G; color=palette[2], lw=1, label="inferred from 3 Gb", zorder=7)
axd["a"].plot(logrange(1,1e6,1000), lin300G; color=palette[3], lw=1, label="inferred from 300 Gb", zorder=8)

axd["a"].set_xlabel("time (generations ago)")
axd["a"].set_ylabel("number of coalescences")
axd["a"].set_xscale("log")
axd["a"].set_yscale("log")
axd["a"].set_xlim(1, 1e6)
axd["a"].set_ylim(1e-3, 1e4)
axd["a"].spines.top.set_visible(false)
axd["a"].spines.right.set_visible(false)
axd["a"].text(-0.17, 1.12, "a", transform=axd["a"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

plot_demography(f30M, axd["b"]; g=1, color=palette[1], label="inferred from 30 Mb")
plot_demography(f3G, axd["b"]; g=1, color=palette[2], label="inferred from 3 Gb")
plot_demography(f300G, axd["b"]; g=1, color=palette[3], label="inferred from 300 Gb")
axd["b"].step(times[1:end-1], sizes; where = "post", color="black", lw=0.5, label="true history")
axd["b"].set_xlabel("time (generations ago)")
axd["b"].set_ylabel(L"N_e(t)")
axd["b"].set_xscale("log")
axd["b"].set_yscale("log")
axd["b"].set_xlim(1, 1e6)
axd["b"].set_ylim(100, 1e5)
axd["b"].spines.top.set_visible(false)
axd["b"].spines.right.set_visible(false)
axd["b"].text(-0.15, 1.12, "b", transform=axd["b"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

# profiles inferred from all the fitted replicates of 3 Gb, from underfitting
# (best - 1 epoch) to overfitting (best + 2 epochs)
profiles = [("c", -1, "best - 1 epoch"), ("d", 0, "best"), ("e", 1, "best + 1 epoch"), ("f", 2, "best + 2 epochs")]

tbc = 0
for i in fitreps
    resfile = out_path * "/inf-3G/result-j$i"
    if !isfile(resfile)
        global tbc += 1
        continue
    end
    res = deserialize(resfile)
    logger = ConsoleLogger(stdout, Logging.Error)
    f = with_logger(logger) do
        compare_models(res.fits)
    end
    for (letter, shift, _) in profiles
        n = f.nepochs + shift
        if !(1 <= n <= length(res.fits))
            println("$letter: $n epochs not available for 3G, j$i")
            n = clamp(n, 1, length(res.fits))
        end
        plot_demography(res.fits[n], axd[letter]; g=1, color=palette[2], alphapatch=0.0, alpha=0.2)
    end
end
println("to be computed (fit): $tbc")

for (letter, _, title) in profiles
    axis = axd[letter]
    axis.step(times[1:end-1], sizes; where = "post", color="black", lw=0.5, label="true history")
    axis.set_ylim(1e2, 1e5)
    axis.set_xlim(1, 1e6)
    axis.set_xscale("log")
    axis.set_yscale("log")
    axis.set_xlabel("time (generations ago)")
    letter == "c" && axis.set_ylabel(L"N_e(t)")
    axis.set_title(title)
    axis.spines.top.set_visible(false)
    axis.spines.right.set_visible(false)
    axis.text(-0.2, 1.25, letter, transform=axis.transAxes, fontweight="bold",
        va="top", ha="left", fontsize=10)
end

# shared legend: horizontal strip between the two rows, one column per length.
lab = ["30 Mb", "3 Gb", "300 Gb"]
handles, labels = [], String[]
for (c, l) in zip(palette, lab)
    push!(handles, matplotlib.lines.Line2D([], []; color=c, marker="o", markersize=2, linestyle="none"))
    push!(labels, "true coalescences $l")
    push!(handles, matplotlib.lines.Line2D([], []; color=c, lw=1))
    push!(labels, "inferred from $l")
end
push!(handles, matplotlib.lines.Line2D([], []; color="black", lw=0.5))
push!(labels, "true history")
fig.canvas.draw()
tofig = fig.transFigure.inverted()
r = fig.canvas.get_renderer()
ytop = axd["a"].get_tightbbox(r).transformed(tofig).y0
ybot = axd["c"].get_tightbbox(r).transformed(tofig).y1
fig.legend(handles, labels; loc="center", bbox_to_anchor=(0.5, (ytop + ybot) / 2),
    ncols=4, frameon=false)

savefig("detectability.png", bbox_inches="tight", dpi=600)
close()
