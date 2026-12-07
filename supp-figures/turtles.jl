# Same plots as turtles/pa.jl (locut = 40 only), on a single page.
# Usage: julia turtles.jl <page width (in)> <page height (in)>
project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using DataFrames, Arrow
using HistogramBinnings, StatsBase
using IBSpector
using Serialization

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

page_w = parse(Float64, ARGS[1])
page_h = parse(Float64, ARGS[2])

panel = DataFrame(Arrow.Table("/project/minus3-simulation-data/Turtles/panel.arrow"));
out_path = "/project/minus3-simulation-data/Turtles"
mu = 7.9e-9
rho = mu / 5 # -r5 parameter in psmc, defined in psmc/cli.c
locut = 40
# keyed by id
cols = Dict("HLpelCas1" => "lightcoral", "HLemySub1" => "olive", "HLmesTub1" => "skyblue")
pops = Dict("HLpelCas1" => "P.cas", "HLemySub1" => "E.sub", "HLmesTub1" => "M.tub")
# approximate asterisk positions (false PSMC peaks) read from Fig. 1A,B,E of Hilgers et al. 2025,
# as years ago / generation time (methods of the paper; they use the same mu as above) and Ne
hilgers_stars = Dict(
    "HLpelCas1" => (t = 1.15e5 / 15, Ne = 3.6e5),
    "HLemySub1" => (t = 1.2e5 / 15, Ne = 1e6),
    "HLmesTub1" => (t = 1.0e5 / 25, Ne = 2.3e5),
)

# each row has the aspect of the original 10x3 figure, plus room for its title;
# only a fraction of the page height is used, to stay on the safe side.
# If the rows do not fit, they are squeezed vertically to fill the page.
row_h = page_w * 3 / 10 + 0.3
usable_h = 0.9 * page_h

function plot_row(seg, id, ax, last)
    c = cols[id]
    pop = pops[id]
    res = deserialize(joinpath(out_path, "result-j$id-$locut"))
    f = compare_models(res.fits)

    h_obs = adapt_histogram(seg; nbins = 90)
    x, y = xy(h_obs)
    ax[1].scatter(x, y; color=c, s=6)
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    last && ax[1].set_xlabel("IBS length (bp)")
    ax[1].set_ylabel("density of counts")
    ax[1].spines.top.set_visible(false)
    ax[1].spines.right.set_visible(false)

    resid = res.resid[f.nepochs]
    x, _ = xy(res.h_obs)
    ax[2].scatter(x[locut:end], resid[locut:end]; color=c, s=6)
    ax[2].axhline(0; color="grey", linestyle=":", lw=1)
    edges = res.h_obs.edges[1]
    wbest = mldsmcp(midpoints(edges), edges, mu, rho, f.para)
    _, hi, lo, hifam, lofam = residstructure(res.h_obs.weights, wbest)
    for ci in (hi, lo)
        ax[2].plot(x[locut:end], ci[locut:end]; color="grey", linestyle="--", lw=0.5)
    end
    for ci in (hifam, lofam)
        ax[2].plot(x[locut:end], ci[locut:end]; color="grey", linestyle="-", lw=0.5)
    end
    ax[2].set_xscale("log")
    last && ax[2].set_xlabel("IBS length (bp)")
    ax[2].set_ylabel("residuals z-scores")
    ax[2].spines.top.set_visible(false)
    ax[2].spines.right.set_visible(false)

    plot_demography(f, ax[3]; g=1, max_t=1e7, color=c, label="$pop")
    star = hilgers_stars[id]
    ax[3].scatter(star.t, star.Ne; marker="*", color="black", s=30, zorder=5)
    ax[3].set_xlim(1, 1e7)
    ax[3].set_ylim(1e1, 1e8)
    ax[3].set_xscale("log")
    ax[3].set_yscale("log")
    ax[3].set_ylabel(L"N_e(t)")
    last && ax[3].set_xlabel("time (generations in the past)")
    ax[3].legend(loc="lower right", ncols=2, frameon=false)
    ax[3].spines.top.set_visible(false)
    ax[3].spines.right.set_visible(false)
end

rows = filter(r -> isfile(joinpath(out_path, "result-j$(r.species)-$locut")), eachrow(panel))
println("missing $(nrow(panel) - length(rows)) results")
nrows = length(rows)
fig_h = min(nrows * row_h, usable_h)
fig, ax = subplots(nrows, 3; figsize=(page_w, fig_h), squeeze=false,
    gridspec_kw=Dict("wspace"=>0.4, "hspace"=>0.4))
for (i, r) in enumerate(rows)
    plot_row(r.intervallengths, r.species, ax[i, :], i == nrows)
    for j in 1:3
        ax[i, j].text(-0.3, 1.0, string('a' + 3 * (i - 1) + j - 1), transform=ax[i, j].transAxes,
                      fontweight="bold", va="bottom", ha="left", fontsize=10)
    end
end
savefig("turtles.pdf", bbox_inches = "tight")
close()
