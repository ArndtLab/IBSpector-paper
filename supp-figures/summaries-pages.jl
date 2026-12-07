# Same plots as single/ps.jl, split into pages of a given size.
# Usage: julia summaries-pages.jl <page width (in)> <page height (in)>
project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, Arrow
using Statistics, StatsBase
using HistogramBinnings
using IBSpector
using Serialization
using PyPlot, PyCall
using Logging

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 5

page_w = parse(Float64, ARGS[1])
page_h = parse(Float64, ARGS[2])

row_h = page_w * 3 / 13
usable_h = 0.9 * page_h
rows_per_page = floor(Int, usable_h / row_h)
@assert rows_per_page >= 1 "page too small for a single row"
wspace = 0.45

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_paths = ["/project/minus3-simulation-data/fit-modern",
    "/project/minus3-simulation-data/fit-modern-40on"
]
mu = 1.25e-8
rho = 1e-8

segs = []
cols = []
pops = []
ids = []
popnames = []
popdescr = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(segs, df_[:,"intervallengths"])
        append!(cols, df_[:,:PopulationColor])
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(popnames, df_[:,:PopulationShort])
        append!(popdescr, df_[:,:PopulationDescription])
    end
end

tbc = 0

# one row of 4 panels for population `pop`; letters only when `letters` is true
function plot_row(pop, ax, letters)
    println("Plotting $pop")
    ref = reduce(vcat, panel[panel.pop .== pop,"intervallengths"])
    href = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    append!(href, ref)
    h_obs = Histogram(LogEdgeVector(lo = 1, hi = 1_000_000, nbins = 150))
    desc = popdescr[findfirst(==(pop), pops)]
    ax[2].text(1 + wspace / 2, 1.05, "$desc ($pop, n=$(count(==(pop), pops)))"; transform=ax[2].transAxes,
        ha="center", va="bottom", fontsize=7)

    for i in findall(==(pop), pops)
        id, c, seg = ids[i], cols[i], segs[i]
        for (out_path,cut) in zip(out_paths, [1, 40])
            path = joinpath(out_path, pop, "result-j$id")
            if !isfile(path)
                global tbc += 1
                continue
            end
            res = deserialize(path)
            fits = res.fits

            logger = ConsoleLogger(stdout, Logging.Error)
            f = with_logger(logger) do
                compare_models(fits)
            end

            if cut == 1
                h_obs.weights .= 0
                append!(h_obs, seg)

                x, y = xy(h_obs)
                ax[1].scatter(x, y, color=c, s=1, alpha=0.1)

                factor = sum(href.weights) / sum(h_obs.weights)
                vars = href.weights .+ factor^2 .* h_obs.weights
                resid = (href.weights .- factor .* h_obs.weights) ./ sqrt.(vars)
                resid[(vars .== 0) .| (h_obs.weights .== 0) .| (href.weights .== 0)] .= 0

                ax[2].scatter(x, resid; s=1, color=c, alpha=0.1)

                plot_demography(f, ax[3]; g=1, max_t=2e8, color=c, linewidth=1, alpha=0.05)
            else
                plot_demography(f, ax[4]; g=1, max_t=2e8, color=c, linewidth=1, alpha=0.05)
            end
        end
    end

    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].set_xlabel("IBS length (bp)")
    ax[1].set_ylabel("density of counts")
    ax[1].set_xticks([1e0, 1e1, 1e3, 1e5, 1e7])

    ax[2].set_xscale("log")
    ax[2].set_xlabel("IBS length (bp)")
    ax[2].set_ylabel("z-score vs\npopulation mean")

    for k in 3:4
        ax[k].set_xlim(1, 2e7)
        ax[k].set_ylim(1e1, 1e8)
        ax[k].set_xscale("log")
        ax[k].set_yscale("log")
        ax[k].set_ylabel(L"N_e(t)")
        ax[k].set_xlabel("time (generations in the past)")
    end

    for (k, (l, dx)) in enumerate(zip(["a", "b", "c", "d"], [-0.35, -0.33, -0.33, -0.33]))
        ax[k].spines.top.set_visible(false)
        ax[k].spines.right.set_visible(false)
        letters && ax[k].text(dx, 1.05, l, transform=ax[k].transAxes, fontweight="bold",
            va="top", ha="left", fontsize=9)
    end
end

for (page, ps) in enumerate(Iterators.partition(unique(pops), rows_per_page))
    nrows = length(ps)
    fig, ax = subplots(nrows, 4; figsize=(page_w, nrows * row_h), squeeze=false,
        gridspec_kw=Dict("wspace"=>wspace, "hspace"=>0.6))
    for (i, pop) in enumerate(ps)
        plot_row(pop, ax[i, :], i == 1)
    end
    savefig("summaries-$page.png", bbox_inches = "tight", dpi=600)
    close()
end
println("To be computed: $tbc")
