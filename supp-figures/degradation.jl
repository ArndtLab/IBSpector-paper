# Same plots as archaic/pa-sim.jl, one page per scenario.
# Usage: julia degradation.jl <page width (in)> <page height (in)>
project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using HistogramBinnings
using IBSpector
using Serialization

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

page_w = parse(Float64, ARGS[1])
page_h = parse(Float64, ARGS[2])

out_path = "/project/minus3-simulation-data/archaic-degradation"
mu = 1.25e-8
rho = 1e-8

cut = 40
degradation = [0.0, 0.01, 0.03, 0.05, 0.1]
ids = ["stationary", "archaic"]
TNs = [
    [3e9, 1e4],
    [3e9, 287809, 162150, 24570, 20133, 4728, 6502, 3282]
]

# each row has the aspect of the original 8x3 figure, plus room for its title;
# only a fraction of the page height is used, to stay on the safe side.
# If the rows do not fit, they are squeezed vertically to fill the page.
row_h = page_w * 3 / 8 + 0.3
usable_h = 0.9 * page_h

function plot_row(id, tn, deg, ax)
    res = deserialize(joinpath(out_path, "result-j$id-deg$deg-$cut"))
    f = compare_models(res.fits)

    h = res.h_obs

    x, y = xy(h)
    ax[1].scatter(x, y; s=4, color="grey")
    ybest = mldsmcp(x, h.edges[1], mu, rho, f.para) ./ diff(h.edges[1])
    ax[1].plot(x, ybest; color="tab:red", label="fit", linewidth=1.0)
    ax[1].set_title("$id + deg $deg", loc="left")

    resid = res.resid[f.nepochs]
    ax[2].scatter(x[cut:end], resid[cut:end]; color="grey", s=4)
    ax[2].set_xscale("log")
    ax[2].set_xlabel("IBS tract length (bp)")
    ax[2].set_ylabel("residuals z-scores")
    ax[2].spines.top.set_visible(false)
    ax[2].spines.right.set_visible(false)

    shift = 0
    if f.para[end] > tn[end] * 1.5
        shift = f.para[end-1]
        p = get_para(f)
        p = p[1:end-2]
        y1 = mldsmcp(x, h.edges[1], mu, rho, p) ./ diff(h.edges[1])
        ax[1].plot(x, y1; lw=1, color="tab:blue", label="fit w/o degr")
        vol = sum(abs.(ybest .- y1) .* diff(h.edges[1]))
        p = get_para(f)
        p[end] = f.opt.ci_high[end]
        ybu = mldsmcp(x, h.edges[1], mu, rho, p) ./ diff(h.edges[1])
        p[end] = f.opt.ci_low[end]
        ybl = mldsmcp(x, h.edges[1], mu, rho, p) ./ diff(h.edges[1])
        volu = sum(abs.(ybu .- y1) .* diff(h.edges[1]))
        voll = sum(abs.(ybl .- y1) .* diff(h.edges[1]))
        degm = round(vol/sum(h.weights), sigdigits=2)
        degu = round(volu/sum(h.weights), sigdigits=2)
        degl = round(voll/sum(h.weights), sigdigits=2)
        ax[3].text(0.1, 0.95, "deg = $degm\nCI = ($degl, $degu)";
            transform=ax[3].transAxes, ha="left", va="top"
        )
    end
    plot_input(tn, ax[3]; shift, g=1, max_t=2e8, color="grey", label="input")
    plot_demography(f, ax[3]; g=1, max_t=2e8, color="tab:red", label="fit", linewidth=0.5, alpha=0.7)
    ax[3].set_xlim(1, 1e7)
    ax[3].set_ylim(1e1, 1e8)
    ax[3].set_xscale("log")
    ax[3].set_yscale("log")
    ax[3].set_ylabel(L"N_e(t)")
    ax[3].set_xlabel("time (gens in the past)")
    ax[3].legend(loc="lower right", frameon=false)
    ax[3].spines.top.set_visible(false)
    ax[3].spines.right.set_visible(false)

    ax[1].set_xlabel("IBS tract length (bp)")
    ax[1].set_ylabel("density of counts")
    ax[1].set_xscale("log")
    ax[1].set_yscale("log")
    ax[1].legend(loc="lower left", frameon=false)
    ax[1].spines.top.set_visible(false)
    ax[1].spines.right.set_visible(false)
end

for (id, tn) in zip(ids, TNs)
    degs = filter(deg -> isfile(joinpath(out_path, "result-j$id-deg$deg-$cut")), degradation)
    println("$id: missing $(length(degradation) - length(degs)) results")
    isempty(degs) && continue
    nrows = length(degs)
    fig_h = min(nrows * row_h, usable_h)
    fig, ax = subplots(nrows, 3; figsize=(page_w, fig_h), squeeze=false,
        gridspec_kw=Dict("wspace"=>0.4, "hspace"=>0.8))
    for (i, deg) in enumerate(degs)
        plot_row(id, tn, deg, ax[i, :])
    end
    savefig("degradation-$id.pdf", bbox_inches = "tight")
    close()
end
