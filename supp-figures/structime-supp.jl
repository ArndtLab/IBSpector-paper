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

@pyimport matplotlib.backends.backend_pdf as backend_pdf

panel = DataFrame(Arrow.Table("/project/minus3-simulation-data/SyntheticBabies/panel.arrow"))
metapanel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"))
out_path = "/project/minus3-simulation-data/SyntheticBabies"
mu = 1.25e-8
rho = 1e-8
g = 1

cols = []
pops = []
ids = []
popnames = []
for r in eachrow(panel)
    if r.sample1 == r.sample2
        continue
    end
    i1 = findfirst(==(r.sample1), metapanel.sample)
    i2 = findfirst(==(r.sample2), metapanel.sample)
    push!(cols, (metapanel[i1,:PopulationColor], metapanel[i2,:PopulationColor]))
    push!(pops, (metapanel[i1,:pop], metapanel[i2,:pop]))
    push!(ids, (r.sample1, r.sample2))
    push!(popnames, (metapanel[i1,:PopulationShort], metapanel[i2,:PopulationShort]))
end

function getprofiles(ids, pops, out_path)
    profiles = []
    tbc = 0
    for (id,pop) in zip(ids,pops)
        path = joinpath(out_path, pop[1], id[1], "result-j$(id[1])$(id[2])")
        if !isfile(path)
            tbc += 1
            push!(profiles, nothing)
            continue
        end
        res = deserialize(path)
        fits = res.fits
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(fits)
        end
        push!(profiles, get_para(f))
    end
    println("To be computed: $tbc")
    return profiles
end

function tslice(t, cols, pops, profiles)
    n = Int((1 + sqrt(1 + 8length(profiles))) ÷ 2)
    X = zeros(n,n)
    r = 1
    c = 2
    hcol = []
    hlab = []
    for (p,col,pop) in zip(profiles,cols,pops)
        N = 0.
        if !isnothing(p)
            N = IBSpector.Spectra.Nt(t, p)
        end
        X[r,c] = N
        X[c,r] = N
        c += 1
        if c > n
            push!(hcol, col[1])
            push!(hlab, pop[1])
            r += 1
            c = r + 1
        end
    end
    push!(hcol, cols[end][2])
    push!(hlab, pops[end][2])
    return X, hcol, hlab
end

function loadslice(t, cols, pops, profiles, out_path)
    if !isfile(joinpath(out_path, "tsl$t"))
        X, hcol, hlab = tslice(t, cols, pops, profiles)
        serialize(joinpath(out_path, "tsl$t"), (X, hcol, hlab))
    else
        X, hcol, hlab = deserialize(joinpath(out_path, "tsl$t"))
    end
    return X, hcol, hlab
end

# Contact map with the lower triangle from slice tlo and the upper triangle
# from slice tup, drawn as in figures/structime.jl (permuted order, white band
# along the diagonal, colour strips and population codes), without the marker
# arrows and the gap before PEL.
function plot_cmap(ax_, tlo, tup, vmin, vmax, cols, pops, profiles, out_path)
    Xlo, hcol, hlab = loadslice(tlo, cols, pops, profiles, out_path)   # lower triangle
    Xup, _, _       = loadslice(tup, cols, pops, profiles, out_path)   # upper triangle
    # permute rows to get central americans at the end for better visibility
    perm = [115:length(hcol); 1:60; 85:114; 61:84]
    Xlo = Xlo[perm, perm]
    Xup = Xup[perm, perm]
    hcol = hcol[perm]
    hlab = hlab[perm]
    L_ = log.(Xlo)
    U_ = log.(Xup)
    L_[L_ .== -Inf] .= minimum(L_[L_ .> -Inf])
    U_[U_ .== -Inf] .= minimum(U_[U_ .> -Inf])

    n = size(U_, 1)
    PAD = 12    # margin holding the population colour strips
    STRIP = 8   # thickness of the colour strips
    GAP = 2     # white space between the colour strips and the map

    # No data is dropped: the white band along the diagonal is made of the
    # (meaningless) diagonal cells plus inserted blank space, got by pushing the
    # columns of the upper triangle two cells to the right.
    ncol = n + 2
    OFF = (ncol - n) ÷ 2   # centers the compact grid, and with it the two hypotenuses
    nrow = n + OFF
    M = fill(NaN, nrow+PAD, ncol+PAD)
    for i in 1:n, j in 1:n
        if j > i
            M[i+PAD, j+2+PAD] = U_[i, j]
        elseif j < i
            M[i+OFF+PAD, j+OFF+PAD] = L_[i, j]
        end
    end

    im = ax_.pcolormesh(M, cmap="Reds_r", edgecolors="none", vmin=vmin, vmax=vmax)
    ax_.invert_yaxis()
    ax_.set_aspect("equal")
    ax_.set_xticks([])
    ax_.set_yticks([])

    # Population colour strips: top and right for the upper triangle, bottom and
    # left for the lower one. Each triangle thus reads against its own pair of
    # strips.
    mpatches = matplotlib.patches
    for (i, color) in enumerate(hcol)
        ax_.add_patch(mpatches.Rectangle((i+2+PAD-1, PAD-GAP), 1, -STRIP;
                                         facecolor=color, edgecolor="none"))
        ax_.add_patch(mpatches.Rectangle((PAD-GAP, i+OFF+PAD-1), -STRIP, 1;
                                         facecolor=color, edgecolor="none"))
        ax_.add_patch(mpatches.Rectangle((i+OFF+PAD-1, nrow+PAD+GAP), 1, STRIP;
                                         facecolor=color, edgecolor="none"))
        ax_.add_patch(mpatches.Rectangle((ncol+PAD+GAP, i+PAD-1), STRIP, 1;
                                         facecolor=color, edgecolor="none"))
    end

    # Three-letter population code next to each colour patch of the y axis
    i = 1
    while i <= n
        j = i
        while j < n && hlab[j+1] == hlab[i]
            j += 1
        end
        yc = (i + j) / 2 + PAD + OFF - 0.5
        ax_.text(PAD - GAP - STRIP - 1.5, yc, string(hlab[i]);
                 ha="right", va="center", fontsize=5)
        i = j + 1
    end

    # Which slice is where: outside the map, on the side of its own triangle
    ax_.text(PAD + OFF + 0.5, PAD - GAP - STRIP - 1.5, "t = $tup generations";
             ha="left", va="bottom")
    ax_.text(PAD + ncol - 0.5, nrow + PAD + GAP + STRIP + 1.5, "t = $tlo generations";
             ha="right", va="top")

    ax_.set_xlim(PAD - GAP - STRIP - 12, ncol + PAD + GAP + STRIP)
    ax_.set_ylim(nrow + PAD + GAP + STRIP, 0)
    for s in ("top", "right", "bottom", "left")
        ax_.spines[s].set_visible(false)
    end
    return im
end

if !isfile(joinpath(out_path, "profiles"))
    profiles = getprofiles(ids, pops, out_path)
    serialize(joinpath(out_path, "profiles"), profiles)
else
    profiles = deserialize(joinpath(out_path, "profiles"))
end

tus = deserialize("/project/minus3-simulation-data/fit-modern-40on/TSI/result-jNA20502")
itt = findfirst(==(("TSI","TSI")), pops)
tustus = deserialize(joinpath(out_path, pops[itt][1], ids[itt][1], "result-j$(ids[itt][1])$(ids[itt][2])"))
coltus = cols[itt][1]
itj = findfirst(==(("TSI","JPT")), pops)
tusjpt = deserialize(joinpath(out_path, pops[itj][1], ids[itj][1], "result-j$(ids[itj][1])$(ids[itj][2])"))
coljpt = cols[itj][2]
ita = findfirst(==(("TSI","ACB")), pops)
tusacb = deserialize(joinpath(out_path, pops[ita][1], ids[ita][1], "result-j$(ids[ita][1])$(ids[ita][2])"))
colacb = cols[ita][2]
ftus = compare_models(tus.fits)
ftustus = compare_models(tustus.fits)
ftusjpt = compare_models(tusjpt.fits)
ftusacb = compare_models(tusacb.fits)

# Two subfigures, so that the maps row gets its own (tighter) horizontal spacing
fig = figure(figsize=(8, 6.2))
sfig = fig.subfigures(2, 1, height_ratios=[1, 1.6], hspace=0, facecolor="none")
axtop = sfig[1].subplots(1, 2, gridspec_kw=Dict("wspace"=>0.3))
axbot = sfig[2].subplots(1, 2, gridspec_kw=Dict("wspace"=>0.02))
ax = [axtop[1] axtop[2]; axbot[1] axbot[2]]

plot_demography(ftus, ax[1,1]; g, max_t = 2e8, color=coltus, alphapatch=0, label="natural TSI", alpha=0.2)
plot_demography(ftustus, ax[1,1]; g, max_t = 2e8, color=coltus, alphapatch=0, label="synthetic TSI")
plot_demography(ftusjpt, ax[1,1]; g, max_t = 2e8, color=coljpt, alphapatch=0, label="synthetic TSI-JPT")
plot_demography(ftusacb, ax[1,1]; g, max_t = 2e8, color=colacb, alphapatch=0, label="synthetic TSI-ACB")
ax[1,1].set_xlim(g, g*1e6)
ax[1,1].set_ylim(1e1, 1e8)
ax[1,1].set_xscale("log")
ax[1,1].set_yscale("log")
ax[1,1].set_ylabel(L"N_e(t)")
ax[1,1].set_xlabel("time (generations in the past)")
ax[1,1].legend(loc=(0.55,0), frameon=false, fontsize=5)
ax[1,1].spines.top.set_visible(false)
ax[1,1].spines.right.set_visible(false)

segtusjpt = panel[itj, :intervallengths]
h = adapt_histogram(segtusjpt; nbins=100)
x, y = xy(h)
ax[1,2].scatter(x, y; color=coljpt, s=4, label="TSI-JPT")
x, _ = xy(tusjpt.h_obs)
y = mldsmcp(x, tusjpt.h_obs.edges[1], mu, rho, tusjpt.fits[1].para) ./ diff(tusjpt.h_obs.edges[1])
ax[1,2].plot(x, y; color="black", ls="--", lw=0.5, label="constant N fit")
ax[1,2].spines.top.set_visible(false)
ax[1,2].spines.right.set_visible(false)
ax[1,2].set_xscale("log")
ax[1,2].set_yscale("log")
ax[1,2].set_xlabel("IBS length (bp)")
ax[1,2].set_ylabel("density of counts")
ax[1,2].legend(loc="lower left", frameon=false)

ts = [1500, 10_000, 70_000, 200_000]
ax[1,1].vlines(ts .* g, 1e1, 1e8; color="gray", ls="--", lw=0.5)
for t in ts
    ax[1,1].text(t * g, 1, "t = $t"; transform=ax[1,1].get_xaxis_transform(),
                 ha="left", va="bottom", rotation=30, rotation_mode="anchor")
end

# Common colour scale across all slices
vmin = Inf
vmax = -Inf
for t in ts
    X, _, _ = loadslice(t, cols, pops, profiles, out_path)
    X_ = log.(X)
    finite_vals = X_[isfinite.(X_)]
    if !isempty(finite_vals)
        global vmin = min(vmin, minimum(finite_vals))
        global vmax = max(vmax, maximum(finite_vals))
    end
end

im = plot_cmap(ax[2,1], ts[1], ts[2], vmin, vmax, cols, pops, profiles, out_path)
plot_cmap(ax[2,2], ts[3], ts[4], vmin, vmax, cols, pops, profiles, out_path)

# Colorbar glued to the right map
cax = ax[2,2].inset_axes([1.03, 0.25, 0.03, 0.5])
cbar = colorbar(im, cax=cax)
labeled_ticks = log.([1e4,1e5,1e6])
labeled_labels = [L"10^4",L"10^5",L"10^6"]
cbar.set_ticks(labeled_ticks, labels=labeled_labels)
cbar.outline.set_visible(false)
cbar.set_label(L"$N_e$", rotation=0, labelpad=7)

for (a, l, x, y) in ((ax[1,1], "a", -0.15, 1.15), (ax[1,2], "b", -0.15, 1.15),
                     (ax[2,1], "c", 0.03, 1.02), (ax[2,2], "d", 0.03, 1.02))
    a.text(x, y, l, transform=a.transAxes, fontweight="bold",
           va="top", ha="left", fontsize=10)
end

savefig("structime-supp.pdf", bbox_inches = "tight")
close()
