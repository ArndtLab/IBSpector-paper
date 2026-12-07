project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using DataFrames, Arrow
using Statistics, StatsBase, MultivariateStats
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

ROW1 = 65
ROW2 = 75

cols = []
pops = []
ids = []
popnames = []
supops = []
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
    push!(supops, (metapanel[i1,:super_pop], metapanel[i2,:super_pop]))
end

# Population code -> (color, short name) lookup, used to label/color the
# rank-plot points by population (same pattern as `poplabel` in
# rank-last-sas-amr.jl).
poplabelcode = Dict{Any,Any}()
for r in eachrow(metapanel)
    poplabelcode[r.pop] = (r.PopulationColor, r.PopulationShort)
end

# Population code -> superpopulation, used to cut the EAS vs AMR block (panel c).
supofpop = Dict(r.pop => r.super_pop for r in eachrow(metapanel))

# Superpopulation -> the population colours it comprises, in panel order. Feeds
# the multi-colour swatches of the legends under the rank-plot histograms.
supcolors = Dict{Any,Vector{Any}}()
for (col, sup) in zip(cols, supops)
    for k in 1:2
        v = get!(supcolors, sup[k], [])
        col[k] in v || push!(v, col[k])
    end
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

# For a single row R (1-based index into the same n individuals implicit in
# ids/pops/cols), gather the point-estimate and CI-bound Ne at time t for
# every partner column, by re-deriving the (r,c) triangular position of each
# pair the same way tslice does, and re-deserializing only the relevant
# pairwise fits (does not touch the `profiles`/tslice cache).
# missing/filtered pairs get N/N_low/N_high set to 0 rather than being
# dropped, so every partner still gets a plotted point.
function row_ci_data(R, t, ids, pops, cols, supops, out_path)
    n = Int((1 + sqrt(1 + 8length(ids))) ÷ 2)
    Ns = Float64[]
    Nlows = Float64[]
    Nhighs = Float64[]
    pcols = []
    pcodes = []
    psups = []
    r = 1
    c = 2
    for k in eachindex(ids)
        if r == R || c == R
            id, pop, col, sup = ids[k], pops[k], cols[k], supops[k]
            partner_col = r == R ? col[2] : col[1]
            partner_pop = r == R ? pop[2] : pop[1]
            partner_sup = r == R ? sup[2] : sup[1]
            N = 0.0
            Nlow = 0.0
            Nhigh = 0.0
            path = joinpath(out_path, pop[1], id[1], "result-j$(id[1])$(id[2])")
            if isfile(path)
                res = deserialize(path)
                logger = ConsoleLogger(stdout, Logging.Error)
                f = with_logger(logger) do
                    compare_models(res.fits)
                end
                p = get_para(f)
                N = IBSpector.Spectra.Nt(t, p)
                pnt = 1
                while pnt < length(p)÷2 && IBSpector.Spectra.getts(p, pnt+1) <= t
                    pnt += 1
                end
                Nlow = IBSpector.Spectra.getns(f.opt.ci_low, pnt)
                Nhigh = IBSpector.Spectra.getns(f.opt.ci_high, pnt)
            end
            push!(Ns, N)
            push!(Nlows, Nlow)
            push!(Nhighs, Nhigh)
            push!(pcols, partner_col)
            push!(pcodes, partner_pop)
            push!(psups, partner_sup)
        end
        c += 1
        if c > n
            r += 1
            c = r + 1
        end
    end
    return Ns, Nlows, Nhighs, pcols, pcodes, psups
end

# The sample id of individual R (1-based row/col index into the same n
# individuals implicit in ids/pops/cols), using the same (r,c) triangular
# bookkeeping as row_ci_data/tslice.
function individual_id(R, ids)
    n = Int((1 + sqrt(1 + 8length(ids))) ÷ 2)
    r = 1
    c = 2
    for k in eachindex(ids)
        if r == R
            return ids[k][1]
        elseif c == R
            return ids[k][2]
        end
        c += 1
        if c > n
            r += 1
            c = r + 1
        end
    end
    return nothing
end

# Rank plot of pairwise Ne (+ CI) at time t for one row of the contact map,
# following the same errorbar/rank/legend pattern as rank-last-sas-amr.jl.
function plot_row_rank(ax, R, t, ids, pops, cols, supops, out_path, poplabelcode, supcolors)
    Ns, Nlows, Nhighs, pcols, pcodes, psups = row_ci_data(R, t, ids, pops, cols, supops, out_path)
    id = individual_id(R, ids)

    I = sortperm(Ns)
    Ns = Ns[I]
    Nlows = Nlows[I]
    Nhighs = Nhighs[I]
    pcols = pcols[I]
    pcodes = pcodes[I]
    psups = psups[I]

    @assert all(Ns .>= 0)
    @assert all(Nlows .>= 0)
    @assert all(Nhighs .>= 0)
    @assert all(Nlows .<= Ns)
    @assert all(Nhighs .>= Ns)
    le = Ns .- Nlows
    ue = Nhighs .- Ns

    seen = Set{String}()
    for (xi, yi, li, ui, ci, popcode) in zip(eachindex(Ns), Ns, le, ue, pcols, pcodes)
        _, name = get(poplabelcode, popcode, (ci, string(popcode)))
        name_str = string(name)
        label = name_str in seen ? nothing : name_str
        push!(seen, name_str)
        ax.errorbar(xi, yi; yerr=[[li], [ui]], color=ci, fmt="o", elinewidth=0.2, ms=1.5, label=label)
    end

    ax.set_yscale("log")
    ax.set_ylim(1e1, 2e8)
    ax.set_xlim(0, length(Ns)+1)
    # ax.set_xlabel("rank")
    ax.set_ylabel(L"N_e" * " at t=$t")
    ax.set_title("all vs $(pops[R][2]) $id", fontdict=Dict("fontsize"=>7), loc="left")
    ax.spines["top"].set_visible(false)
    ax.spines["right"].set_visible(false)

    plot_row_hist(ax, Ns, pcols, psups, supcolors)
end

# Small two-column legend glued under a rank-plot histogram: one entry per
# superpopulation, labelled by its name next to a square swatch vertically
# split into the population colours that superpopulation comprises. Laid out
# with offsetboxes so the swatch stays square (its size is in points) whatever
# the axes shape.
function hist_legend(hax, sups, supcolors; sw=5, fontsize=5)
    ob = pyimport("matplotlib.offsetbox")
    mpatches = matplotlib.patches
    rows = []
    for s in sups
        colors = get(supcolors, s, [])
        isempty(colors) && continue
        da = ob.DrawingArea(sw, sw, 0, 0)
        w = sw / length(colors)
        for (k, color) in enumerate(colors)
            da.add_artist(mpatches.Rectangle(((k-1)*w, 0), w, sw;
                                             facecolor=color, edgecolor="none"))
        end
        txt = ob.TextArea(string(s), textprops=Dict("fontsize"=>fontsize))
        push!(rows, ob.HPacker(children=[da, txt], align="center", pad=0, sep=2))
    end
    isempty(rows) && return nothing
    # Two columns, filled top-down: the first takes the ceiling half.
    nleft = cld(length(rows), 2)
    columns = [ob.VPacker(children=rows[1:nleft], align="left", pad=0, sep=1)]
    if nleft < length(rows)
        push!(columns, ob.VPacker(children=rows[nleft+1:end], align="left", pad=0, sep=1))
    end
    box = ob.HPacker(children=columns, align="top", pad=0, sep=6)
    anchored = ob.AnchoredOffsetbox("upper left"; child=box, pad=0, borderpad=0,
                                    frameon=false, bbox_to_anchor=(0.0, -0.02),
                                    bbox_transform=hax.transAxes)
    hax.add_artist(anchored)
    return anchored
end

# Stacked histogram of the rank-plot values, drawn in a narrow inset glued to
# the right border of the rank plot and sharing its (log) value axis. 6 bins,
# log-spaced between the smallest and largest positive central value; within a
# bin the bar is split into segments whose widths are the counts per
# population, coloured like the corresponding rank-plot points.
function plot_row_hist(ax, Ns, pcols, psups, supcolors; nbins=6)
    hax = ax.inset_axes([1.005, 0.0, 0.15, 1.0])
    hax.set_yscale("log")
    hax.set_ylim(ax.get_ylim())

    keep = Ns .> 0
    if any(keep)
        v = Ns[keep]
        c = pcols[keep]
        sp = psups[keep]
        lo, hi = minimum(v), maximum(v)*1.5
        edges = lo < hi ? 10 .^ range(log10(lo), log10(hi); length=nbins+1) :
                          collect(range(lo, lo; length=nbins+1))
        maxcount = 0
        firstsel = falses(length(v))
        mpatches = matplotlib.patches
        for b in 1:nbins
            e0, e1 = edges[b], edges[b+1]
            sel = b == nbins ? (v .>= e0) .& (v .<= e1) : (v .>= e0) .& (v .< e1)
            b == 1 && (firstsel = sel)
            cb = c[sel]
            maxcount = max(maxcount, length(cb))
            left = 0
            for color in unique(cb)
                k = count(==(color), cb)
                hax.add_patch(mpatches.Rectangle((left, e0), k, e1 - e0;
                                                 facecolor=color, edgecolor="none"))
                left += k
            end
        end
        hax.set_xlim(0, max(maxcount, 1) * 1.02)

        # Which superpopulations sit in the lowest bin, in the order the bar
        # segments are stacked.
        firstsups = []
        for s in sp[firstsel]
            s in firstsups || push!(firstsups, s)
        end
        hist_legend(hax, firstsups, supcolors)
    end

    hax.set_xticks([])
    hax.set_yticks([])
    for s in ("top", "right", "bottom", "left")
        hax.spines[s].set_visible(false)
    end
    return hax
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

fig, axd = matplotlib.pyplot.subplot_mosaic(
     [["demo", "demo", "cmap", "cmap", "cmap", "cmap"],
     ["sub", "sub", "cmap", "cmap", "cmap", "cmap"],
     ["rank1", "rank1", "rank1", "rank1", "rank1", "."],
     ["rank2", "rank2", "rank2", "rank2", "rank2", "."]];
    figsize=(8, 7),
    gridspec_kw=Dict(
        "wspace"=>0.35,
        "hspace"=>0.45,
        "height_ratios"=>[2.2,2.6,1,1],
        "width_ratios"=>[1,1,1,1,1,5*0.15])
)

plot_demography(ftus, axd["demo"]; g, max_t = 2e8, color=coltus, alphapatch=0, label="natural TSI", alpha=0.2)
plot_demography(ftustus, axd["demo"]; g, max_t = 2e8, color=coltus, alphapatch=0, label="synthetic TSI")
plot_demography(ftusjpt, axd["demo"]; g, max_t = 2e8, color=coljpt, alphapatch=0, label="synthetic TSI-JPT")
plot_demography(ftusacb, axd["demo"]; g, max_t = 2e8, color=colacb, alphapatch=0, label="synthetic TSI-ACB")
axd["demo"].set_xlim(g, g*1e6)
axd["demo"].set_ylim(1e1, 1e8)
axd["demo"].set_xscale("log")
axd["demo"].set_yscale("log")
axd["demo"].set_ylabel(L"N_e(t)")
axd["demo"].set_xlabel("time (generations in the past)")
axd["demo"].legend(loc=(0.55,0), frameon=false, fontsize=5)
axd["demo"].spines.top.set_visible(false)
axd["demo"].spines.right.set_visible(false)
axd["demo"].text(-0.25, 1.1, "a", transform=axd["demo"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

ts = [10, 650]
axd["demo"].vlines(ts .* g, 1e1, 1e8; color="gray", ls="--", lw=0.5)
for t in ts
    axd["demo"].text(t * g, 1, "t = $t"; transform=axd["demo"].get_xaxis_transform(),
                     ha="center", va="bottom")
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

# Single contact map: lower triangle from the first time slice, upper triangle
# from the second one. First pass: common colour scale across both slices.
vmin = Inf
vmax = -Inf
for t in ts
    if !isfile(joinpath(out_path, "tsl$t"))
        X, hcol, hlab = tslice(t, cols, pops, profiles)
        serialize(joinpath(out_path, "tsl$t"), (X, hcol, hlab))
    else
        X, hcol, hlab = deserialize(joinpath(out_path, "tsl$t"))
    end
    X_ = log.(X)
    finite_vals = X_[isfinite.(X_)]
    if !isempty(finite_vals)
        global vmin = min(vmin, minimum(finite_vals))
        global vmax = max(vmax, maximum(finite_vals))
    end
end

let ax_ = axd["cmap"]
    Xlo, hcol, hlab = loadslice(ts[1], cols, pops, profiles, out_path)   # lower triangle
    Xup, _, _       = loadslice(ts[2], cols, pops, profiles, out_path)   # upper triangle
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
    # The rows feeding the rank plots are not singled out inside the map any
    # more: both triangles are drawn on the same compact 1:n grid, and the two
    # columns are pointed at by the marker arrows added further down.
    highlight_rows = (findfirst(perm .== ROW1), findfirst(perm .== ROW2))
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

    # Panel c: the EAS (rows) vs AMR (columns) block of the upper triangle, cut
    # out and redrawn on its own; outlined in light grey in the big map.
    ieas = findall(h -> supofpop[h] == "EAS", hlab)
    iamr = findall(h -> supofpop[h] == "AMR", hlab)
    @assert ieas == ieas[1]:ieas[end] && iamr == iamr[1]:iamr[end] && ieas[end] < iamr[1]
    ax_.add_patch(mpatches.Rectangle((iamr[1]+2+PAD-1, ieas[1]+PAD-1), length(iamr), length(ieas);
                                     facecolor="none", edgecolor="lightgrey", lw=0.5))
    let axs = axd["sub"], S = U_[ieas, iamr], SSTRIP = 2, SGAP = 0.5
        nr, nc = size(S)
        axs.pcolormesh(collect(0:nc), collect(0:nr), S, cmap="Reds_r", edgecolors="none",
                       vmin=vmin, vmax=vmax)
        axs.invert_yaxis()
        axs.set_aspect("equal")
        axs.set_xticks([])
        axs.set_yticks([])
        for (k, i) in enumerate(ieas)
            axs.add_patch(mpatches.Rectangle((-SGAP, k-1), -SSTRIP, 1;
                                             facecolor=hcol[i], edgecolor="none"))
        end
        for (k, j) in enumerate(iamr)
            axs.add_patch(mpatches.Rectangle((k-1, -SGAP), 1, -SSTRIP;
                                             facecolor=hcol[j], edgecolor="none"))
        end
        # Thin line separating the CLM and PEL columns
        iclm = findall(==("CLM"), hlab[iamr])
        ipel = findall(==("PEL"), hlab[iamr])
        @assert iclm[end] + 1 == ipel[1]
        axs.vlines(iclm[end], 0, nr; color="lightgrey", lw=0.5)
        # Three-letter codes: left of the row strip, above the column strip
        for (idx, isrow) in ((ieas, true), (iamr, false))
            labs = hlab[idx]
            a = 1
            while a <= length(labs)
                b = a
                while b < length(labs) && labs[b+1] == labs[a]
                    b += 1
                end
                pc = (a + b) / 2 - 0.5
                if isrow
                    axs.text(-SGAP - SSTRIP - 0.5, pc, string(labs[a]);
                             ha="right", va="center", fontsize=5)
                else
                    axs.text(pc, -SGAP - SSTRIP - 0.5, string(labs[a]);
                             ha="center", va="bottom", fontsize=5)
                end
                a = b + 1
            end
        end
        axs.text(nc, nr + 0.5, "t = $(ts[2])"; ha="right", va="top")
        axs.set_xlim(-SGAP - SSTRIP - 5, nc)
        axs.set_ylim(nr + 3, -SGAP - SSTRIP - 10)
        for s in ("top", "right", "bottom", "left")
            axs.spines[s].set_visible(false)
        end
        axs.text(0.0, -SGAP - SSTRIP - 0.5, "c", transform=axs.get_yaxis_transform(), fontweight="bold",
                 va="bottom", ha="left", fontsize=10)
    end

    # The two columns feeding the rank plots are marked by a small black arrow
    # on each of the strips of the upper triangle: pointing down at the column
    # on the top strip
    ARROW = 6   # length of the marker arrows
    arrowprops = Dict("arrowstyle"=>"-|>", "color"=>"black", "lw"=>1,
                      "shrinkA"=>0, "shrinkB"=>0, "mutation_scale"=>7)
    for R in highlight_rows
        xc = R + 2 + PAD - 0.5
        ax_.annotate("", xy=(xc, PAD-GAP-STRIP-0.5), xytext=(xc, PAD-GAP-STRIP-0.5-ARROW),
                     arrowprops=arrowprops)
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
    ax_.text(PAD + OFF + 0.5, PAD - GAP - STRIP - 1.5, "t = $(ts[2]) generations";
             ha="left", va="bottom")
    ax_.text(PAD + ncol - 0.5,nrow + PAD + GAP + STRIP + 1.5, "t = $(ts[1]) generations";
             ha="right", va="top")

    ax_.set_xlim(PAD - GAP - STRIP - 12, ncol + PAD + GAP + STRIP #= + ARROW + 1 =#)
    ax_.set_ylim(nrow + PAD + GAP + STRIP, -(ARROW + 1))
    for s in ("top", "right", "bottom", "left")
        ax_.spines[s].set_visible(false)
    end

    cbar = colorbar(im, ax=ax_, shrink=0.5)
    finite_vals = vcat(L_[isfinite.(L_)], U_[isfinite.(U_)])
    local_min = isempty(finite_vals) ? vmin : minimum(finite_vals)
    local_max = isempty(finite_vals) ? vmax : maximum(finite_vals)
    labeled_ticks = log.([1e4,1e5,1e6,1e7])
    labeled_labels = [L"10^4",L"10^5",L"10^6",L"10^7"]
    tick_label_dict = Dict(zip(labeled_ticks, labeled_labels))
    all_ticks = sort(unique(vcat([#= local_min, local_max =#], labeled_ticks)))
    all_labels = [get(tick_label_dict, t, "") for t in all_ticks]
    cbar.set_ticks(all_ticks, labels=all_labels)
    cbar.outline.set_visible(false)
    cbar.set_label(L"$N_e$", rotation=0, labelpad=7)
end

plot_row_rank(axd["rank1"], ROW1, ts[2], ids, pops, cols, supops, out_path, poplabelcode, supcolors)
plot_row_rank(axd["rank2"], ROW2, ts[2], ids, pops, cols, supops, out_path, poplabelcode, supcolors)
axd["rank1"].set_xticks(0:20:140, [])
axd["rank2"].set_xlabel("rank")

axd["cmap"].text(0.0, 1.0, "b", transform=axd["cmap"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)
axd["rank1"].text(-0.1, 1.4, "d", transform=axd["rank1"].transAxes, fontweight="bold", 
             va="top", ha="left", fontsize=10)

savefig("structime.pdf", bbox_inches = "tight")
close()