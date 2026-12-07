# mu, rho, L, tn, simdir, reps; this also sets `project`, overridden below
include("/project/minus3-simulation/code/fit-and-plot/simulation-ex/params.jl")

project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot
using HistogramBinnings, StatsBase
using DataFrames, CSV
using IBSpector
using Random

TN = [L; tn]
seed = 1

function xy(h::HistogramBinnings.Histogram{T, 1, E}; mode = :density) where {T, E}
    hn = StatsBase.normalize(h; mode)
    return midpoints(h.edges[1]), hn.weights
end

rep = rand(Xoshiro(seed), 1:reps)
println("using replicate $rep of simulation-ex (seed $seed)")
ibs_segments = Int.(CSV.read(joinpath(simdir, "segs$rep.tsv"), DataFrame; delim="\t", header=0)[:,1])
h1 = Histogram(IBSpector.CustomEdgeVector(lo = 1, hi = 1_000_000, nbins = 800))
append!(h1, ibs_segments)

ed = h1.edges[1]
x = midpoints(ed)
TNf = float.(TN)
bag = IBSpector.IntegralArrays(IBSpector.timegrid(length(TNf) ÷ 2), length(x), x, ed, Val{length(TNf)})

# fusedsweep! leaves the density in bag.ys (mldsmcp! would give per-bin weights)
IBSpector.fusedsweep!(bag, mu, rho, TNf)
y_ = IBSpector.get_tmp(bag.ys, eltype(TNf))

xhn, y2 = xy(h1)
# Pass the bin EDGES: ibs_spectrum returns a survival function, and run-hn.py
# differences it across edges to get a density comparable to y2.
CSV.write("histogram.csv", DataFrame(lengths = ed))
run(pipeline(`hnenv/bin/python run-hn.py`))
yhn = CSV.read("hn_ibs_spectrum.csv", DataFrame; delim = ",", header=0)[:,1]

# The Harris formula is non-monotonic below ~100 bp (the original prescribes
# min_tract_length = 100), so the differenced density goes negative there.
# Log axes hide negatives silently, so flag those bins explicitly.
neg = findall(<=(0), yhn)
if !isempty(neg)
    println("HN model <= 0 in $(length(neg)) bins, lengths $(xhn[neg[1]]) .. $(xhn[neg[end]])")
end
yhn_pos = replace(x -> x <= 0 ? NaN : x, yhn)
yhn_pos *= L

function plot_input(TN, ax; max_t = 1e7, kwargs...)
    Ns = reverse(TN[2:2:end])
    Ts = [0; cumsum(reverse(TN[3:2:end-1]))]
    x_ = Float64[]
    y_ = Float64[]
    for i in eachindex(Ns[1:end-1])
        append!(x_, [Ts[i], Ts[i+1], Ts[i+1]])
        append!(y_, [Ns[i], Ns[i], Ns[i+1]])
    end
    append!(x_, [Ts[end], max_t])
    append!(y_, [Ns[end], Ns[end]])
    ax.plot(x_, y_; kwargs...)
end

fig = figure(figsize=(7,7))
gs = matplotlib.gridspec.GridSpec(2, 1, hspace=0.3, height_ratios=[1, 2.6], figure=fig)
gs_top = gs[1, 1].subgridspec(1, 3, width_ratios=[1, 2, 1])
gs_bottom = gs[2, 1].subgridspec(2, 2, hspace=0.3, wspace=0.3)

ax_demo = fig.add_subplot(gs_top[1, 2])
# top row IBSpector, bottom row HN; left spectrum, right residuals
ax = [fig.add_subplot(gs_bottom[1, 1]), fig.add_subplot(gs_bottom[2, 1]),
      fig.add_subplot(gs_bottom[1, 2]), fig.add_subplot(gs_bottom[2, 2])]

plot_input(TN, ax_demo; color="black")
ax_demo.set_xlim(1, 3e6)
ax_demo.set_ylim(1e3, 1e5)
ax_demo.set_xscale("log")
ax_demo.set_yscale("log")
ax_demo.set_xlabel("time (generations ago)")
ax_demo.set_ylabel(L"N_e(t)")

x, y1 = xy(h1)
ax[1].scatter(x, y1; s=4, label="simulation")
ax[1].plot(x, y_; color="tab:orange", label="IBSpector")
ax[1].set_xscale("log")
ax[1].set_yscale("log")
ax[1].set_ylabel("density of counts")
ax[1].legend(frameon=false)

ax[2].scatter(xhn, y2; s=4, label="simulation")
ax[2].plot(xhn, yhn_pos; color="tab:orange", label="HN")
if !isempty(neg)
    ax[2].scatter(xhn[neg], y2[neg]; s=25, marker="x", color="tab:red",
                  label="HN model "*L"<= 0")
end
ax[2].set_xscale("log")
ax[2].set_yscale("log")
ax[2].set_xlabel("IBS length (bp)")
ax[2].set_ylabel("density of counts")
ax[2].legend(frameon=false)

ax[3].scatter(x, (y1 .- y_) .* sqrt.(diff(ed)) ./ sqrt.(y_); s=3)
ax[3].set_xscale("log")
ax[3].set_ylabel("residuals z-score")

ax[4].scatter(xhn, (y2 .- yhn_pos) .* sqrt.(diff(ed)) ./ sqrt.(yhn_pos); s=3)
ax[4].set_xscale("log")
ax[4].set_xlabel("IBS length (bp)")
ax[4].set_ylabel("residuals z-score")

for a in [ax_demo; ax]
    a.spines.top.set_visible(false)
    a.spines.right.set_visible(false)
end

savefig("residuals-hn.pdf", bbox_inches="tight")
close()