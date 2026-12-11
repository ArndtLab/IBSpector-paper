project = "/project/minus3-simulation/code/fit-and-plot"

Base.set_active_project(project)
using PyPlot, PyCall
using StatsBase, HistogramBinnings
using DataFrames, Arrow, CSV
using IBSpector
using LinearAlgebra
using PopSim
using Serialization
using Random
using Printf
using Logging

include("../DemoPlots.jl")
using .DemoPlots

rcParams = PyPlot.PyDict(PyPlot.matplotlib."rcParams")
rcParams["font.size"] = 7

panel = DataFrame(Arrow.Table("/project/HetDisterPublication/human/hetDister_human_panel_Pass.arrow"));
out_path = "/project/minus3-simulation-data/fit-modern-40on"
mu = 1.25e-8
rho = 1e-8
g = 29

TPAST = 70000   # generations in the past for the all-individuals panel

cols = []
pops = []
ids = []
popnames = []
suppop = []
super = []
for df in groupby(panel, :super_pop)
    for df_ in groupby(df, :pop)
        append!(cols, df_[:,:PopulationColor])
        append!(pops, df_[:,:pop])
        append!(ids, df_[:,:sample])
        append!(popnames, df_[:,:PopulationShort])
        append!(suppop, df_[:,:super_pop])

        push!(super, df_[1,:super_pop])
    end
end

# Ne (+ CI) at time t (generations in the past) for every individual, grouped by
# population. t = 0 gives the most recent epoch, i.e. get_para(f)[end]. The CI
# is taken on the epoch containing t, as in row_ci_data of structime.jl.
function get_lastn(ids, pops, out_path; t=0)
    tbc = 0
    sizes = []
    tmp = []
    prevpop = pops[1]
    for (id,pop) in zip(ids,pops)
        if pop != prevpop
            push!(sizes, tmp)
            tmp = []
            prevpop = pop
        end
        path = joinpath(out_path, pop, "result-j$id")
        if !isfile(path)
            tbc += 1
            continue
        end
        res = deserialize(path)
        logger = ConsoleLogger(stdout, Logging.Error)
        f = with_logger(logger) do
            compare_models(res.fits)
        end
        p = get_para(f)
        pnt = 1
        while pnt < length(p)÷2 && IBSpector.Spectra.getts(p, pnt+1) <= t
            pnt += 1
        end
        n = IBSpector.Spectra.getns(p, pnt)
        un = IBSpector.Spectra.getns(f.opt.ci_high, pnt)
        ln = IBSpector.Spectra.getns(f.opt.ci_low, pnt)
        push!(tmp, (n,un,ln,id))
    end
    push!(sizes, tmp)
    println("To be computed: $tbc")
    return sizes
end

function load_sizes(ids, pops, out_path; t=0)
    cache = t == 0 ? joinpath(out_path, "rank-last") : joinpath(out_path, "rank-last-t$t")
    if !isfile(cache)
        sizes = get_lastn(ids, pops, out_path; t)
        serialize(cache, sizes)
    else
        sizes = deserialize(cache)
    end
    return sizes
end

# Build a (pop => (color, popname)) lookup, one entry per population.
poplabel = Dict{Any,Any}()
for (p, c, n) in zip(pops, cols, popnames)
    poplabel[p] = (c, n)
end

# Rank plot of the individuals whose superpopulation is in `sups`, coloured and
# labelled by population (same style as rank-last-sas-amr.jl). The positions of
# the 10 largest jumps in the ranking, with their scores and position/total (in %),
# are appended to rank-last.txt under `panelname`.
function plot_rank(ax, sizes, pops, suppop, poplabel, sups; panelname, ylabel, ncol=7, legend=true)
    Ns = []
    uns = []
    lns = []
    pcols = []
    pnames = []
    order = String[]   # legend order: populations as they appear in the panel
    for (tmp, pop, s) in zip(sizes, unique(pops), suppop)
        s in sups || continue
        col, name = poplabel[pop]
        push!(order, string(name))
        for (n,un,ln,id) in tmp
            push!(Ns, n)
            push!(uns, un)
            push!(lns, ln)
            push!(pcols, col)
            push!(pnames, name)
        end
    end

    I = sortperm(Ns)
    Ns = Ns[I]
    uns = uns[I]
    lns = lns[I]
    pcols = pcols[I]
    pnames = pnames[I]

    deltas = diff(Ns) ./ sqrt.((uns .- Ns)[1:end-1].^2 .+ (Ns .- lns)[2:end].^2)
    jump = []
    scores = []
    for _ in 1:10
        a = argmax(deltas)
        push!(jump, a)
        push!(scores, deltas[a])
        deltas[a] = -Inf
    end
    total = length(Ns)
    open("rank-last.txt", "a") do io
        println(io, "Panel: $panelname")
        println(io, "total: $total")
        @printf(io, "%8s %10s %10s\n", "position", "score", "percent")
        for (a, sc) in zip(jump, scores)
            @printf(io, "%8d %10.3f %9.2f%%\n", a, sc, 100 * a / total)
        end
        println(io, "\n")
    end

    le = Ns .- lns
    ue = uns .- Ns

    seen = Set{String}()
    for (xi,yi,li,ui,ci,ni) in zip(eachindex(Ns), Ns, le, ue, pcols, pnames)
        name_str = string(ni)
        label = name_str in seen ? nothing : name_str
        push!(seen, name_str)
        ax.errorbar(xi, yi; yerr=[[li], [ui]], color=ci, fmt="o", elinewidth=0.2, ms=0.5, label=label)
    end

    ax.set_yscale("log")
    ax.set_ylim(1e1, 1e8)
    ax.set_xlim(0, length(Ns)+1)
    ax.set_ylabel(ylabel)
    ax.set_xlabel("rank")
    ax.spines["top"].set_visible(false)
    ax.spines["right"].set_visible(false)
    legend || return
    h, l = ax.get_legend_handles_labels()
    I = [findfirst(==(o), l) for o in order if o in l]
    ax.legend(h[I], l[I]; loc="upper left", frameon=false, ncol=ncol, columnspacing=1.0,
              handletextpad=0.2, borderaxespad=0)
end

function plot_ranks(sizes, sizes_t, t, pops, suppop, poplabel)
    rm("rank-last.txt", force=true)
    fig = figure(figsize=(8,11))
    gs = matplotlib.gridspec.GridSpec(6, 1, hspace=0.45, figure=fig)

    for (j, sup, letter) in zip(1:5, ("EUR", "EAS", "AFR", "AMR", "SAS"), ("a", "b", "c", "d", "e"))
        ax = fig.add_subplot(gs[j, 1])
        plot_rank(ax, sizes, pops, suppop, poplabel, (sup,); panelname=sup,
                  ylabel="most recent " * L"N_e")
        ax.text(-0.08, 1.02, letter, transform=ax.transAxes, fontweight="bold",
                va="top", ha="left", fontsize=10)
    end

    ax = fig.add_subplot(gs[6, 1])
    plot_rank(ax, sizes_t, pops, suppop, poplabel, unique(suppop); panelname="all, t = $t",
              ylabel=L"N_e" * " at t = $t", legend=false)
    ax.text(-0.08, 1.02, "f", transform=ax.transAxes, fontweight="bold",
            va="top", ha="left", fontsize=10)

    fig.align_ylabels()
    fig.savefig("rank-last.pdf", bbox_inches = "tight")
    close(fig)
end

sizes = load_sizes(ids, pops, out_path)
sizes_t = load_sizes(ids, pops, out_path; t=TPAST)

plot_ranks(sizes, sizes_t, TPAST, pops, super, poplabel)
