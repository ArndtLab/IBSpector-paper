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

function get_lastn(ids, pops, out_path)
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
        n = get_para(f)[end]
        un = f.opt.ci_high[end]
        ln = f.opt.ci_low[end]
        push!(tmp, (n,un,ln,id))
    end
    push!(sizes, tmp)
    println("To be computed: $tbc")
    return sizes
end

# Build a (pop => (color, popname)) lookup, one entry per population.
poplabel = Dict{Any,Any}()
for (p, c, n) in zip(pops, cols, popnames)
    poplabel[p] = (c, n)
end

function plot_sas_amr(sizes, pops, suppop, poplabel)
    fig = figure(figsize=(8,2.16))
    gs = matplotlib.gridspec.GridSpec(1, 2, wspace=0.25, figure=fig)

    for (j, sup, letter) in zip(1:2, ("SAS", "AMR"), ("a", "b"))
        ax = fig.add_subplot(gs[1, j])
        Ns = []
        uns = []
        lns = []
        pcols = []
        pnames = []
        for (tmp, pop, s) in zip(sizes, unique(pops), suppop)
            s != sup && continue
            col, name = poplabel[pop]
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
        ax.set_ylabel("most recent " * L"N_e")
        ax.set_xlabel("rank")
        ax.spines["top"].set_visible(false)
        ax.spines["right"].set_visible(false)
        ax.legend(loc="upper left", frameon=false)
        ax.text(-0.16, 1.02, letter, transform=ax.transAxes, fontweight="bold",
                va="top", ha="left", fontsize=10)
    end

    fig.align_ylabels()
    fig.savefig("rank-last-sas-amr.pdf", bbox_inches = "tight")
    close(fig)
end

if !isfile(out_path * "/rank-last")
     sizes = get_lastn(ids, pops, out_path)
     serialize(out_path * "/rank-last", sizes)
else
    sizes = deserialize(out_path * "/rank-last")
end

plot_sas_amr(sizes, pops, super, poplabel)
