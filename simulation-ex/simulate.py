import msprime as msp
import numpy as np

ts = np.loadtxt("times.tsv", delimiter="\t", skiprows=1)
sz = np.loadtxt("sizes.tsv", delimiter="\t", skiprows=1)
pars = np.loadtxt("params.tsv", delimiter="\t", skiprows=1)
length, mu, rho, se = pars
se = int(se)

## Simulate eu-like population
demography = msp.Demography()
demography.add_population(name="A", initial_size=sz[0])
for i in range(1,len(sz)):
    demography.add_population_parameters_change(time=ts[i], initial_size=sz[i], population="A")
ts = msp.sim_ancestry(samples={"A": 1}, demography=demography,
    recombination_rate=rho,
    sequence_length=length,
    random_seed=se,
    model=msp.SMCK(1),
    record_full_arg=True
)
# mutation seed differs from the ancestry seed (replicates 1-100 used se for both)
mut = msp.sim_mutations(ts, rate=mu, random_seed=se + 1000000)
poss = [var.position for var in mut.variants() if var.genotypes[0] != var.genotypes[1]]
poss.append(length)
poss.insert(0, 0)
ibd = ts.ibd_segments(within=[0,1], store_segments=True)
times = [ts.nodes()[i.node].time for i in ibd[(0,1)]]
segs = np.diff(poss)
times = np.array(times)
np.savetxt("times"+str(se)+".tsv", times, delimiter="\t")
# genealogy along the genome: left, right, TMRCA of each IBD segment (same order as times)
np.savetxt("ibd"+str(se)+".tsv", np.column_stack((ibd[(0,1)].left, ibd[(0,1)].right, times)),
    fmt=["%d", "%d", "%.8g"], delimiter="\t")
np.savetxt("segs"+str(se)+".tsv", segs, delimiter="\t")
