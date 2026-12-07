import msprime as msp
import numpy as np

ts = np.loadtxt("times.tsv", delimiter="\t", skiprows=1)
sz = np.loadtxt("sizes.tsv", delimiter="\t", skiprows=1)
pars = np.loadtxt("params.tsv", delimiter="\t", skiprows=1)
L, mu, rho, se, reps = pars
se = int(se)
reps = int(reps)

chunk = 3e9

demography = msp.Demography()
demography.add_population(name="A", initial_size=sz[0])
for i in range(1,len(sz)):
    t = ts[i]
    n = sz[i]
    demography.add_population_parameters_change(time=t, initial_size=n, population="A")
split = round(L // chunk)
times_tot = []
segs_tot = []
for i in range(0,split):
    seed = se + reps*split + reps*i
    ts = msp.sim_ancestry(samples={"A": 1}, demography=demography,
        recombination_rate=rho,
        sequence_length=chunk,
        random_seed=seed,
        model=msp.SMCK(1),
        record_full_arg=True
    )
    mut = msp.sim_mutations(ts, rate=mu, random_seed=seed)
    poss = [var.position for var in mut.variants() if var.genotypes[0] != var.genotypes[1]]
    poss.append(chunk)
    poss.insert(0, 0)
    ibd = ts.ibd_segments(within=[0,1], store_segments=True)
    times = [ts.nodes()[i.node].time for i in ibd[(0,1)]]
    segs = np.diff(poss)
    times = np.array(times)
    times_tot.append(times)
    segs_tot.append(segs)
if L % chunk > 0:
    seed = se + reps*split + reps*split
    ts = msp.sim_ancestry(samples={"A": 1}, demography=demography,
        recombination_rate=rho,
        sequence_length=L-chunk*split,
        random_seed=seed,
        model=msp.SMCK(1),
        record_full_arg=True
    )
    mut = msp.sim_mutations(ts, rate=mu, random_seed=seed)
    poss = [var.position for var in mut.variants() if var.genotypes[0] != var.genotypes[1]]
    poss.append(L-chunk*split)
    poss.insert(0, 0)
    ibd = ts.ibd_segments(within=[0,1], store_segments=True)
    times = [ts.nodes()[i.node].time for i in ibd[(0,1)]]
    segs = np.diff(poss)
    times = np.array(times)
    times_tot.append(times)
    segs_tot.append(segs)

times_tot = np.concatenate(times_tot)
segs_tot = np.concatenate(segs_tot)
np.savetxt("times"+str(se)+".tsv", times_tot, delimiter="\t")
np.savetxt("segs"+str(se)+".tsv", segs_tot, delimiter="\t")