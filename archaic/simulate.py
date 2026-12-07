import msprime as msp
import numpy as np

out_path = "/project/minus3-simulation-data/archaic-degradation"
mu = 1.25e-8
rho = 1e-8
length = 3e9
se = 1234

## Simulate simple stationary population
demography = msp.Demography()
demography.add_population(name="A", initial_size=10_000)
ts = msp.sim_ancestry(samples={"A": 1}, demography=demography,
    recombination_rate=rho,
    sequence_length=length,
    random_seed=se
)
mut = msp.sim_mutations(ts, rate=mu, random_seed=se)
poss = [var.position for var in mut.variants() if var.genotypes[0] != var.genotypes[1]]
poss.append(length)
poss.insert(0, 0)
poss = np.array(poss)
np.savetxt(out_path + "/stationary-hetpos.tsv", poss, delimiter="\t")


## Simulate archaic-like population
tn = [287809, 162150, 24570, 20133, 4728, 6502, 3282]
final_duration = 1071

demography = msp.Demography()
demography.add_population(name="A", initial_size=tn[-1])
cumt = 0
for i in range(0,3):
    t = tn[-2-2*i]
    n = tn[-3-2*i]
    cumt += t
    demography.add_population_parameters_change(time=cumt, initial_size=n, population="A")
ts = msp.sim_ancestry(samples={"A": 1}, demography=demography,
    recombination_rate=rho,
    sequence_length=length,
    random_seed=se
)
mut = msp.sim_mutations(ts, rate=mu, random_seed=se)
poss = [var.position for var in mut.variants() if var.genotypes[0] != var.genotypes[1]]
poss.append(length)
poss.insert(0, 0)
poss = np.array(poss)
np.savetxt(out_path + "/archaic-hetpos.tsv", poss, delimiter="\t")