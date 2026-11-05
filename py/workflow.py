import latin_hypercube_simulator as lhs
import helper as h
import process as ps

f_root = "./data/backup-01-14"
dataset = ["", "-concave", "-convex", "-covar"]
curvature = [None, "concave", "convex", None]
include_covariates = [False, False, False, True]
seeds = [8010, 6424, 4512, 7656]

lhs_space = lhs.lhs_space()

for i, suffix in enumerate(dataset):

    folder = f_root + suffix

    lhs.do_lhs_simulations(
        lhs.simulator_args(folder=folder),
        lhs_space,
        simulator="./SEIR-Simulator-0.2.5/seir_simulator_gamma",
        include_covariates=include_covariates[i],
        curvature=curvature[i],
        random_seed=seeds[i],
        n_samples=50
    )

    # Extract signatures
    ps.run_sig(folder=folder)