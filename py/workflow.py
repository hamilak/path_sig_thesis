import multiprocessing as mp # libraries for parallel
from functools import partial
import latin_hypercube_simulator as lhs
import process as ps
import lr_model as lr
import pandas as pd
import os
import plot_figures as pf
import psutil

parallel = False
no_of_features = 3
depth = 4
chunk_size = 25
window_sizes = [4, 12, 26, 52]
n_splits = 5
transform = "lead_lag"

feature_cols = [
    "S1", "S2",
    "S11", "S12", "S21", "S22",
    "S111", "S112", "S121", "S122",
    "S211", "S212", "S221", "S222"
]

f_root = "./data/backup-01-14"
dataset = ["", "-concave", "-convex", "-covar"]
curvature = [None, "concave", "convex", None]
include_covariates = [False, False, False, True]
seeds = [8010, 6424, 4512, 7656]

## Functions for parallelization
def get_optimal_workers(num_tasks: int, reserve_cores: int = 1) -> int:
    if hasattr(os, "sched_getaffinity"):
        available_logical = len(os.sched_getaffinity(0))
    else:
        available_logical = os.cpu_count() or 1

    if psutil:
        physical = psutil.cpu_count(logical=False) or available_logical
        usable = min(physical, available_logical)
    else:
        usable = available_logical

    max_useful = max(1, usable - reserve_cores)
    return min(max_useful, max(1, num_tasks))

workers = get_optimal_workers(
    num_tasks=len(dataset),
    reserve_cores=2
)


### Data Generation Functions
def simulate_dataset(i, n_samples):
    # simulates the dataset using SEIR model and LHS sampling, 
    # the simulated data is saved in csv files
    # the argument i: type of the dataset being generated (i.e., emerging, non-emerging)
    #  from the global vars: dataset, curvature
    
    folder = f_root + dataset[i]

    lhs.do_lhs_simulations(
        lhs.simulator_args(folder=folder),
        lhs.lhs_space(),
        simulator="./SEIR-Simulator-0.2.5/seir_simulator_gamma",
        include_covariates=include_covariates[i],
        curvature=curvature[i],
        random_seed=seeds[i],
        n_samples=n_samples
    )
    print(f"Simulation completed, saved in folder: {folder}")

# create large datasets in parallel 
def create_datasets(): 
    # type of data set: ["", "-concave", "-convex", "-covar"]
    indices = range(len(dataset))
    if parallel:
        simulate_dataset_fixed2 = partial(simulate_dataset, n_samples=10000)
        with mp.get_context("spawn").Pool(processes=workers) as pool:
            pool.map(simulate_dataset_fixed2, range(len(dataset)))
    else:
        for i in indices:
            simulate_dataset(i, 10000) 
    print(f"All simulations finished")


### Analysis Functions (all functions run in run_workflow)

def run_logistic_regression(i, window_size):
    suffix = dataset[i]
    folder = f_root + suffix
    filename = f"sig_{transform}_depth_{depth}_w_{window_size}.csv"
    data = pd.read_csv(os.path.join(folder, filename))
    print(
        f"\nTraining LR on {folder}, "
        f"window size: {window_size}"
    )
    lr.train_lr(
        df=data,
        target_col="label",
        feature_cols=feature_cols,
        n_splits=n_splits,
        depth=no_of_features,
        suffix=f"{suffix}_w{window_size}",
        transform=transform
    )

def plot_results():
    pf.plot_auc(
        folder="./experiments",
        figures_folder="./figures",
        depth=depth,
        window_sizes=window_sizes,
        xtick_step=500,
        ytick_step=0.1,
        ylim=(0.1, 1.0)
    )
    
def run_workflow():
    # main function over all the sceanrios
    indices = range(len(dataset)) #type of data set: ["", "-concave", "-convex", "-covar"]
    
    # go over the different scenarios and run the signature extraction and logistic regression
    for i in indices:
        for window_size in window_sizes:
            ps.process_simulations(
                folder=f_root + dataset[i],
                depth=depth,
                transform=transform,
                window_size=window_size,
                chunk_size=chunk_size
            )
            # run_logistic_regression(i, window_size)

    plot_results()
    print("Workflow completed.")

if __name__ == "__main__":
    mp.freeze_support()
    run_workflow()
