import pandas as pd
from subprocess import call
import pydoe as pyDOE
from joblib import Parallel, delayed
import numpy as np
import os

def simulator_args(folder, use_pertussis=False):
    """Default command-line arguments for seir_simulator_gamma.

    Units: rates are per day; T, relax and every *_rs / *_rd are in YEARS
    (the C++ multiplies them by 365); ts is in days.

    Time-varying quantities: X in {N, v, R0, eta, rp} share one pattern:
      X = X_i during the burn-in and for X_rs years after it,
      then moves to X_f over the next X_rd years, then stays at X_f.
      (Straight line for N, v, eta, rp; R0 follows R0_ramp below.)

    [LHS] = overwritten per sample by this function.
    """
    p = {"folder": folder,       # output directory; file is <folder>/<rn>.csv
         "rn": "epi_data",       # run name = output file name, without .csv [LHS: "data_<i>"]

         # --- population size ---------------------------------------------
         "N_i": 1e6,             # initial population: sets starting S/V and the birth rate [LHS]
         "N_f": 1e6,             # population target after the ramp [LHS: = N_i]
                                 #  only the birth rate ramps; the actual population
                                 #  catches up over the ~75-year lifespan
         "N_rs": 10,             # years after burn-in when the N ramp starts
         "N_rd": 10,             # years the N ramp lasts

         # --- vaccination --------------------------------------------------
         "v_i": 0.0,             # initial uptake: fraction of births vaccinated 
                                    # (also the starting fraction in V); 0 = no vaccination
         "v_f": 0.0,             # uptake after the ramp
         "v_rs": 10,             # years after burn-in when uptake starts changing
         "v_rd": 10,             # years the uptake ramp lasts

         # --- transmissibility ---------------------------------------------
         "R0_i": 0.5,            # starting basic reproduction number (bb start / ou mean) [LHS]
         "R0_f": 0.5,            # R0 at end of ramp for linear/bb; ignored by ou and fixed
                                 #   [LHS: 1 for bb samples, = R0_i for ou samples]
         "R0_rs": 10,            # years after burn-in that R0 is held at R0_i
         "R0_rd": 10.,           # years the R0 path lasts; afterwards bb/linear -> R0_f, ou -> R0_i

         # --- importation --------------------------------------------------
         "eta_i": 1 / 7,         # imported infections per day (scaled by S/N) [LHS]
         "eta_f": 1. / 7,        # importation after the ramp [LHS: = eta_i unless include_covariates]
         "eta_rs": 10,           # years after burn-in when importation starts changing
         "eta_rd": 10.,          # years the importation ramp lasts

         # --- reporting ----------------------------------------------------
         "rp_i": 0.1,            # reporting probability: mean fraction of cases reported [LHS]
         "rp_f": 0.1,            # reporting after the ramp [LHS: = rp_i unless include_covariates]
         "rp_rs": 10,            # years after burn-in when reporting starts changing
         "rp_rd": 10,            # years the reporting ramp lasts

         # --- output and timing --------------------------------------------
         "ts": 7,                # days between output rows (7 = weekly); also the step size
                                 #   of the bb/ou R0 path (one value per ts days)
         "force": "none",        # seasonality multiplying R0: "none", "seasonal" (cosine,
                                 #   amplitude sa), or "term" (UK school terms)
         "T": 20,                # years written to file after the burn-in
         "runs": 1,              # replicates per call, all in one CSV (run column); each one
                                 #   repeats the burn-in and draws a new R0 path

         # --- natural history ----------------------------------------------
         "rho": 0.0769,          # mumps: E -> I rate per day = 1 / mean latent period (13 days)
         "gamma": 0.1667,        # mumps: I -> R rate per day = 1 / mean infectious period (6 days)
         "sa": 0.3,              # seasonal amplitude; only used when force="seasonal" (unused here)
         "rdis": 100,            # reporting dispersion phi: reported ~ NegBin(mean = rp*cases,
                                 #   var = mean + mean^2/phi); large phi = close to Poisson
         "seed": 1,              # random seed [LHS: random per sample]

         # --- R0 path parameters (bb and ou) -------------------------------
         "R0_ramp": "bb",        # how R0 moves during the ramp window:
                                 #   "fixed"  stays at R0_i (the C++ default)
                                 #   "linear" straight line R0_i -> R0_f
                                 #   "bb"     Brownian bridge R0_i -> R0_f (emerging class)
                                 #   "ou"     Ornstein-Uhlenbeck noise around R0_i (null class)
                                 #   [LHS: first half of samples bb, second half ou]
         "bb_a": 1,              # bridge curvature kappa: <1 concave (rises early), 1 linear,
                                 #   >1 convex (rises late) [LHS]
         "bb_v": 0.00001,        # bridge noise variance per day (scaled by R0_f - R0_i)
         "ou_d": 0.01,           # OU pull back toward R0_i, applied once per ts-day step,
                                 #   so the per-day rate is ou_d/ts (Brett's paper: 0.01/day)
         "ou_v": 0.00001,        # OU noise variance per day
         "ou_l": 0,              # IGNORED: the C++ reads "R0_l" (lower bound on the R0 path;
                                 #   bb/ou paths that leave [R0_l, R0_u] are redrawn). C++ default 0.
         "ou_u": 1}              # IGNORED: the C++ reads "R0_u" (upper bound). C++ default 1.

    # Not set here, so the C++ defaults apply:
    #   "relax": 50          years of hidden burn-in before writing starts (not in the file)
    #   "mu": 1/(75*365)     per-day birth and death rate (75-year lifespan)
    #   "pd": 30             day of peak transmission when force="seasonal"
    #   "tta": 0.3           term-time amplitude when force="term"

    if use_pertussis:
        # pertussis: Rohani, P, Zhong, X, & King, A. A. (2010) Science
        p["rho"] = 0.125     # 8-day mean latent period
        p["gamma"] = 0.0667  # 15-day mean infectious period
    return p

def lhs_space():
    """
    Set up parameter space for latin hypercube sampling
    :return:
    """
    return {"N_i": (5e4, 5.0e6),
            "eta_i": (1/30, 1),
            "rp_i": (0.01, 0.5),
            "R0_i": (0.1, 0.9),
            "bb_a": (1, 5)}

def do_lhs_simulations(default_params, v_params,
                       simulator="./SEIR-Simulator-0.2.5/seir_simulator_gamma",
                       curvature=None, include_covariates=False,
                       n_samples=5000, random_seed=533, logscale=("N_i"),
                       inverse=("eta_i", "eta_f"), rand_int_max=1048576,
                       num_cores=1):

    # function for bb_a (brownian bridge curvature)
    def f(x, a, b):
        if curvature == "concave":
            return 1 / b + x * (1 / a - 1 / b)
        elif curvature == "convex":
            return a+x*(b-a)
        elif x < 0.5:
            return 1/b+2*x*(1/a-1/b)
        else:
            return a+2*(x-0.5)*(b-a)

    np.random.seed(random_seed)
    output_folder = default_params["folder"]

    if include_covariates:
        v_params["eta_f"] = v_params["eta_i"]
        v_params["rp_f"] = v_params["rp_i"]

    # Create simulation parameters matrix using LHS
    lhs_matrix = pyDOE.lhs(len(v_params), samples=n_samples)
    par_list = []
    print("LHS matrix shape:", lhs_matrix.shape)
    print(f"default parameters: {default_params}, variable parameters: {v_params}, logscale: {logscale}, inverse: {inverse}, number of variable parameters: {len(v_params)}, number of sample: {n_samples}")
    for i in range(0, lhs_matrix.shape[0]):
        params = default_params.copy()
        for j, p in enumerate(v_params):
            if p in logscale:
                params[p] = np.exp(np.log(v_params[p][0]) +
                                   lhs_matrix[i, j] * (np.log(v_params[p][1]) -
                                                       np.log(v_params[p][0])))
            elif p in inverse:
                params[p] = 1/(lhs_matrix[i, j]*(1/v_params[p][0] -
                                                 1/v_params[p][1])
                               + 1/v_params[p][1])
            elif p == "bb_a":
                params[p] = f(lhs_matrix[i, j], v_params[p][0], v_params[p][1])
            else:
                params[p] = v_params[p][0] + lhs_matrix[i, j]*(v_params[p][1] -
                                                               v_params[p][0])

        params["N_f"] = params["N_i"]

        if not include_covariates:
            params["eta_f"] = params["eta_i"]
            params["rp_f"] = params["rp_i"]

        params["seed"] = np.random.randint(rand_int_max)

        if i < n_samples/2:
            params["R0_ramp"] = "bb"
            params["R0_f"] = 1
        else:
            params["R0_ramp"] = "ou"
            params["R0_f"] = params["R0_i"]
        params["rn"] = "data_" + str(i)
        par_list = par_list + [pd.DataFrame(params, index=[i])]

    params_df = pd.concat(par_list).sort_index()

    # Set folder for output
    try:
        os.makedirs(output_folder)
    except FileExistsError:
        pass
    params_df.to_csv(output_folder + "/simulation_parameters.csv")

    # Perform simulations for each parameter set using parallel
    def parallel_wrapper(sc):
        row = sc[1]
        index = sc[0]
        pr = row.to_dict()
        pl = [k + '=' + str(pr[k]) for k in pr]
        comm = [simulator] + pl
        call(comm)
        print(index)
        return index

    Parallel(n_jobs=num_cores)(delayed(parallel_wrapper)(sc)
                               for sc in params_df.iterrows())
