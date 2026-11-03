import pandas as pd
from subprocess import call
import pydoe as pyDOE
from joblib import Parallel, delayed
import numpy as np
import os

def simulator_args(folder, use_pertussis=False):
    p = {"folder": folder,
         "rn": "epi_data",
         "N_i": 1e6,
         "N_f": 1e6,
         "N_rs": 10,
         "N_rd": 10,
         "v_i": 0.0,
         "v_f": 0.0,
         "v_rs": 10,
         "v_rd": 10,
         "R0_i": 0.5,
         "R0_f": 0.5,
         "R0_rs": 10,
         "R0_rd": 10.,
         "eta_i": 1 / 7,
         "eta_f": 1. / 7,
         "eta_rs": 10,
         "eta_rd": 10.,
         "rp_i": 0.1,
         "rp_f": 0.1,
         "rp_rs": 10,
         "rp_rd": 10,
         "ts": 7,
         "force": "none",
         "T": 20,
         "runs": 1,
         "rho": 0.0769,  # mumps
         "gamma": 0.1667,  # mumps
         "sa": 0.3,
         "rdis": 100,
         "seed": 1,
         # OU parameters:
         "R0_ramp": "bb",  # options: linear, fixed, bb or ou
         "bb_a": 1,
         "bb_v": 0.00001,
         "ou_d": 0.01,
         "ou_v": 0.00001,
         "ou_l": 0,
         "ou_u": 1}

    if use_pertussis:
        #  pertussis Rohani, P, Zhong, X, & King, A. A. (2010) Science
        p["rho"] = 0.125
        p["gamma"] = 0.0667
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
                       num_cores=6):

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
