## generate scenarios for manuscript 
## based on realistic parameters from data 

import numpy as np 
from scipy.stats import qmc
from pprint import pprint
from concurrent.futures import ThreadPoolExecutor
import subprocess
import os
import pandas as pd

 
# define scenarios
LIFESPAN_YEARS = 75.0 
MUMPS = {"rho": 0.0769, "gamma": 0.1667} # 13-day latent, 6-day infectious
MEASLES = {"rho": 0.125, "gamma": 0.2} # 8-day latent, 5-day infectious

# relax: number of burn-in years, data is not collected in output files
# hold: years of fixed baseline values, ie. number of years to hold R0 constant before changing it
# change: number of years to change R0 to a new value
# for R0 to end at 1.0 for emerging curves, pick relax + T is a multiple of 7.
# since Rows are written at simulation days 0, 7, 14, …, but only once the clock has passed relax × 365 days.
# it still won't equal 1 since Getting exactly 1 would need a change to the C++.
SCENARIOS = {
    "R":   {"kind": "pathogen", "hold": 10, "change": 10, "relax": 50, "disease": MUMPS},
    "A10": {"kind": "pathogen", "hold": 2,  "change": 10, "relax": 2,  "disease": MUMPS},
    "A4":  {"kind": "pathogen", "hold": 2,  "change": 4,  "relax": 1,  "disease": MUMPS},
    "A2":  {"kind": "pathogen", "hold": 2,  "change": 2,  "relax": 3,  "disease": MUMPS},
    "M10": {"kind": "measles",  "hold": 2,  "change": 10, "relax": 56, "disease": MEASLES},
}

# Ranges sampled by Latin hypercube (same as your lhs_space, plus measles R0).
RANGES = {
    "N": (5e4, 5e6), # population size, sampled on a log scale
    "eta": (1 / 30, 1.0), # imports per day, 1/eta sampled uniformly
    "rp": (0.01, 0.5), # reporting probability
    "start": (0.1, 0.9), # starting R0 (pathogen scenarios)
    "measles_R0": (12.0, 18.0), # measles basic R0
    "measles_start": (0.5, 0.9),  # measles starting R_eff = R0 * (1 - coverage)
}

def constant(name, value):
    """Arguments that keep one simulator quantity fixed for the whole run."""
    return {f"{name}_i": value, f"{name}_f": value, f"{name}_rs": 0, f"{name}_rd": 1}

def kappa_from_unit(x, a=1.0, b=5.0):
    """Same mapping as f() in do_lhs_simulations: half concave, half convex."""
    # u < 0.5: κ = 1/b + 2u(1/a − 1/b) = 0.2 + 1.6u, which runs from 0.2 to 1 (concave).
    # u ≥ 0.5: κ = a + 2(u − 0.5)(b − a) = 1 + 8(u − 0.5), which runs from 1 to 5 (convex).
    if x < 0.5:
        return 1 / b + 2 * x * (1 / a - 1 / b)
    return a + 2 * (x - 0.5) * (b - a)

def build_params_for_seir(scenario, n):
    sc = SCENARIOS[scenario] 
    runs = [] # return obj: array of dictionaries, each dictionary is a set of parameters for one simulation
    
    # we need uniform numbers to sample the ranges: 
    u = np.random.random((n, 6))
    for i in range(n): # for each simulation
        # create a  base dictionary with all the params needed for the SEIR simulator
        p = {"rn": f"data_{i}", # output file name
            "ts": 7,  # keep at 7, the OU process depends on this.
            "force": "none",  # no seasonality
            "runs": 1, 
            "rdis": 100,
            "relax": sc["relax"], 
            "seed": int(np.random.randint(1, 2**20)),
            "bb_v": 1e-5, 
            "ou_d": 0.01, 
            "ou_v": 1e-5, 
            **sc["disease"]} # dictionary unpacking: copies rho and gamma (mumps or measles) into p

        # emerging/non emerging
        label = 1 if i < n // 2 else 0 

        # population N, or use N = lo * (hi / lo) ** u[i, 0]
        # note that population is NOT fixed per simulation
        lo, hi = RANGES["N"]
        N = np.exp(np.log(lo) + u[i, 0] * (np.log(hi) - np.log(lo)))
        
        #import rate η: 1/η is the average waiting time between imports
        # uniform between 1 and 30 days, at u = 0.5, the wait is 15.5 days, so η = 0.065 per day.
        lo, hi = RANGES["eta"]
        eta = 1 / (u[i, 1] * (1 / lo - 1 / hi) + 1 / hi)

        # reporting probability rp
        lo, hi = RANGES["rp"]
        rp = float(lo + u[i, 2] * (hi - lo))

        # starting R0 (pathogen scenarios)
        lo, hi = RANGES["start"] 
        start = float(lo + u[i, 3] * (hi - lo))

        # adds N_i = N, N_f = N, N_rs = 0, N_rd = 1
        # this sets it so that the parameters don't change 
        # If N_f = N_i, the slope between them is zero and it doesn't change
        # rd = 1 rather than 0 since a duration of 0 would give 0/0 = NaN for the slope. The C++ never actually uses that slope, but rd = 1 avoids the NaN altogether.         
        p.update(constant("N", N))   
        p.update(constant("eta", eta))
        p.update(constant("rp", rp))
        p.update(constant("v", 0.0))

        # calculate total time T = hold + change
        hold, change = sc["hold"], sc["change"]

        # add R0_i, R0_rs, R0_rd, T, R0_ramp, R0_f, bb_a
        # to the params
        p.update({"R0_i": start, 
                  "R0_rs": hold,   # years R0 is held at R0_i after the burn-in
                  "R0_rd": change,  # years the R0 path lasts
                  "T": hold + change, # threshold day: file ends exactly when the path ends
                  "R0_ramp": "bb" if label == 1 else "ou",
                  "R0_f": 1.0 if label == 1 else start,
                  "bb_a": kappa_from_unit(u[i, 4])
                })
        
        runs.append({"id": i, "label": label, "scenario": scenario, "params": p})
    return runs

def _summarize(scen_label, run, data_fldr): 
    sc = SCENARIOS[scen_label]
    d = pd.read_csv(os.path.join(data_fldr, run["params"]["rn"] + ".csv"))
    pop = d[["S", "E", "I", "R", "V"]].sum(axis=1)
    r0basic = d["R0"] 
    reff = d["R0"] * d["S"] / pop
    design_end = (sc["hold"] + sc["change"]) * 365
    reached = run["label"] == 1
    t_end = design_end
    at_end = (d["time"] - t_end).abs().idxmin()
    row = {"id": run["id"], 
           "label": run["label"], 
           "t_end_days": t_end,
           "reached": reached, 
           "R0_basic_start": r0basic.iloc[:13].mean(),
           "R0_basic_end": r0basic.iloc[max(0, at_end - 6):at_end + 1].mean(), 
           "R_eff_start": reff.iloc[:13].mean(),
           "R_eff_end": reff.iloc[max(0, at_end - 6):at_end + 1].mean()}
    row.update(run["params"])
    return row

def launch_simulator(seir_params, folder, stdredirect=True): 
    sim_path = "/home/kalimah/path_sig_thesis/SEIR-Simulator-0.2.5/seir_simulator_gamma"
    args = [sim_path, f"folder={folder}"] + [f"{k}={v}" for k, v in seir_params.items()]
    print("launching", seir_params["rn"])
    subprocess.run(args, check=True, 
                   stdout=subprocess.DEVNULL if stdredirect else None, 
                   stderr=subprocess.DEVNULL if stdredirect else None
                   )

def run_simulator(n):
    for k, name in enumerate(list(SCENARIOS)):
        runs = build_params_for_seir(name, n)
        data_fldr = f"/home/kalimah/path_sig_thesis/data/scenario_{name}"
        os.makedirs(data_fldr, exist_ok=True)
        with ThreadPoolExecutor(max_workers = 3) as pool:
            list(pool.map(lambda r: launch_simulator(r["params"], data_fldr), runs))
        index = pd.DataFrame([_summarize(name, r, data_fldr) for r in runs])
        index.to_csv(os.path.join(data_fldr, "summary_index.csv"), index=False)
        em = index[index.label == 1]
        print(f"[{name}] done. emerging runs that reached R_eff >= 1: "
              f"{em.reached.mean():.0%}; median R_eff at threshold day: "
              f"emerging {em.R_eff_end.median():.2f}, "
              f"not emerging {index[index.label == 0].R_eff_end.median():.2f}")

#if __name__ == "__main__":
    #run_simulator()
    # run the simulations in parallel using ThreadPoolExecutor
    #with ThreadPoolExecutor(max_workers = 2) as pool:
    #        list(pool.map(lambda r: run_simulator(args.simulator, folder, r["params"]), runs))