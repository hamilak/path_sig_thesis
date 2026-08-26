import pandas as pd
import numpy as np
import helper as h
import iisignature as isig

def run_cross_validation(use_incidence, folder, aggregation_period=4,
                         use_parallel=False, n_jobs=1, depth=2,
                         lead_lag=False):

    # Read in parameters:
    params_df = pd.read_csv(folder+"/simulation_parameters.csv")
    n_models = params_df.shape[0]

    # Read in time series
    df = pd.concat(
        [pd.read_csv(folder+"/data_" + str(i) + ".csv")
         .assign(model=i).assign(is_test=int(params_df.loc[i, "R0_f"] == 1.0))
         for i in params_df.index.values])
    print("Read in files: ok")
    print("5 rows of combined data:", df.head(5))
    print("total rows of combined data:", df.shape[0], df.shape)

    # Cross-validation
    def chunks(l, n):
        """Yield successive n-sized chunks from l."""
        for i in range(0, len(l), n):
            yield l[i:i + n]


    np.random.seed(3658042)
    n_chunks = 10
    rnd_models = np.random.permutation(params_df.index.values[:(n_models//2)])
    chunk_arr = np.array([chunk for chunk in chunks(rnd_models,
                                                    len(rnd_models)//n_chunks)])

    p_str = [100, 10, 1.0, 0.1, 0.01, 0.001, 0.0001, 0.00001]
    w_str = [52, 104, 156, 208, 260, 312]
    plist = []
    auc_list = []

    path_dimension = 3 if lead_lag else 2
    signature_size = isig.siglength(depth, path_dimension)
    signals = ["signature_{}".format(i)
                    for i in range(signature_size)]
    
    for w in w_str:
        sig_data = h.get_signature(df, params_df,
                    depth=2, lead_lag=lead_lag,
                    agg=aggregation_period,
                            wtime=w, mv_method="exp",
                            use_incidence=use_incidence)
        sig_data.to_csv(
            folder + "/signature_data_depth_{}_w_{}{}.csv".format(
                depth,
                w,
                "_incidence" if use_incidence else ""
            ),
            index=False
)
        sig_data = sig_data[sig_data.Time > 10 * 365]
        sig_data = sig_data[~sig_data.isin([np.inf, -np.inf, np.nan])
            .any(axis=1)]
        sig_data = sig_data[~sig_data[signals].isna().any(axis=1)]
        sig_g = sig_data.groupby("model")
        print("Calculate sig: ok")
        print(f"Sig g", sig_g)