import pandas as pd
import numpy as np
import chen as cs
import process as ps_process

def run_cross_validation(folder, aggregation_period=4,
                         n_jobs=1, depth=2):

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

    w_str = [52] #, 104, 156, 208, 260, 312]
    
    for w in w_str:
        sig_data = ps_process.process_simulations(
            df,
            depth=depth,
            window_size=w,
            step_size=1,
            time_column="time",
            transform="time",
        )
        sig_data.to_csv(
            folder + "/signature_data_depth_{}_w_{}.csv".format(
                depth,
                w
            ),
            index=False
            )

        
        # labels = [
        #     col for col in sig_data.columns
        # ]

        # print("Signature labels:", labels)
        #sig_data = sig_data[sig_data.time > 10 * 365]
        # sig_data = sig_data[~sig_data.isin([np.inf, -np.inf, np.nan])
        #     .any(axis=1)]
        # sig_data = sig_data[~sig_data[labels].isna().any(axis=1)]
        # print("Calculate sig: ok")