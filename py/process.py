import pandas as pd
import path_signatures as ps
import chen as cs
import numpy as np

def rolling_window(data, window_size, step_size=1):
    """Generate rolling windows from the data."""

    if window_size < 2 or window_size > len(data):
        raise ValueError("Invalid window size.")

    if step_size < 1:
        raise ValueError("Step size must be positive.")

    for start in range(0, len(data) - window_size + 1, step_size):
        end = start + window_size
        yield start, end, data[start:end]


def process_simulations(
    data,
    depth=2,
    window_size=50,
    step_size=1,
    time_column="time",
    transform="time",
):
    """Calculate rolling signatures for all trajectories."""

    results = []

    print(f"processing data with shape {data}")

    for sc in data.groupby(["run", "model"], sort=False):
        run_model = sc[0]
        trajectory = sc[1]

        x = trajectory[["I"]].to_numpy()
        t = trajectory[time_column].to_numpy()
        r0 = trajectory["R0"].to_numpy()
        is_test = trajectory["is_test"].iloc[0]

        for start, end, window in rolling_window(
            x, window_size, step_size
        ):
            window_time = t[start:end]
            window_r0 = r0[start:end]
            r0_range = [float(window_r0[0]), float(window_r0[-1])]
            mean_r0 = window_r0.mean()

            # augmented = ps.augment(window, t=window_time, transform=transform)
            # sig = cs.rolling_sig(
            #     augmented,
            #     depth=depth,
            #     window_size=window_size,
            #     stride=step_size,
            # )

            signature = ps.calculate_signature(
                    window,
                    t=window_time,
                    depth=depth,
                    transform=transform,
                    as_series=True,
                    # log=True
                )

            signature_dict = signature.to_dict()

            # signature_dict["levy_area"] = (signature_dict["S12"] - signature_dict["S21"]) / 2

            row = {
                "model": run_model[1],
                "run": run_model[0],
                "time": window_time[-1],
                "window_start": window_time[0],
                "window_end": window_time[-1],
                "r0_range": r0_range,
                "R0": mean_r0,
                "label": "E" if is_test == 1 else "N",
                "raw_sig": signature.to_numpy(),
            }

            row.update(signature_dict)
            results.append(row)

    df_results = pd.DataFrame(results)
    metadata_cols = {
        "model",
        "run",
        "time",
        "window_start",
        "window_end",
        "r0_range",
        "R0",
        "label",
        "raw_sig",
    }
    sig_cols = [c for c in df_results.columns if c not in metadata_cols]
    df_results = normalize_results(
        df_results, columns=sig_cols
    )

    return df_results


def normalize_results(df, columns, method="zscore"):
    """Normalize columns in the DataFrame."""
    if method == "zscore":
        for col in columns:
            std = df[col].std()
            if std > 0:
                df[col] = (df[col] - df[col].mean()) / std
            else:
                df[col] = 0.0

    elif method == "minmax":
        for col in columns:
            min_val = df[col].min()
            max_val = df[col].max()
            diff = max_val - min_val
            if diff > 0:
                df[col] = (df[col] - min_val) / diff
            else:
                df[col] = 0.0
    elif method == "logscale":
        for col in columns:
            df[col] = np.log1p(df[col])
    return df

def run_sig(folder, depth=4, lead_lag_time=False, aggregation_period=4):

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
        sig_data = process_simulations(
            df,
            depth=depth if not lead_lag_time else depth+1,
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
    return "Done calculating signatures for folder: {}".format(folder)

#run_sig(folder=f_root, depth=2)

f_root = "./data/backup-01-14"

dataset = ["", "-concave", "-convex", "-covar"]
depth = 2
for suffix in dataset:

    folder = f_root + suffix

    print(f"\nExtracting signatures from {folder}")

    run_sig(folder=folder, depth=depth)

    