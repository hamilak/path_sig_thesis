import pandas as pd
import path_signatures as ps
import chen as cs

def rolling_window(data, window_size, step_size=1):
    """Generate rolling windows from the data."""

    if window_size < 2 or window_size > len(data):
        raise ValueError("Invalid window size.")

    if step_size < 1:
        raise ValueError("Step size must be positive.")

    for start in range(0, len(data) - window_size + 1, step_size):
        end = start + window_size
        yield start, end, data[start:end]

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

    for sc in data.groupby(["run", "model"], sort=False):
        run_model = sc[0]
        trajectory = sc[1]

        x = trajectory[["I"]].to_numpy()
        t = trajectory[time_column].to_numpy()

        for start, end, window in rolling_window(
            x, window_size, step_size
        ):
            window_time = t[start:end]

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
            )

            row = {
                "model": run_model[1],
                "run": run_model[0],
                "time": window_time[-1],
                "window_start": window_time[0],
                "window_end": window_time[-1],
            }

            row.update(signature.to_dict())
            results.append(row)

    return pd.DataFrame(results)

if __name__ == "__main__":
    # Example
    data = pd.read_csv("data/backup-01-14/data_0.csv")
    signature_df = process_simulations(
        data,
        depth=2,
        window_size=50,
        step_size=1,
        time_column="time",
        transform="time",
    )
    print(signature_df.head(5))
    print(signature_df.tail(5))
    print("Feature dataset shape:", signature_df.shape)