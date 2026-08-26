import iisignature as isig
import pandas as pd
import numpy as np

def time_augmentation(x, t):
    """
    Create a path from the time series by augmenting the data with a time dimension.
    """
    x = np.asarray(x, dtype=float)
    t = np.asarray(t, dtype=float)
    path = np.column_stack((t, x))
    print("Time-augmented path shape:", path.shape)
    print("Time-augmented path:", path)
    return path


def lead_lag_augmentation(x, t):
    """
    Create a path from the time series by augmenting the data with a lead-lag transformation.
    """


def calculate_signature(x, t, depth=2, lead_lag=False):
    x = np.asarray(x, dtype=float)
    t = np.asarray(t, dtype=float)

    if lead_lag:
        path = lead_lag_augmentation(x, t)
    else:
        path = time_augmentation(x, t)

    signature = isig.sig(path, depth)
    print("Calculated signature of depth {}: {}".format(depth, signature))
    return signature

def output_signature_csv(signature, filename):
    """
    Output the signature to a CSV file.
    """
    pd.DataFrame([np.asarray(signature, dtype=float)]).to_csv(
        filename, index=False
    )