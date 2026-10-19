import numpy as np
import pandas as pd
# import iisignature as isig
import chen as cs

# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------

def to_2d(x):
    # make sure the data has one column per series
    x = np.array(x, dtype=float)
    if x.ndim == 1:
        x = x.reshape(-1, 1)
    return x


def _as_time(t, n):
    """Time values for the n points; 0, 1, ..., n-1 if t is not given."""
    if t is None:
        return np.linspace(0, n - 1, n, dtype=float)
    return np.asarray(t, dtype=float)


# ---------------------------------------------------------------------------
# Augmentations
# ---------------------------------------------------------------------------

def time_augmentation(x, t=None, verbose=False):
    """
    Add time as the first channel:  (t_i, X_i).  Returns an (N, d+1) array.
    """
    stream = to_2d(x)
    t = _as_time(t, len(stream))
    path = np.column_stack((t, stream))
    if verbose:
        print("Time-augmented path shape:", path.shape)
        print(path)
    return path


def lead_lag_transform(x):
    """
    X_{t_j}^{Lead} = X_{t_i}  if j = 2i or j = 2i - 1
    X_{t_j}^{Lag}  = X_{t_i}  if j = 2i or j = 2i + 1

    For a stream of N+1 points {X_0, ..., X_N}, produces 2N+1 transformed points
    indexed by j in {0, ..., 2N}.
    """
    stream = to_2d(x)
    N = len(stream) - 1
    total_steps = 2 * N + 1  # j = 0, ..., 2N
    j = np.arange(total_steps)
    lead = stream[(j + 1) // 2]   # j = 2i, 2i - 1 -> i
    lag  = stream[j // 2]         # j = 2i, 2i + 1 -> i
    return lead, lag


def lead_lag_augmentation(x, t=None, include_time=False, verbose=False):
    """
    Lead-lag path (X^lead, X^lag) with shape (2N+1, 2d).

    include_time=True prepends a time channel aligned with the lead point,
    giving (t, X^lead, X^lag) with shape (2N+1, 2d+1).
    """
    stream = to_2d(x)
    lead, lag = lead_lag_transform(stream)
    path = np.column_stack((lead, lag))

    if include_time:
        t = _as_time(t, len(stream))
        t_ll = np.linspace(t[0], t[-1], len(path))
        path = np.column_stack((t_ll, path))

    if verbose:
        print("Lead-lag path shape:", path.shape)
        print(path)
    return path


def augment(x, t=None, transform="time"):
    """
    Build the path to take the signature of.

    transform : "none"          -> X
                "time"          -> (t, X)
                "lead_lag"      -> (X^lead, X^lag)
                "time_lead_lag" -> (t, X^lead, X^lag)
    """
    if transform == "none":
        return to_2d(x)
    if transform == "time":
        return time_augmentation(x, t)
    if transform == "lead_lag":
        return lead_lag_augmentation(x)
    if transform == "time_lead_lag":
        return lead_lag_augmentation(x, t, include_time=True)
    raise ValueError("transform must be 'none', 'time', 'lead_lag' or 'time_lead_lag'")


# ---------------------------------------------------------------------------
# Signature labels
# ---------------------------------------------------------------------------

def is_lyndon_word(word):
    """
    Check if a word is a Lyndon word.
    A Lyndon word is strictly smaller than all of its proper suffixes.
    """
    n = len(word)
    if n == 0:
        return False
    if n == 1:
        return True
    for i in range(1, n):
        if word[i:] <= word:
            return False
    return True


def signature_labels(d, depth, log=False):
    """
    Labels for each signature term, d = number of channels in the path,
    e.g. d = 2, depth 2 -> S1, S2, S11, S12, S21, S22
    log=True -> log-signature labels (Lyndon words only), e.g. LS1, LS2, LS12
    """
    labels = []
    previous = [[]]

    for _ in range(depth):
        current = []
        for word in previous:
            for i in range(d):
                new_word = word + [i]
                current.append(new_word)

                if log and not is_lyndon_word(new_word):
                    continue

                if d < 10:
                    text = "".join(str(k + 1) for k in new_word)
                else:
                    text = ",".join(str(k + 1) for k in new_word)
                if log:
                    labels.append("LS" + text)
                else:
                    labels.append("S" + text)
        previous = current

    return labels


# ---------------------------------------------------------------------------
# Signatures
# ---------------------------------------------------------------------------

# def calculate_signature(x, t=None, depth=2, lead_lag=None, transform="time",
#                         log=False, verbose=False):
#     """
#     Signature (or log-signature) using iisignature.
#
#     x         : list, array, Series or DataFrame
#     t         : time values (default 0..N-1)
#     depth     : truncation level
#     lead_lag  : True -> "lead_lag", False -> "time"
#     transform : "none", "time", "lead_lag" or "time_lead_lag"
#     log       : True -> log-signature instead of signature
#     """
#     if lead_lag is not None:
#         transform = "lead_lag" if lead_lag else "time"
#
#     path = augment(x, t, transform)
#
#     if log:
#         sig = isig.logsig(path, isig.prepare(path.shape[1], depth))
#     else:
#         sig = isig.sig(path, depth)
#
#     sig = np.asarray(sig, dtype=float).ravel()
#     if verbose:
#         print("{} of depth {} ({} terms): {}".format(
#             "Log-signature" if log else "Signature", depth, len(sig), sig))
#     return sig


def calculate_signature(x, t=None, depth=2, lead_lag=None, transform="time",
                        log=False, verbose=False, as_series=False):
    """
    Signature (or log-signature) of a time series, using the chen-signatures.

    x         : list, array, Series or DataFrame (pick columns first, e.g. data[["S", "I"]])
    t         : time values (default 0..N-1)
    depth     : truncation level
    lead_lag  : True -> "time_lead_lag", False -> "time"
    transform : "none", "time", "lead_lag" or "time_lead_lag"
    log       : True -> log-signature instead of signature
    """
    if lead_lag is not None:
        # If lead_lag is selected and time is provided or expected, use time_lead_lag
        transform = "time_lead_lag" if lead_lag else "time"

    path = augment(x, t, transform)
    path = np.ascontiguousarray(path, dtype=np.float64)

    if log:
        basis = cs.prepare_logsig(path.shape[1], depth)
        sig = cs.logsig(path, basis)
    else:
        sig = cs.sig(path, depth)

    # Flatten output into 1D numpy array
    sig = np.asarray(sig, dtype=float).ravel()

    if verbose:
        print("{} of depth {} ({} terms): {}".format(
            "Log-signature" if log else "Signature", depth, len(sig), sig))

    if as_series:
        sig = pd.Series(sig, index=signature_labels(path.shape[1], depth, log=log))
    return sig


def output_signature_csv(signature, filename):
    # save one signature as one row
    df = pd.DataFrame([signature])
    df.to_csv(filename, index=False)
    print("Saved {}".format(filename))


# ---------------------------------------------------------------------------
# Example
# ---------------------------------------------------------------------------

if __name__ == "__main__":

    data = pd.read_csv("data/backup-01-14/data_0.csv")

    # One series, time-augmented, depth 3
    s = calculate_signature(data["I"], t=data["time"], depth=3, transform="time", as_series=True)
    slog = calculate_signature(data["I"], t=data["time"], depth=3, transform="time", as_series=True, log=True)
    print("S:", s)
    print("Slog:", slog)

    # Several columns together, lead-lag
    s_ll = calculate_signature(data[["S", "I"]], depth=3,
                               transform="lead_lag", as_series=True)
    slog_ll = calculate_signature(data[["S", "I"]], depth=3,
                                  transform="lead_lag", as_series=True, log=True)
    print("S_ll:", s_ll)
    print("Slog_ll:", slog_ll)

    output_signature_csv(s, "out/signature_A.csv")