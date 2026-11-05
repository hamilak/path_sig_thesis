from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import accuracy_score, roc_auc_score
# from sklearn.preprocessing import StandardScaler
import numpy as np
import pandas as pd
import os

root_folder = "./experiments"

def train_lr(df, target_col, feature_cols, n_splits=10, depth=3,            suffix=""):

    """
    Train a logistic regression model on the given dataframe.

    Parameters:
    df (pd.DataFrame): The input dataframe containing features and target.
    target_col (str): The name of the target column.
    feature_cols (list): A list of feature column names.
    n_splits (int): Number of cross-validation folds.
    depth (int): Signature depth.
    suffix (str): Suffix for the experiment name.

    Returns:
    models, auc_scores, accuracy_scores
    """

    model_group = df["model"]
    X = df[feature_cols]
    y = df[target_col]

    # Initialize cross-validation
    cv = StratifiedGroupKFold(
        n_splits=n_splits,
        shuffle=True,
        random_state=56
    )

    models = []
    auc_scores = []
    accuracy_scores = []

    fold_results = []
    prediction_results = []

    # Cross-validation
    for i, (train_idx, test_idx) in enumerate(
        cv.split(X, y, model_group), start=1
    ):
        print(f"Train idx: {train_idx}, Test idx: {test_idx}")
        # Split training and testing data
        X_train = X.iloc[train_idx]
        X_test = X.iloc[test_idx]

        y_train = y.iloc[train_idx]
        y_test = y.iloc[test_idx]

        # Check class distribution
        print(f"\nFold {i}:")
        print("TRAIN class distribution:")
        print(y_train.value_counts())

        print("TEST class distribution:")
        print(y_test.value_counts())

        print(f"TRAIN shapes: X: {X_train.shape}, y: {y_train.shape}")
        print(f"TEST shapes: X: {X_test.shape}, y: {y_test.shape}")

        # Initialize model
        model = LogisticRegression(max_iter=1000)

        # scaler = StandardScaler()
        # X_train = scaler.fit_transform(X_train)
        # X_test = scaler.transform(X_test)

        # Train
        model.fit(X_train, y_train)

        # Predict
        y_pred = model.predict(X_test)
        y_prob = model.predict_proba(X_test)[:, 1]

        # Evaluate
        accuracy = accuracy_score(y_test, y_pred)
        auc = roc_auc_score(y_test, y_prob)

        accuracy_scores.append(accuracy)
        auc_scores.append(auc)
        models.append(model)

        print(f"Accuracy: {accuracy:.4f}")
        print(f"AUC: {auc:.4f}")

        # Save fold metrics
        fold_results.append({
            "fold": i,
            "n_splits": n_splits,
            "train_samples": len(train_idx),
            "test_samples": len(test_idx),
            "accuracy": accuracy,
            "auc": auc
        })

        # Save individual predictions
        fold_predictions = pd.DataFrame({
            "model": model_group.iloc[test_idx].values,
            "time": df.iloc[test_idx]["time"].values,
            "fold": i,
            "actual_label": y_test.values,
            "predicted_label": y_pred,
            "D_t": y_prob
        })

        prediction_results.append(fold_predictions)

    # Combine results from all folds
    fold_df = pd.DataFrame(fold_results)

    predictions_df = pd.concat(
        prediction_results,
        ignore_index=True
    )

    # Sort predictions by simulation and time
    predictions_df = predictions_df.sort_values(
        ["model", "time"],
        kind="stable"
    )

    # Summary
    summary_df = pd.DataFrame([{
        "n_splits": n_splits,
        "total_samples": len(df),
        "mean_accuracy": np.mean(accuracy_scores),
        "std_accuracy": np.std(accuracy_scores),
        "mean_auc": np.mean(auc_scores),
        "std_auc": np.std(auc_scores)
    }])

    # Create experiments folder if it doesn't exist
    os.makedirs(root_folder, exist_ok=True)

    # Save files
    fold_name = f"lr_{depth}_{n_splits}_{suffix}_splits"

    fold_df.to_csv(
        os.path.join(root_folder, f"{fold_name}_results.csv"),
        index=False
    )

    summary_df.to_csv(
        os.path.join(root_folder, f"{fold_name}_summary.csv"),
        index=False
    )

    predictions_df.to_csv(
        os.path.join(root_folder, f"{fold_name}_predictions.csv"),
        index=False
    )

    print("\nSaved files:")
    print(f"{fold_name}_results.csv")
    print(f"{fold_name}_summary.csv")
    print(f"{fold_name}_predictions.csv")

    return models, auc_scores, accuracy_scores


f_root = "./data/backup-01-14"

depth = 4
window_size = 52
n_splits = 10

dataset = ["", "-concave", "-convex", "-covar"]

feature_cols = ["S2", "S12", "S21", "S22"]

# Train logistic regression for each dataset

for suffix in dataset:

    folder = f_root + suffix

    filename = f"signature_data_depth_{depth}_w_{window_size}.csv"

    data = pd.read_csv(os.path.join(folder, filename))

    print(
        f"\nTraining logistic regression on {folder}..."
        f" {data.shape[0]} samples, {data.shape[1]} columns"
    )

    models, auc_scores, accuracy_scores = train_lr(
        df=data,
        target_col="label",
        feature_cols=feature_cols,
        n_splits=n_splits,
        depth=depth,
        suffix=suffix
    )