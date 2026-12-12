
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.metrics import accuracy_score, roc_auc_score
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import numpy as np
import pandas as pd
import os


root_folder = "./experiments"


def train_model(X_train, y_train):
    model = make_pipeline(
        StandardScaler(),
        LogisticRegression(max_iter=1000)
    )

    model.fit(X_train, y_train)

    return model


def evaluate_model(model, X_test, y_test):

    y_pred = model.predict(X_test)

    # Get the probability corresponding to the emerging class
    e_idx = list(model.named_steps["logisticregression"].classes_).index("E")
    y_prob = model.predict_proba(X_test)[:, e_idx]

    y_true = (y_test == "E").astype(int)

    accuracy = accuracy_score(y_test, y_pred)

    # AUC requires both classes to be present
    if len(np.unique(y_true)) == 2:
        auc = roc_auc_score(y_true, y_prob)
    else:
        auc = np.nan

    return accuracy, auc, y_pred, y_prob


def calculate_auc_by_time(predictions_df):

    auc_results = []

    for t, group in predictions_df.groupby("time"):

        y_true = (group["actual_label"] == "E").astype(int)
        y_score = group["D_t"]

        # Pooled AUC: combine predictions from all folds
        if len(np.unique(y_true)) == 2:
            pooled_auc = roc_auc_score(y_true, y_score)
        else:
            pooled_auc = np.nan

        # Mean AUC: calculate AUC separately for each fold
        fold_aucs = []

        for fold, fold_group in group.groupby("fold"):

            fold_y_true = (
                fold_group["actual_label"] == "E"
            ).astype(int)

            fold_y_score = fold_group["D_t"]

            if len(np.unique(fold_y_true)) == 2:
                fold_auc = roc_auc_score(
                    fold_y_true,
                    fold_y_score
                )

                fold_aucs.append(fold_auc)

        mean_auc = (
            np.mean(fold_aucs)
            if fold_aucs
            else np.nan
        )

        auc_results.append({
            "time": t,
            "pooled_auc": pooled_auc,
            "mean_auc": mean_auc
        })

    return pd.DataFrame(auc_results)


def save_results(
    fold_df,
    summary_df,
    predictions_df,
    auc_time_df,
    root_folder,
    fold_name
):

    os.makedirs(root_folder, exist_ok=True)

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

    auc_time_df.to_csv(
        os.path.join(root_folder, f"{fold_name}_auc_by_time.csv"),
        index=False
    )


def train_lr(
    df,
    target_col,
    feature_cols,
    group_col="model",
    n_splits=5,
    depth=3,
    suffix="",
    transform="time"
):

    X = df[feature_cols].copy()
    y = df[target_col].copy()
    groups = df[group_col].copy()

    cv = StratifiedGroupKFold(
        n_splits=n_splits,
        shuffle=True,
        random_state=64
    )

    models = []
    auc_scores = []
    accuracy_scores = []

    fold_results = []
    prediction_results = []

    # Cross-validation
    for fold, (train_idx, test_idx) in enumerate(
        cv.split(X, y, groups), start=1
    ):

        X_train = X.iloc[train_idx]
        X_test = X.iloc[test_idx]

        y_train = y.iloc[train_idx]
        y_test = y.iloc[test_idx]

        print(f"\nFold {fold}")

        # Train
        model = train_model(X_train, y_train)

        # Evaluate
        accuracy, auc, y_pred, y_prob = evaluate_model(
            model, X_test, y_test
        )

        print(f"Accuracy: {accuracy:.4f}")
        print(f"AUC: {auc:.4f}")

        models.append(model)
        accuracy_scores.append(accuracy)
        auc_scores.append(auc)

        fold_results.append({
            "fold": fold,
            "train_samples": len(train_idx),
            "test_samples": len(test_idx),
            "accuracy": accuracy,
            "auc": auc
        })

        # Save held-out predictions
        fold_predictions = pd.DataFrame({
            "model": groups.iloc[test_idx].values,
            "time": df.iloc[test_idx]["time"].values,
            "fold": fold,
            "actual_label": y_test.values,
            "predicted_label": y_pred,
            "D_t": y_prob
        })

        prediction_results.append(fold_predictions)

    # Combine predictions from all folds
    predictions_df = pd.concat(
        prediction_results,
        ignore_index=True
    )

    predictions_df = predictions_df.sort_values(
        ["model", "time"]
    ).reset_index(drop=True)

    # Calculate pooled and mean AUC over time
    auc_time_df = calculate_auc_by_time(predictions_df)

    # Summary across folds
    summary_df = pd.DataFrame([{
        "n_splits": n_splits,
        "total_samples": len(df),
        "mean_accuracy": np.mean(accuracy_scores),
        "std_accuracy": np.std(accuracy_scores),
        "mean_auc": np.nanmean(auc_scores),
        "std_auc": np.nanstd(auc_scores)
    }])

    # File names
    fold_name = f"lr_{transform}_{depth}_{n_splits}_{suffix}"

    # Save
    save_results(
        pd.DataFrame(fold_results),
        summary_df,
        predictions_df,
        auc_time_df,
        root_folder,
        fold_name
    )

    return (
        models,
        auc_scores,
        accuracy_scores,
        predictions_df,
        auc_time_df
    )
