import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
from sklearn.decomposition import PCA
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler


HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
SOURCE = PROJECT / "preprocessing" / "JUMP_Tox21_feasibility_2026-09-07_v1"
sys.path.insert(0, str(SOURCE))
import run_second_task_benchmark as base  # noqa: E402


UNITS_PATH = SOURCE / "analysis_ready_units.csv"
MORPH_PATH = SOURCE / "analysis_ready_morphology.parquet"
PROFILE_PATH = SOURCE / "inputs" / "profiles_var_mad_int_featselect_harmony.parquet"
VEHICLE_JCP = "JCP2022_033924"
SEEDS = [17, 43, 101]
N_SPLITS = 5
PCA_COMPONENTS = 64


def classifier():
    return LogisticRegression(
        C=1.0,
        class_weight="balanced",
        solver="liblinear",
        max_iter=5000,
        random_state=0,
    )


def fit_probability(x_train, y_train, x_test):
    model = classifier()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always", ConvergenceWarning)
        model.fit(x_train, y_train)
    converged = not any(issubclass(item.category, ConvergenceWarning) for item in caught)
    return model.predict_proba(x_test)[:, 1], converged


def scores(y, probability):
    return {
        "average_precision": float(average_precision_score(y, probability)),
        "roc_auc": float(roc_auc_score(y, probability)),
        "brier": float(brier_score_loss(y, probability)),
    }


def summary(values):
    values = np.asarray(values, dtype=float)
    return {
        "mean": float(values.mean()),
        "sd": float(values.std(ddof=1)),
        "median": float(np.median(values)),
        "q025": float(np.quantile(values, 0.025)),
        "q975": float(np.quantile(values, 0.975)),
        "positive_fraction": float((values > 0).mean()),
    }


def vehicle_mean(feature_columns):
    parquet = pq.ParquetFile(PROFILE_PATH)
    use_columns = ["Metadata_JCP2022", *feature_columns]
    sums = np.zeros(len(feature_columns), dtype=np.float64)
    counts = np.zeros(len(feature_columns), dtype=np.int64)
    rows = 0
    for batch in parquet.iter_batches(batch_size=8192, columns=use_columns):
        ids = batch.column(0).to_numpy(zero_copy_only=False)
        mask = ids == VEHICLE_JCP
        if not mask.any():
            continue
        selected = batch.filter(pa.array(mask)).to_pandas()[feature_columns].to_numpy(dtype=np.float64)
        finite = np.isfinite(selected)
        sums += np.where(finite, selected, 0.0).sum(axis=0)
        counts += finite.sum(axis=0)
        rows += selected.shape[0]
    if rows == 0 or (counts == 0).any():
        raise RuntimeError("DMSO center could not be estimated for every morphology feature")
    return sums / counts, rows


def main():
    units = pd.read_csv(UNITS_PATH)
    morphology = pd.read_parquet(MORPH_PATH).set_index("connectivity_key")
    units = units.set_index("connectivity_key").loc[morphology.index].reset_index()
    feature_columns = list(morphology.columns)
    dmso_center, dmso_rows = vehicle_mean(feature_columns)

    _, labels, parent_mols, _ = base.load_identity_labels_and_molecules()
    keys = units["connectivity_key"].tolist()
    x_morph_all = morphology.to_numpy(dtype=np.float64)
    x_struct_all = base.fingerprints(keys, parent_mols)
    x_meta_all = np.column_stack(
        [np.log1p(units["profile_rows"].to_numpy(float)), units["source_groups"].to_numpy(float)]
    )

    fold_rows = []
    for assay in base.TARGET_ASSAYS:
        valid = units[assay].notna().to_numpy()
        y = units.loc[valid, assay].to_numpy(dtype=int)
        groups = units.loc[valid, "murcko_scaffold"].to_numpy(dtype=object)
        x_struct = x_struct_all[valid]
        x_morph = x_morph_all[valid]
        x_meta = x_meta_all[valid]

        for seed in SEEDS:
            splitter = StratifiedGroupKFold(n_splits=N_SPLITS, shuffle=True, random_state=seed)
            for fold, (train, test) in enumerate(splitter.split(x_struct, y, groups), start=1):
                scaler = StandardScaler()
                train_scaled = scaler.fit_transform(x_morph[train])
                test_scaled = scaler.transform(x_morph[test])
                dmso_scaled = scaler.transform(dmso_center.reshape(1, -1))[0]
                train_activity = np.sqrt(np.mean((train_scaled - dmso_scaled) ** 2, axis=1)).reshape(-1, 1)
                test_activity = np.sqrt(np.mean((test_scaled - dmso_scaled) ** 2, axis=1)).reshape(-1, 1)

                components = min(PCA_COMPONENTS, len(train) - 1, train_scaled.shape[1])
                pca = PCA(n_components=components, svd_solver="randomized", random_state=0)
                train_pca = pca.fit_transform(train_scaled)
                test_pca = pca.transform(test_scaled)

                meta_scaler = StandardScaler()
                train_meta = meta_scaler.fit_transform(x_meta[train])
                test_meta = meta_scaler.transform(x_meta[test])

                matrices = {
                    "structure": (x_struct[train], x_struct[test]),
                    "metadata": (train_meta, test_meta),
                    "activity": (train_activity, test_activity),
                    "pc1": (train_pca[:, :1], test_pca[:, :1]),
                    "morphology64": (train_pca, test_pca),
                    "structure_activity": (
                        np.hstack([x_struct[train], train_activity]),
                        np.hstack([x_struct[test], test_activity]),
                    ),
                    "structure_pc1": (
                        np.hstack([x_struct[train], train_pca[:, :1]]),
                        np.hstack([x_struct[test], test_pca[:, :1]]),
                    ),
                    "fusion64": (
                        np.hstack([x_struct[train], train_pca]),
                        np.hstack([x_struct[test], test_pca]),
                    ),
                }
                for model_name, (x_train, x_test) in matrices.items():
                    probability, converged = fit_probability(x_train, y[train], x_test)
                    fold_rows.append(
                        {
                            "assay": assay,
                            "seed": seed,
                            "fold": fold,
                            "model": model_name,
                            "train_n": len(train),
                            "test_n": len(test),
                            "test_positive": int(y[test].sum()),
                            "scaffold_overlap": len(set(groups[train]) & set(groups[test])),
                            "converged": converged,
                            **scores(y[test], probability),
                        }
                    )

    folds = pd.DataFrame(fold_rows)
    folds.to_csv(HERE / "fold_results.csv", index=False, encoding="utf-8-sig")

    summaries = []
    comparisons = []
    decisions = {}
    for assay, assay_frame in folds.groupby("assay", sort=True):
        for model, model_frame in assay_frame.groupby("model", sort=True):
            row = {"assay": assay, "model": model, "fold_runs": len(model_frame)}
            for metric in ["average_precision", "roc_auc", "brier"]:
                stats = summary(model_frame[metric])
                for key, value in stats.items():
                    row[f"{metric}_{key}"] = value
            summaries.append(row)

        pivot = assay_frame.pivot(index=["seed", "fold"], columns="model", values="average_precision")
        simple_fusion = pivot[["structure_activity", "structure_pc1"]].max(axis=1)
        simple_morph = pivot[["activity", "pc1", "metadata"]].max(axis=1)
        deltas = {
            "fusion64_minus_structure": pivot["fusion64"] - pivot["structure"],
            "fusion64_minus_best_simple_fusion": pivot["fusion64"] - simple_fusion,
            "morphology64_minus_best_simple_morphology": pivot["morphology64"] - simple_morph,
        }
        for name, values in deltas.items():
            comparisons.append({"assay": assay, "comparison": name, **summary(values)})
        challenge = summary(deltas["fusion64_minus_best_simple_fusion"])
        decisions[assay] = {
            "simple_baseline_challenge": (
                "pass" if challenge["median"] > 0.02 and challenge["positive_fraction"] >= 0.8
                else "not_pass"
            ),
            "fusion64_minus_best_simple_fusion_ap": challenge,
        }

    pd.DataFrame(summaries).to_csv(HERE / "model_summary.csv", index=False, encoding="utf-8-sig")
    pd.DataFrame(comparisons).to_csv(HERE / "paired_deltas.csv", index=False, encoding="utf-8-sig")
    result = {
        "status": "exploratory_non_confirmatory",
        "protocol": "protocol.md",
        "dmso_rows_used": dmso_rows,
        "features": len(feature_columns),
        "folds": {"type": "StratifiedGroupKFold", "groups": "Murcko scaffold", "splits": 5, "seeds": SEEDS},
        "decisions": decisions,
        "all_scaffold_overlaps_zero": bool((folds["scaffold_overlap"] == 0).all()),
        "all_models_converged": bool(folds["converged"].all()),
        "boundary": "Morphology activity is a DMSO-centered proxy and not a true cell-count baseline.",
    }
    (HERE / "results.json").write_text(json.dumps(result, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

