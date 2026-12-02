"""Class prediction of the original Biosynfoni study (its Fig. 3b), original patterns vs all 13 pattern variants;
the F1 scores per class and fold are Fig. 2b of the brief report.

Reproduces random_forest() of experiments/3_classification.py (multilabel Random Forest, n_estimators=1000,
max_depth=100, 5-fold KFold with shuffle=True and random_state=42) and the F1 evaluation of
experiments/4_visualisations.ipynb (prediction = probability > 0.5, F1 per class and fold). Differences to the
original: only the two Biosynfoni pattern sets are compared, the Random Forests get random_state=42 (reproducible
runs) and n_jobs (speed); neither changes the method.

Usage: python3 -I classification.py <data folder> <output folder> [n_jobs]
Inputs (in the data folder): input/chebi_labelled_compounds.tsv (classes),
counts/chebi_labelled_original.tsv and counts/chebi_labelled_variants.tsv (counts of the stand-alone Biosynfoni fingerprinter; the
original counts equal those of the Python reference implementation for all compounds).
"""
import re
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import (average_precision_score, f1_score, precision_score, recall_score,
                             roc_auc_score)
from sklearn.model_selection import KFold

FINGERPRINTS = {"original": "counts/chebi_labelled_original.tsv", "variant": "counts/chebi_labelled_variants.tsv"}
COLOURS = {"original": "#c25e00", "variant": "#2b5a8c"}
PARAMETERS = {"n_estimators": 1000, "max_depth": 100}


def multilabel_and_dict(classifications):
    classes = set(";".join(map(str, classifications)).split(";"))
    class_to_id = {class_: i for i, class_ in enumerate(sorted(classes))}
    id_to_class = {i: class_ for class_, i in class_to_id.items()}
    array = np.zeros((len(classifications), len(classes)), dtype=int)
    for i, classification in enumerate(classifications):
        for class_ in re.split(r"[;,]", classification):
            array[i, class_to_id[class_]] = 1
    return array, id_to_class


def kfold_performance(X, y, n_jobs, **kwargs):
    importances = []
    probabilities, ks = np.empty(y.shape), np.empty(y.shape[0], dtype=int)
    for k, (train, test) in enumerate(KFold(shuffle=True, random_state=42).split(X)):
        classifier = RandomForestClassifier(random_state=42, n_jobs=n_jobs, **kwargs).fit(X[train], y[train])
        importances.append(classifier.feature_importances_)
        probabilities[test] = np.transpose(np.array(classifier.predict_proba(X[test]))[:, :, 1])
        ks[test] = k
        print(f"  fold {k} done", flush=True)
    return np.array(importances), probabilities, ks


def main(data_dir: Path, out_dir: Path, n_jobs: int = -1):
    out_dir.mkdir(parents=True, exist_ok=True)
    compounds = pd.read_csv(data_dir / "input/chebi_labelled_compounds.tsv", sep="\t", dtype=str)
    ids, classifications = compounds["chebi_id"].to_numpy(), compounds["classes"].to_numpy()
    y, id_to_class = multilabel_and_dict(classifications)
    print(f"{len(ids)} compounds, classes: {list(id_to_class.values())}")
    rows = []
    importance_rows = []
    for fp_name, file_name in FINGERPRINTS.items():
        counts = pd.read_csv(data_dir / file_name, sep="\t", index_col=0)
        assert list(counts.index) == list(ids)
        X = counts.to_numpy(dtype=int)
        print(f"{fp_name}: X {X.shape}", flush=True)
        importances, probas, ks = kfold_performance(X, y, n_jobs, **PARAMETERS)
        np.savetxt(out_dir / f"{fp_name}_proba.tsv", probas, delimiter="\t", fmt="%.3f")
        np.savetxt(out_dir / "ks.csv", ks, fmt="%d")
        preds = (probas > 0.5).astype(int)
        for k in range(5):
            in_fold = ks == k
            for c, class_name in id_to_class.items():
                yt, yp, pr = y[in_fold, c], preds[in_fold, c], probas[in_fold, c]
                rows.append({"fingerprint": fp_name, "k": k, "class": class_name,
                             "precision": precision_score(yt, yp, zero_division=0),
                             "recall": recall_score(yt, yp, zero_division=0),
                             "f1": f1_score(yt, yp, zero_division=0),
                             "roc_auc": roc_auc_score(yt, pr),
                             "average_precision": average_precision_score(yt, pr)})
        for k, imp in enumerate(importances):
            importance_rows.append({"fingerprint": fp_name, "k": k, **{f"key_{i:02d}": v for i, v in enumerate(imp)}})
    metrics = pd.DataFrame(rows)
    metrics.to_csv(out_dir / "classification_metrics_per_fold.tsv", sep="\t", index=False)
    pd.DataFrame(importance_rows).to_csv(out_dir / "feature_importances_per_fold.tsv", sep="\t", index=False)
    summary = metrics.groupby(["class", "fingerprint"])[["f1", "precision", "recall", "roc_auc", "average_precision"]].agg(["mean", "std"])
    summary.to_csv(out_dir / "classification_summary.tsv", sep="\t")
    f1 = metrics.pivot_table(index=["class", "k"], columns="fingerprint", values="f1")
    paired = (f1["variant"] - f1["original"]).groupby("class").agg(["mean", "min", "max"])
    paired.to_csv(out_dir / "f1_difference_variant_minus_original.tsv", sep="\t")
    print(metrics.groupby(["class", "fingerprint"])["f1"].agg(["mean", "std"]).round(3).to_string())
    print("\nF1 variant - original (paired by fold):\n" + paired.round(3).to_string())
    plot_f1(metrics, list(id_to_class.values()), out_dir / "f1_score_original_vs_variant.png")


def plot_f1(metrics, classes, path):
    """Strip plot as in Fig. 3b: one column per class, one dot per fold and fingerprint."""
    fig, axes = plt.subplots(1, len(classes), figsize=(1.1 * len(classes) + 1.6, 2.6), sharey=True)
    for ax, class_name in zip(axes, classes):
        for x, fp_name in enumerate(FINGERPRINTS):
            values = metrics[(metrics["class"] == class_name) & (metrics["fingerprint"] == fp_name)]["f1"]
            ax.scatter([x] * len(values), values, s=40, alpha=0.4, color=COLOURS[fp_name], edgecolors="none")
        ax.set_xticks(range(len(FINGERPRINTS)), list(FINGERPRINTS), rotation=90, fontsize=8)
        ax.set_xlim(-0.6, len(FINGERPRINTS) - 0.4)
        ax.set_title(class_name.replace("_", "\n").replace("phenylpropanoid", "phenyl-\npropanoid"), fontsize=8, fontweight="semibold")
        ax.grid(True, axis="y", linestyle="--", alpha=0.5)
        ax.tick_params(size=0)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
    axes[0].set_ylabel("F1 score")
    axes[0].set_ylim(0.71, 1.03)
    fig.subplots_adjust(wspace=0)
    fig.savefig(path, dpi=300, bbox_inches="tight")


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else -1)
