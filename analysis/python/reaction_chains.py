"""Biosynfoni similarity along the biosynthetic reaction chains of the original study (its Fig. 2c), original
patterns vs all 12 pattern variants; the ridge plot is Fig. S13 (Additional file 2) of the brief report.

Reproduces experiments/2_biosynthetic_distance.py: compound pairs (x, x+n) with n = 1..6 reactions between them,
counted (multiset) Tanimoto similarity, randomly shuffled pairs as control (each pair column sampled independently,
fraction 1/6 of all pairs), pairs with a missing structure dropped. Similarity -1 (both fingerprints empty) is shown
as 0, as in experiments/4_visualisations.ipynb. Differences to the original: the chains come from the published
SMILES table (Zenodo 14791205) instead of MetaCyc compound IDs, so a chain position without structure is an empty
cell; the random control gets random_state=42. Only the two Biosynfoni pattern sets are compared.

Usage: python3 -I reaction_chains.py <data folder> <output folder>
Inputs (in the data folder): input/biosynthetic_chains_smiles.tsv, input/chain_molecules.tsv,
counts/chain_molecules_original.tsv and counts/chain_molecules_variants.tsv (counts of the stand-alone Biosynfoni fingerprinter; the
original counts equal those of the Python reference implementation for all molecules).
"""
import csv
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr
from sklearn.metrics import roc_auc_score

MAX_SEPARATION = 6
FINGERPRINTS = {"original": "counts/chain_molecules_original.tsv", "variant": "counts/chain_molecules_variants.tsv"}
COLOURS = {"original": "#c25e00", "variant": "#2b5a8c"}
LABELS = {"original": "original patterns", "variant": "all 12 variants"}
LINESTYLES = {"original": "-", "variant": "--"}


def counted_tanimoto(fp1, fp2):
    denom = float(np.sum(np.maximum(fp1, fp2)))
    return -1.0 if denom == 0 else float(np.sum(np.minimum(fp1, fp2))) / denom


def read_chains(path):
    chains = []
    for row in csv.reader(open(path), delimiter="\t"):
        last = max([i for i, s in enumerate(row) if s], default=-1)
        chains.append([s if s else None for s in row[:last + 1]])
    return chains


def read_fingerprints(data_dir, file_name):
    molecules = pd.read_csv(data_dir / "input/chain_molecules.tsv", sep="\t", dtype={"smiles": str})
    counts = pd.read_csv(data_dir / file_name, sep="\t", index_col=0)
    assert list(counts.index) == list(molecules["molecule_index"])
    return {s: row for s, row in zip(molecules["smiles"], counts.to_numpy(dtype=int))}


def pairs_per_separation(chains):
    records = []
    for sep in range(1, MAX_SEPARATION + 1):
        for chain_id, chain in enumerate(chains):
            for i in range(len(chain) - sep):
                records.append({"chain": chain_id, "mol1": chain[i], "mol2": chain[i + sep], "separation": sep})
    pairs = pd.DataFrame.from_records(records)
    random_pairs = pd.DataFrame({col: pairs[col].sample(frac=1 / MAX_SEPARATION, random_state=42 + j).values
                                 for j, col in enumerate(pairs.columns)})
    random_pairs["separation"] = -1
    return pd.concat([pairs, random_pairs], axis=0, ignore_index=True)


def main(data_dir: Path, out_dir: Path):
    out_dir.mkdir(parents=True, exist_ok=True)
    chains = read_chains(data_dir / "input/biosynthetic_chains_smiles.tsv")
    pairs = pairs_per_separation(chains)
    for fp_name, file_name in FINGERPRINTS.items():
        fps = read_fingerprints(data_dir, file_name)
        pairs[fp_name] = [counted_tanimoto(fps[a], fps[b]) if a in fps and b in fps else np.nan
                          for a, b in zip(pairs["mol1"], pairs["mol2"])]
    pairs = pairs.dropna(subset=list(FINGERPRINTS), how="all")
    pairs.to_csv(out_dir / "biosynthetic_distances.tsv", sep="\t", index=False)
    plot_values = pairs.replace({fp: {-1.0: 0.0} for fp in FINGERPRINTS})

    summary = plot_values.groupby("separation")[list(FINGERPRINTS)].agg(["count", "mean", "median"])
    summary.to_csv(out_dir / "similarity_per_separation.tsv", sep="\t")
    related = plot_values[plot_values["separation"] > 0]
    random_control = plot_values[plot_values["separation"] == -1]
    stats = []
    for fp_name in FINGERPRINTS:
        rho, p = spearmanr(related["separation"], related[fp_name])
        row = {"fingerprint": fp_name, "spearman_rho_separation_vs_similarity": rho, "p_value": p,
               "mean_random": random_control[fp_name].mean()}
        for sep in range(1, MAX_SEPARATION + 1):
            values = plot_values[plot_values["separation"] == sep][fp_name]
            labels = np.r_[np.ones(len(values)), np.zeros(len(random_control))]
            row[f"auc_vs_random_n{sep}"] = roc_auc_score(labels, np.r_[values, random_control[fp_name]])
        stats.append(row)
    stats = pd.DataFrame(stats)
    stats.to_csv(out_dir / "separation_statistics.tsv", sep="\t", index=False)
    print(f"{len(chains)} chains, {len(related)} related pairs, {len(random_control)} random pairs")
    print(summary.round(3).to_string())
    print(stats.round(3).T.to_string())
    plot_ridges(plot_values, out_dir / "biosynthetic_similarity_original_vs_variant.png")


def plot_ridges(df, path):
    """Ridge plot as in Fig. 2c: one row per number of reactions plus the random pairs, one KDE per fingerprint."""
    groups = list(range(1, MAX_SEPARATION + 1)) + [-1]
    xs = np.linspace(0, 1, 400)
    fig, axes = plt.subplots(len(groups), 1, figsize=(6, 0.75 * len(groups) + 0.8), sharex=True)
    for ax, sep in zip(axes, groups):
        sub = df[df["separation"] == sep]
        for fp_name in FINGERPRINTS:
            values = sub[fp_name].dropna().values
            with np.errstate(all="ignore"):  # spurious BLAS warnings of numpy 2 on macOS
                density = gaussian_kde(values)(xs)
            ax.fill_between(xs, density, alpha=0.12, color=COLOURS[fp_name], lw=0)
            ax.plot(xs, density, color=COLOURS[fp_name], ls=LINESTYLES[fp_name], lw=1.5, label=LABELS[fp_name])
        ax.axhline(0, color="grey", lw=1)
        ax.set_yticks([])
        ax.text(-0.02, 0.15, str(sep) if sep > 0 else "random\npairs", transform=ax.transAxes, ha="right",
                va="center", fontsize=10, fontweight="medium")
        ax.text(1.01, 0.15, f"n={len(sub)}", transform=ax.transAxes, ha="left", va="center", fontsize=8)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
    # legend above the first row, with some distance to the curves
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, fontsize=9, title_fontsize=9, ncol=2, frameon=False,
               loc="lower center", bbox_to_anchor=(0.5, 1.0))
    fig.subplots_adjust(top=0.97, hspace=0.35)
    axes[-1].set_xlabel("counted Tanimoto similarity")
    fig.text(0.0, 0.5, "biosynthetic steps", rotation="vertical", ha="center", va="center", fontsize=11)
    fig.savefig(path, dpi=300, bbox_inches="tight", pad_inches=0.15)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
