"""Plot aggregate estimates from the three private combined model summaries."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def plot_combined(results, figure):
    scales = [5, 10, 20]
    rows = []
    for km in scales:
        data = pd.read_csv(
            results / f"aim3_combined_{km}km" / "Aim3_combined_county_models_restricted.csv"
        )
        rows.append(data.loc[data["Outcome"].eq("SSc")].set_index("Model"))
    fig, ax = plt.subplots(figsize=(9, 2.5), layout="constrained")
    for model, label, color, offset in [
        ("LAG", "Spatial lag", "#254d72", -0.12),
        ("ERROR", "Spatial error", "#b15e38", 0.12),
    ]:
        values = [t.loc[model, "Coefficient"] for t in rows]
        ci = [1.96 * t.loc[model, "SE"] for t in rows]
        ax.errorbar(np.arange(len(scales)) + offset, values, yerr=ci, fmt="o",
                    color=color, capsize=4, label=label)
    ax.axhline(0, color="#666666", linewidth=0.8)
    ax.set_xticks(range(len(scales)), [f"{km} km" for km in scales])
    ax.set_ylabel("SSc model coefficient")
    ax.set_xlabel("Distance-decay scale")
    ax.legend(frameon=False, loc="upper left")
    fig.savefig(figure, dpi=260)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("figure", type=Path)
    args = parser.parse_args()
    plot_combined(args.results, args.figure)
