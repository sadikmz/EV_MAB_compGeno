#!/usr/bin/env python3
"""Generate Figure 6: Biological Process GO-term heatmap for candidate species-specific genes."""

import argparse
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns


def generate_heatmap(panel_a_csv: Path, panel_b_csv: Path, output_prefix: Path) -> None:
    panel_a = pd.read_csv(panel_a_csv)
    panel_b = pd.read_csv(panel_b_csv)

    heatmap_a = panel_a[["Description", "Mazia", "Bedadeti"]].set_index("Description")
    heatmap_b = panel_b[["Description", "MA", "MB"]].set_index("Description")

    fig, axes = plt.subplots(1, 2, figsize=(10, 6))
    cmap = sns.color_palette("coolwarm", as_cmap=True)

    ax1 = axes[0]
    sns.heatmap(
        heatmap_a,
        annot=True,
        fmt="d",
        cmap=cmap,
        linewidths=0.5,
        linecolor="white",
        annot_kws={"size": 11},
        cbar_kws={
            "location": "left",
            "shrink": 0.3,
            "label": "Gene count",
            "anchor": (0.9, 0.9),
            "pad": 0.05,
            "ticks": [0, 2, 4, 6, 8],
        },
        ax=ax1,
    )
    ax1.set_title(
        r"A) $\it{E.\ ventricosum}$ (EV) specific genes"
        "\nwith GO-terms associated with biological processes",
        fontsize=11,
        loc="left",
    )
    ax1.set_xlabel("")
    ax1.set_ylabel("")
    ax1.yaxis.tick_right()
    ax1.tick_params(axis="y", rotation=0, labelsize=11)
    ax1.tick_params(axis="x", rotation=0)

    ax2 = axes[1]
    sns.heatmap(
        heatmap_b,
        annot=True,
        fmt="d",
        cmap=cmap,
        linewidths=0.5,
        linecolor="white",
        annot_kws={"size": 12},
        cbar_kws={
            "location": "left",
            "shrink": 0.3,
            "pad": 0.05,
            "anchor": (0.9, 0.9),
            "ticks": [0, 5, 10, 15, 20],
        },
        ax=ax2,
    )
    ax2.set_title(
        r"B) $\it{M.\ acuminata}$ (MA) and $\it{M.\ balbisiana}$ (MB)-specific genes"
        "\nwith GO-terms associated with biological processes",
        fontsize=11,
        loc="left",
    )
    ax2.set_xlabel("")
    ax2.set_ylabel("")
    ax2.yaxis.tick_right()
    ax2.tick_params(axis="y", rotation=0, labelsize=11)
    ax2.tick_params(axis="x", rotation=0)

    plt.tight_layout()
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{output_prefix}.png", dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{output_prefix}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"Saved: {output_prefix}.png and {output_prefix}.pdf")


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description="Generate Figure 6 GO Biological Process heatmap")
    parser.add_argument(
        "--panel-a",
        type=Path,
        default=base_dir / "data" / "Figure_6_Panel_A_enset_GO_terms.csv",
        help="Panel A CSV (Enset GO Biological Process counts)",
    )
    parser.add_argument(
        "--panel-b",
        type=Path,
        default=base_dir / "data" / "Figure_6_Panel_B_musa_GO_terms.csv",
        help="Panel B CSV (Musa GO Biological Process counts)",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=base_dir / "output" / "Figure_6_GO_term_heatmap",
        help="Output path prefix (without extension)",
    )
    args = parser.parse_args()
    generate_heatmap(args.panel_a, args.panel_b, args.output)


if __name__ == "__main__":
    main()
