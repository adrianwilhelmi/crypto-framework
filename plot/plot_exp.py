from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

csv_path = Path("plot/exp_results.csv") if Path("plot/exp_results.csv").exists() else Path("exp_results.csv")
out_path = Path("plot/constant_time_analysis.pdf") if Path("plot").exists() else Path("constant_time_analysis.pdf")

df = pd.read_csv(csv_path)

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
fig.suptitle("Naive algorithms in comparison with Montgomery's Ladder", fontsize=14, fontweight="bold")

def plot_line_group(ax, group_name, x_col, xlabel, title, scale=1e3, unit="µs"):
    sub = df[df["group"] == group_name].sort_values(x_col)
    for method, style in [("pow_naive", "o--"), ("pow_ct", "s-"), ("mul_naive", "o--"), ("mul_ct", "s-")]:
        m_df = sub[sub["method"] == method]
        if m_df.empty:
            continue
        x = m_df[x_col]
        med = m_df["median_ns"] / scale
        iqr = m_df["iqr_ns"] / scale
        ax.plot(x, med, style, linewidth=2, markersize=6, label=method)
        ax.fill_between(x, med - iqr / 2.0, med + iqr / 2.0, alpha=0.18)

    ax.set_title(title, fontsize=11)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(f"Median runtime ± IQR/2 [{unit}]")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend()


def plot_bar_group(ax, group_name, naive_method, ct_method, title, scale=1e6, unit="ms"):
    sub = df[df["group"] == group_name]
    labels = sub["label"].drop_duplicates().tolist()

    naive_df = sub[sub["method"] == naive_method].set_index("label").reindex(labels)
    ct_df = sub[sub["method"] == ct_method].set_index("label").reindex(labels)

    x = list(range(len(labels)))
    width = 0.36

    ax.bar(
        [i - width / 2 for i in x],
        naive_df["median_ns"] / scale,
        yerr=(naive_df["iqr_ns"] / 2.0) / scale,
        capsize=3,
        width=width,
        label=naive_method,
    )
    ax.bar(
        [i + width / 2 for i in x],
        ct_df["median_ns"] / scale,
        yerr=(ct_df["iqr_ns"] / 2.0) / scale,
        capsize=3,
        width=width,
        label=ct_method,
    )

    ax.set_title(title, fontsize=11)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=15, ha="right")
    ax.set_ylabel(f"Median runtime ± IQR/2 [{unit}]")
    ax.grid(True, axis="y", linestyle=":", alpha=0.6)
    ax.legend()


plot_line_group(
    axes[0, 0],
    "Fp_bitlen",
    "bit_len",
    "Exponent bit length [bits]",
    r"$\mathbb{F}_{p_{255}}$: runtime as function of exponent bit length (HW = 1)",
)

plot_line_group(
    axes[0, 1],
    "Fp_hw",
    "hw",
    "Hamming weight (number of 1s)",
    r"$\mathbb{F}_{p_{255}}$: runtime as function of Hamming weight (256-bit)",
)

plot_bar_group(
    axes[1, 0],
    "EC_Fp255",
    "mul_naive",
    "mul_ct",
    r"Curve $E(\mathbb{F}_{p_{255}})$: scalar multiplication (64-bit)",
)

plot_bar_group(
    axes[1, 1],
    "EC_F2_163",
    "mul_naive",
    "mul_ct",
    r"Binary curve $E(\mathbb{F}_{2^{163}})$: scalar multiplication (64-bit)",
)

plt.tight_layout()
plt.savefig(out_path, bbox_inches="tight")
plt.close(fig)
