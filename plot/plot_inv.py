from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt

csv_path = Path("plot/inv_results.csv") if Path("plot/inv_results.csv").exists() else Path("inv_results.csv")
out_dir = csv_path.parent

df = pd.read_csv(csv_path)

table_df = df.copy()
table_df["CV [%]"] = (table_df["stddev_ns"] / table_df["mean_ns"] * 100.0).round(2)
for col in ["min_ns", "median_ns", "mean_ns", "max_ns", "stddev_ns", "iqr_ns"]:
    table_df[col] = (table_df[col] / 1000.0).round(2)  # [us]

table_df = table_df.rename(columns={
    "field": "Field",
    "method": "Method",
    "min_ns": "Min [µs]",
    "median_ns": "Med [µs]",
    "mean_ns": "Mean [µs]",
    "max_ns": "Max [µs]",
    "stddev_ns": "StdDev [µs]",
    "iqr_ns": "IQR [µs]",
})[["Field", "Method", "Min [µs]", "Med [µs]", "Mean [µs]", "Max [µs]", "StdDev [µs]", "IQR [µs]", "CV [%]"]]

(out_dir / "inverse_table.md").write_text(table_df.to_markdown(index=False))
(out_dir / "inverse_table.tex").write_text(table_df.to_latex(index=False, float_format="%.2f"))

fig, axes = plt.subplots(2, 2, figsize=(13, 9))
fig.suptitle("Multiplicative inverse in $\\mathbb{F}_{p^k}$: EEA vs FLT vs Constant-Time FLT",
             fontsize=14, fontweight="bold")

METHODS = [
    ("gcd",    "o-",  "EEA"),
    ("flt",    "s--", "FLT"),
    ("flt_ct", "^-",  "FLT Montgomery"),
]


def plot_scaling(ax, group_name, xlabel, title):
    sub = df[df["group"] == group_name].sort_values("param_val")
    for m_key, style, label in METHODS:
        m_df = sub[sub["method"] == m_key]
        ax.plot(m_df["param_val"], m_df["median_ns"] / 1e3, style, linewidth=2, markersize=6, label=label)
    #ax.set_yscale("log")
    ax.set_title(title, fontsize=11)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Median runtime [µs]")
    ax.grid(True, which="both", linestyle=":", alpha=0.6)
    ax.legend()

def plot_grouped_bars(ax, sub_df, raw_labels, display_labels, title):
    x = list(range(len(raw_labels)))
    width = 0.26
    for idx, (m_key, _, label) in enumerate(METHODS):
        m_df = sub_df[sub_df["method"] == m_key].set_index("field").reindex(raw_labels)
        ax.bar([i + (idx - 1) * width for i in x], m_df["median_ns"] / 1e3, width=width, label=label)

    ax.set_yscale("log")
    ax.set_title(title, fontsize=11)
    ax.set_xticks(x)
    ax.set_xticklabels(display_labels, rotation=15, ha="right")
    ax.set_ylabel("Median runtime [µs] (log scale)")
    ax.grid(True, which="both", axis="y", linestyle=":", alpha=0.6)
    ax.legend()

plot_scaling(axes[0, 0], "Fp", r"$p$", r"$\mathbb{F}_p$")

plot_scaling(axes[0, 1], "F2m", "$k$", r"$\mathbb{F}_{2^k}$")

fpk_sub = df[df["group"] == "Fpk"]
plot_grouped_bars(
    axes[1, 0],
    fpk_sub,
    ["F_5^3", "F_p30^4", "F_p30^8", "F_p255^2"],
    [r"$\mathbb{F}_{5^3}$", r"$\mathbb{F}_{p_{30}^4}$", r"$\mathbb{F}_{p_{30}^8}$", r"$\mathbb{F}_{p_{255}^2}$"],
    r"C. Extension fields $\mathbb{F}_{p^k}$ ($p > 2, k > 1$)",
)

ct_rows = pd.concat([
    df[df["field"] == "F_p255"],
    df[df["field"] == "F_p255 [x=2]"],
    df[df["field"] == "F_p30^8"],
    df[df["field"] == "F_p30^8 [x=1]"],
])
plot_grouped_bars(
    axes[1, 1],
    ct_rows,
    ["F_p255", "F_p255 [x=2]", "F_p30^8", "F_p30^8 [x=1]"],
    [r"$\mathbb{F}_{p_{255}}$", r"$\mathbb{F}_{p_{255}}$ [$x=2$]", r"$\mathbb{F}_{p_{30}^8}$", r"$\mathbb{F}_{p_{30}^8}$ [$x=1$]"],
    "D. Input dependence: random dense vs trivial element",
)

plt.tight_layout()
plt.savefig(out_dir / "inverse_analysis.pdf", bbox_inches="tight")
plt.close(fig)
