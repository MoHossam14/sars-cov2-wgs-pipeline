import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

depth = pd.read_csv("results/depth.tsv", sep="\t", names=["chrom", "pos", "depth"])
mean_d = depth["depth"].mean()

# High-confidence PASS SNPs from bcftools
snps = [
    (3037,  "C>T"),
    (3768,  "C>T"),
    (14408, "C>T"),
    (23403, "A>G\n(D614G)"),
    (23587, "G>C"),
    (27737, "C>T"),
    (27997, "A>G"),
    (28881, "GGG>AAC"),
]

# Key hallmark positions to label explicitly
labels = {
    3037:  ("3037\nC>T", 785),
    14408: ("14408\nC>T", 785),
    23403: ("23403\nA>G (D614G)", 785),
    28881: ("28881–28883\nGGG>AAC", 785),
}

fig, ax = plt.subplots(figsize=(11, 5.2))
ax.fill_between(depth["pos"], depth["depth"], color="#1F77B4", alpha=0.22)
ax.plot(depth["pos"], depth["depth"], color="#1F77B4", linewidth=0.7)
ax.axhline(mean_d, color="#2CA02C", linestyle="--", linewidth=1.15)
ax.axhline(10, color="#FF7F0E", linestyle=":", linewidth=1.2)

# Mark all detected PASS SNP positions
for pos, _ in snps:
    ax.axvline(pos, color="#D62728", alpha=0.45, linewidth=0.95, zorder=2)

# Add crisp pill-boxed labels on top of vertical lines
for pos, (text, y_pos) in labels.items():
    ax.text(
        pos, y_pos, text,
        color="#991B1B", fontsize=7.5, fontweight="bold",
        ha="center", va="center", zorder=5,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor="#D62728", alpha=0.95, lw=0.7),
    )

# Clean horizontal legend placed outside the plot area (zero overlap)
handles = [
    Line2D([0], [0], color="#1F77B4", lw=1.2, label="Sequencing depth"),
    Line2D([0], [0], color="#2CA02C", lw=1.2, ls="--", label=f"Mean depth ({mean_d:.1f}x)"),
    Line2D([0], [0], color="#FF7F0E", lw=1.2, ls=":", label="Min filter (10x)"),
    Line2D([0], [0], color="#D62728", lw=1.2, alpha=0.7, label="PASS SNP (n=10)"),
]
ax.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 1.01),
          ncol=4, frameon=False, fontsize=8.8)

ax.set_xlabel("Genome Position on MN908947.3 (bp)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("Read Depth (x)", fontsize=10.5, fontweight="bold")
ax.set_title("SARS-CoV-2 (CV1537) Sequencing Coverage & High-Confidence SNPs\n(99.74% >= 1x, 97.70% >= 10x; 10 PASS SNPs, 0 Indels)",
             fontsize=11.5, fontweight="bold", pad=28)
ax.set_xlim(0, 29903)
ax.set_ylim(0, 860)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(True, linestyle=":", alpha=0.35)

plt.tight_layout()
plt.savefig("results/coverage_and_variants.png", dpi=300, bbox_inches="tight")
print("Updated results/coverage_and_variants.png")
