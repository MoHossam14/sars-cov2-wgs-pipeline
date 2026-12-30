import pandas as pd
import matplotlib.pyplot as plt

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

fig, ax = plt.subplots(figsize=(10.5, 4.8))
ax.fill_between(depth["pos"], depth["depth"], color="#1F77B4", alpha=0.22)
ax.plot(depth["pos"], depth["depth"], color="#1F77B4", linewidth=0.7, label="Sequencing depth")
ax.axhline(mean_d, color="#2CA02C", linestyle="--", linewidth=1.1, label=f"Mean depth ({mean_d:.1f}x)")
ax.axhline(10, color="#FF7F0E", linestyle=":", linewidth=1.1, label="Min filter threshold (10x)")

# Mark detected PASS SNPs
for idx, (pos, label) in enumerate(snps):
    ax.axvline(pos, color="#D62728", alpha=0.45, linewidth=0.9, linestyle="-")
    if pos in (3037, 14408, 23403, 28881):
        y_pos = 760 if pos in (3037, 23403) else 690
        ax.text(pos, y_pos, f"{pos}\n{label}", color="#991B1B",
                fontsize=7.2, fontweight="bold", ha="center", va="top")

ax.set_xlabel("Genome Position on MN908947.3 (bp)", fontsize=10.5, fontweight="bold")
ax.set_ylabel("Read Depth (x)", fontsize=10.5, fontweight="bold")
ax.set_title("SARS-CoV-2 (CV1537) Sequencing Coverage & High-Confidence SNPs\n(99.74% >= 1x, 97.70% >= 10x; 10 PASS SNPs, 0 Indels)",
             fontsize=11.5, fontweight="bold", pad=10)
ax.set_xlim(0, 29903)
ax.set_ylim(0, 820)
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.grid(True, linestyle=":", alpha=0.35)
ax.legend(loc="upper left", frameon=True, facecolor="white", edgecolor="#DDDDDD", fontsize=8.5)

plt.tight_layout()
plt.savefig("results/coverage_and_variants.png", dpi=300, bbox_inches="tight")
print("Saved results/coverage_and_variants.png")
