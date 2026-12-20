import pandas as pd
import matplotlib.pyplot as plt
df = pd.read_csv("run_log.csv")
df = df.sort_values("best_affinity_kcal_mol", ascending=False)
colors = ["green" if "E20" in name else "steelblue" for name in df["ligand"]]
fig, ax = plt.subplots(figsize=(8, 4.5))
bars = ax.barh(df["ligand"], df["best_affinity_kcal_mol"], color=colors)
ax.set_xlabel("Vina score (kcal/mol), more negative = stronger predicted binding")
ax.set_title("Human AChE (4EY7) docking panel")
for bar in bars:
    value = bar.get_width()
    ax.text(value, bar.get_y() + bar.get_height() / 2, f"{value:.2f}", va="center")
plt.tight_layout()
plt.savefig("affinity_comparison.png", dpi=300)
print("Saved affinity_comparison.png")