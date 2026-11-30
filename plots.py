import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

# ============================================================
# Читаем данные
# ============================================================

df = pd.read_csv("summary.csv", dtype={"q": str, "k": int})
df["p_theor"] = df["p_theor"].astype(float)
df["p_exp"]   = df["p_exp"].astype(float)

# Средние по 5 trial для каждого k
g = df.groupby("k").agg(
    p_theor_mean=("p_theor", "mean"),
    p_exp_mean  =("p_exp",   "mean"),
).reset_index()

# ============================================================
# График: p от k
# ============================================================

fig, ax = plt.subplots(figsize=(10, 6))

# теоретическая кривая
ax.plot(g["k"], g["p_theor_mean"], "o-", color="steelblue",
        markersize=10, linewidth=2,
        label="Теория: p = φ(q)/q")

# экспериментальная кривая
ax.plot(g["k"], g["p_exp_mean"], "s--", color="orange",
        markersize=8, linewidth=1.5,
        label="Эксперимент: p = 1 − (1 − P̂)^(1/N)")

# отдельные точки (все trial, полупрозрачные)
for _, row in df.iterrows():
    ax.scatter(row["k"] - 0.1, row["p_theor"], color="steelblue",
               alpha=0.3, s=25, zorder=1)
    ax.scatter(row["k"] + 0.1, row["p_exp"], color="orange",
               alpha=0.3, s=25, zorder=1)

ax.set_xlabel("k — число простых делителей q", fontsize=12)
ax.set_ylabel("p — вероятность успеха одного раунда", fontsize=12)
ax.set_title("Зависимость вероятности успеха от структуры q", fontsize=13)
ax.set_xticks(range(1, int(df["k"].max()) + 1))
ax.legend(fontsize=11)
ax.grid(alpha=0.3)

plt.tight_layout()
plt.savefig("p_vs_k.png", dpi=150, bbox_inches="tight")
plt.close()
print("saved p_vs_k.png")