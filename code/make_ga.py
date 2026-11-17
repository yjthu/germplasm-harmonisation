"""make_ga.py — graphical abstract for Agricultural Systems.

Elsevier 建议：最小 531×1328 px (h×w)，等比放大即 1062×2656；本脚本按 2× 输出 300 dpi。
左幅：种子系统的三个层级与共享池（组件、层级、系统交互）。
右幅：协调投资路径上的福利洼地（核心结果）。
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Circle

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, os.pardir, 'figures')
OUT = os.path.join(HERE, os.pardir, 'results')
C = {"pool": "#2C6E8F", "hl": "#B5541C", "ok": "#3F7D3F", "bad": "#A03028",
     "ink": "#20242A", "grey": "#8A8F98"}

fig = plt.figure(figsize=(8.85, 3.54), dpi=300)
gs = fig.add_gridspec(1, 2, width_ratios=[1.05, 1.0], wspace=0.16,
                      left=0.015, right=0.985, top=0.84, bottom=0.13)

# ---------------------------------------------------------------- 左：系统示意
ax = fig.add_subplot(gs[0, 0])
ax.set_xlim(0, 10); ax.set_ylim(0, 10); ax.axis("off")

def box(x, y, w, h, text, fc, ec, fs=7.0, tc="white"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.12",
                                fc=fc, ec=ec, lw=1.0))
    ax.text(x + w / 2, y + h / 2, text, ha="center", va="center",
            fontsize=fs, color=tc, linespacing=1.25)

def arrow(x0, y0, x1, y1, color, lw=1.6, style="-|>"):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle=style,
                                 mutation_scale=11, color=color, lw=lw))

box(0.35, 7.55, 3.6, 1.65, "Breeding\nprogrammes", "#EAF1F5", C["pool"], 7.4, C["ink"])
box(0.35, 4.20, 3.6, 1.65, "Seed\nenterprises", "#EAF1F5", C["pool"], 7.4, C["ink"])
box(0.35, 0.85, 3.6, 1.65, "Farms", "#EAF1F5", C["pool"], 7.4, C["ink"])

ax.add_patch(Circle((7.15, 5.15), 1.95, fc="#DCE9F0", ec=C["pool"], lw=1.4))
ax.text(7.15, 5.45, "Shared\ndata pool", ha="center", va="center",
        fontsize=8.6, color=C["ink"], linespacing=1.25)
ax.text(7.15, 4.25, r"$S_\varphi$", ha="center", va="center",
        fontsize=9.5, color=C["ink"])

arrow(3.95, 8.00, 5.62, 6.42, C["pool"])
ax.text(5.00, 7.95, "training data", fontsize=6.6, color=C["ink"], ha="center")
arrow(5.60, 3.60, 3.95, 4.85, C["pool"])
ax.text(3.85, 3.30, r"accuracy $\omega=e^{-\theta D}$", fontsize=6.6,
        color=C["ink"], ha="left")
arrow(2.15, 4.20, 2.15, 2.50, C["grey"])
ax.text(2.35, 3.28, "varieties", fontsize=6.6, color=C["grey"], ha="left")

ax.text(7.15, 8.70, "dilution: worst-data firms enter first",
        fontsize=6.8, color=C["bad"], ha="center")
arrow(7.15, 8.45, 7.15, 7.15, C["bad"], 1.5)
ax.text(7.15, 1.45, "relief: the misalignment\npenalty falls with $c$",
        fontsize=6.8, color=C["ok"], ha="center", linespacing=1.2)
arrow(7.15, 2.05, 7.15, 3.15, C["ok"], 1.5)

ax.text(5.0, 9.75, "three-level seed system, one shared input",
        ha="center", fontsize=8.0, color=C["ink"], style="italic")

# ---------------------------------------------------------------- 右：洼地曲线
bx = fig.add_subplot(gs[0, 1])
d = pd.read_csv(os.path.join(OUT, "A4_curve_China_2023_w_L0.906.csv"))
cv, W = d.iloc[:, 0].values, d.iloc[:, 1].values
r = W / W[0] * 100
bx.plot(cv, r, color=C["pool"], lw=2.0)
bx.axhline(100, color=C["grey"], ls="--", lw=0.9)
bx.fill_between(cv, r, 100, where=(r < 100), color=C["bad"], alpha=0.14, lw=0)

j = int(np.argmin(r))
bx.plot(cv[j], r[j], "o", color=C["hl"], ms=5, mec="white", mew=0.8)
bx.annotate("trough: %.1f%% of $W(0)$\nat $c$ = %.2f" % (r[j] - 100, cv[j]),
            xy=(cv[j], r[j]),
            xytext=(0.24, 114.0), fontsize=7.2, color=C["hl"],
            arrowprops=dict(arrowstyle="->", lw=0.9, color=C["hl"]))
bx.plot(cv[-1], r[-1], "o", color=C["ok"], ms=5, mec="white", mew=0.8)
bx.annotate("terminal gain\n%.2f × $W(0)$" % (r[-1] / 100.0), xy=(cv[-1], r[-1]),
            xytext=(0.70, 205), fontsize=7.2, color=C["ok"],
            arrowprops=dict(arrowstyle="->", lw=0.9, color=C["ok"]))
bx.text(0.03, 103.0, "no harmonisation", fontsize=6.6, color=C["grey"])

bx.set_xlim(0, 1); bx.set_ylim(70, 240)
bx.set_xlabel("harmonisation investment, $c$", fontsize=8)
bx.set_ylabel("welfare, % of $W(0)$", fontsize=8)
bx.tick_params(labelsize=7)
bx.set_title("welfare falls before it rises: the transition trough",
             fontsize=8.0, color=C["ink"], style="italic", pad=6)
for sp in ("top", "right"):
    bx.spines[sp].set_visible(False)

# panel b 高度收缩，使坐标框与左幅示意图的盒子列等高（上沿对齐、x 轴标签不越界）
bb = bx.get_position()
bx.set_position([bb.x0, bb.y0 + bb.height * 0.139, bb.width, bb.height * 0.78])

fig.suptitle("Germplasm harmonisation pays for itself — but a trough arrives first:\n"
             "sequence the relief, and finance the industry through the dip",
             fontsize=9.2, color=C["ink"], y=0.985, linespacing=1.25)

fig.savefig(os.path.join(FIG, "Graphical_abstract.png"), dpi=300)
fig.savefig(os.path.join(FIG, "Graphical_abstract.pdf"))
print("saved Graphical_abstract.png / .pdf")
