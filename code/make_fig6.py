"""
make_fig6.py — Fig. 5：三种顺序与联邦路径。

面板与正文 §3.5 的引用顺序一致：
  (a) 三种顺序下的福利路径
  (b) 四条联邦路径相对各自起点的缺口

过渡桥 B(T) 不属于"顺序"这一主题，已并入 Fig. 6(c)（成本、速度与过渡融资），
与 §3.9 的引用位置对应；该面板由 make_figs_v2.py 绘制。

数据：A10c_paths.csv / A10_paths.csv
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
FIG = os.path.join(CODE, os.pardir, 'figures')
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.2, 'axes.linewidth': 0.6,
    'axes.labelsize': 7.2, 'axes.titlesize': 7.8, 'legend.fontsize': 6.0,
    'xtick.labelsize': 6.8, 'ytick.labelsize': 6.8,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'lines.linewidth': 1.2, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False,
})
C = {'S': '#555555', 'E': '#2E6E4E', 'L': '#B03A2E',
     'P0': '#8C8C8C', 'P1': '#3F6FA8', 'P2': '#C4553A', 'P3': '#2E6E4E'}


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, f'{name}.{ext}'))
    plt.close(fig)
    print('saved', name)


def plabel(ax, letter, text, pad=10, dx=-0.20):
    """面板编号：粗体小写字母，独立放在整个子图（含左侧刻度与轴标签区）的左上角。"""
    ax.set_title(text, loc='center', pad=pad)
    ax.annotate(letter, xy=(dx, 1.0), xycoords='axes fraction',
                xytext=(0, pad), textcoords='offset points',
                fontsize=8.2, fontweight='bold', ha='left', va='bottom',
                annotation_clip=False, clip_on=False, zorder=10)


paths = pd.read_csv(os.path.join(OUT, 'A10c_paths.csv'))
fed = pd.read_csv(os.path.join(OUT, 'A10_paths.csv'))

fig = plt.figure(figsize=(5.9, 2.5))
gs = fig.add_gridspec(1, 2, width_ratios=[1.12, 1.0], wspace=0.40,
                      left=0.085, right=0.985, top=0.87, bottom=0.20)

# ---------------------------------------------------------------- (a) orderings
a = fig.add_subplot(gs[0, 0])
lab = {'S simultaneous': ('simultaneous', C['S'], '-'),
       'E elite first': ('elite block first', C['E'], '-'),
       'L tail first': ('tail first', C['L'], '-')}
for key, (name, col, ls) in lab.items():
    g = paths[paths.path == key].sort_values('p')
    y = g['W_mean'].values / g['W_mean'].iloc[0] * 100
    a.plot(g['p'], y, ls, color=col, label=name)
    j = int(np.argmin(y))
    a.plot([g['p'].iloc[j]], [y[j]], 'o', color=col, ms=3.0)
    a.annotate('%+.1f%%' % (y[j] - 100.0), xy=(g['p'].iloc[j], y[j]),
               xytext=(0, -9), textcoords='offset points', fontsize=5.6,
               color=col, ha='center', va='top')
a.axhline(100, color='#AAAAAA', lw=0.7, zorder=0)
a.set_xlabel('programme progress $p$')
a.set_ylabel('welfare (% of $W(0)$)')
plabel(a, 'a', 'The order of relief')
a.legend(frameon=False, loc='upper left', handlelength=1.3,
         borderpad=0.15, labelspacing=0.22, bbox_to_anchor=(0.0, 1.0))
a.set_xlim(0, 1)
a.set_ylim(58, 245)

# ---------------------------------------------------------------- (b) federation
b = fig.add_subplot(gs[0, 1])
fedlab = {'P0 single region (CN)': ('one region', C['P0'], '-'),
          'P1 all at once (CN+IN)': ('all at once', C['P1'], '-'),
          'P2 geographic two-stage': ('geography first', C['P2'], '-'),
          'P3 quality-tier two-stage': ('elite block first', C['P3'], '-')}
for key, (name, col, ls) in fedlab.items():
    g = fed[fed.path == key].sort_values('p')
    short = (g['W_mean'].values - g['W_mean'].iloc[0]) * 1000
    b.plot(g['p'], short, ls, color=col, label=name)
    j = int(np.argmin(short))
    b.plot([g['p'].iloc[j]], [short[j]], 'o', color=col, ms=3.0, zorder=5)
b.axhline(0, color='#333333', lw=0.7)
b.set_xlabel('programme progress $p$')
b.set_ylabel('welfare vs $W(0)$\n($10^{-3}$ m RMB per firm)')
plabel(b, 'b', 'Federated paths', dx=-0.26)
b.legend(frameon=False, loc='upper left', handlelength=1.3, fontsize=5.7,
         borderpad=0.15, labelspacing=0.22, bbox_to_anchor=(0.075, 1.02))
b.set_xlim(0, 1)
b.set_ylim(-28, 100)

save(fig, 'Fig5_sequencing')
