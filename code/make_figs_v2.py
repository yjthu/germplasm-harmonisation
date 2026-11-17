"""
make_figs_v2.py — 论文 A 的图的第二版（与 make_figs.py 同款式样，信息量加密）。

改动的四张：
  Fig1b  三个点 → w_L 连续扫描（0.70–0.98）+ 95% CI 带 + 四个标定点
  Fig2   两联 → 四联：新增 (c) 分类采纳率、(d) 池的构成（谁在稀释）
  Fig3   加标定点与两档成本锚的说明（区域边界即等值线，原 caption 表述已修正）
  Fig4b  三条折线 → (T, h) 平面上的 NPV 等值图，标出 NPV=1 的临界线
  Fig5   单联 → 两联：(a) λ 连续扫描与 λ*（洼地消失的临界免费搭车份额），(b) 七种设定

数据来源：A4/A5/A6/A7（已发表口径）+ A8_enrich（本次新增，不改口径）。
用法：python make_figs_v2.py
"""
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
FIG = os.path.join(CODE, os.pardir, 'figures')
plt.rcParams.update({
    'font.family': 'DejaVu Sans', 'font.size': 7.5, 'axes.linewidth': 0.6,
    'axes.labelsize': 7.5, 'axes.titlesize': 8, 'legend.fontsize': 6.3,
    'xtick.labelsize': 7, 'ytick.labelsize': 7,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.major.size': 2.5, 'ytick.major.size': 2.5,
    'lines.linewidth': 1.2, 'savefig.dpi': 300, 'savefig.bbox': 'tight',
    'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False,
})
C = {'base': '#8C8C8C', 'cn': '#B03A2E', 'cn2': '#E08A3C',
     'in': '#3F6FA8', 'pos': '#2E6E4E', 'neg': '#B03A2E', 'neu': '#555555',
     'H': '#20423A', 'M': '#7FA36B', 'L': '#E0A03C'}

W_CN = np.array([0.017, 0.078, 0.906])
CGRID = np.linspace(0, 1, 51)


def save(fig, name):
    for ext in ('png', 'pdf'):
        fig.savefig(os.path.join(FIG, f'{name}.{ext}'))
    plt.close(fig)
    print('saved', name)


def plabel(ax, letter, text, pad=10, dx=-0.165):
    """面板编号：粗体小写字母，独立放在整个子图（含左侧刻度与轴标签区）的左上角，
    不再挤在标题行里；说明文字仍从坐标轴左端起，与字母同一基线。"""
    ax.set_title(text, loc='center', pad=pad)
    ax.annotate(letter, xy=(dx, 1.0), xycoords='axes fraction',
                xytext=(0, pad), textcoords='offset points',
                fontsize=8.2, fontweight='bold', ha='left', va='bottom',
                annotation_clip=False, clip_on=False, zorder=10)


def ld(name, **kw):
    return pd.read_csv(os.path.join(OUT, name), **kw)


def boot_ci(x, n=5000, seed=7):
    rng = np.random.default_rng(seed)
    bs = rng.choice(x, size=(n, len(x)), replace=True).mean(1)
    return float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


# ================================================================ Fig 1
curves = [('A4_curve_FARSYS_baseline.csv', 'assumed $w_L$=0.82', C['base'], '-'),
          ('A4_curve_India_w_L0.85.csv', 'India $w_L$=0.85', C['in'], '-.'),
          ('A4_curve_China_2023_w_L0.906.csv', 'China $w_L$=0.906', C['cn'], '-'),
          ('A4_curve_China_2023_w_L0.942.csv', 'China $w_L$=0.943', C['cn2'], '--')]
sig = ld('A5_significance.csv')

fig, ax = plt.subplots(1, 2, figsize=(7.0, 2.75),
                       gridspec_kw={'width_ratios': [1.45, 1]})
fig.subplots_adjust(wspace=0.30)
a = ax[0]
for fn, lab, col, ls in curves:
    d = ld(fn)
    y = d['W_mean'].values
    a.plot(d.c, y - y[0], color=col, ls=ls, label=lab)
a.axhline(0, color='k', lw=0.5)
a.set_xlabel('Compatibility investment, $c$ (share of misalignment removed)')
a.set_ylabel(r'$\Delta W(c)=W(c)-W(0)$  (M RMB per firm, yr$^{-1}$)')
a.legend(frameon=False, loc='upper left')
a.set_xlim(0, 1)
plabel(a, 'a', 'Welfare along the harmonisation path')

ins = a.inset_axes([0.40, 0.36, 0.33, 0.34])
for fn, lab, col, ls in curves:
    d = ld(fn)
    y = d['W_mean'].values
    ins.plot(d.c, y - y[0], color=col, ls=ls)
ins.axhline(0, color='k', lw=0.4)
ins.set_xlim(0, 0.55)
ins.set_ylim(-0.017, 0.004)
ins.tick_params(labelsize=5.2, length=1.8, pad=1.5)
ins.set_title('zoom', fontsize=5.6, pad=1)
ins.set_xticks([0, 0.4])
ins.set_yticks([-0.015, -0.010, -0.005, 0])

b = ax[1]
sw = ld('A8_wL_full.csv')
g = sw.groupby('w_L')
xs = np.array(sorted(g.groups.keys()))
mean = np.array([-g.get_group(x).dip.mean() * 1000 for x in xs])   # 10^-3 M RMB per firm
lo = np.array([-boot_ci(g.get_group(x).dip.values)[1] * 1000 for x in xs])
hi = np.array([-boot_ci(g.get_group(x).dip.values)[0] * 1000 for x in xs])
b.fill_between(xs, lo, hi, color=C['cn'], alpha=0.18, lw=0)
b.plot(xs, mean, color=C['cn'], lw=1.3)
j = int(np.argmax(mean))
b.plot(xs[j], mean[j], 'o', ms=3.2, mfc='white', mec=C['cn'], mew=0.8, zorder=6)
b.annotate('maximum\n$w_L$=%.2f' % xs[j], xy=(xs[j], mean[j]),
           xytext=(-6, 8), textcoords='offset points', fontsize=5.8,
           color=C['cn'], ha='right')
marks = [(0.82, 'assumed 0.82', C['base'], (-5, 26), 'right'),
         (0.85, 'India 0.85', C['in'], (-5, 40), 'right'),
         (0.906, 'China 0.906', C['cn'], (8, -11), 'left'),
         (0.943, 'China 0.943', C['cn2'], (7, -12), 'left')]
for x, lab, col, off, ha in marks:
    y = np.interp(x, xs, mean)
    b.plot(x, y, 'o', ms=4, color=col, zorder=5,
           markeredgecolor='white', markeredgewidth=0.5)
    lead = (dict(arrowstyle='-', lw=0.4, color=col, shrinkA=1, shrinkB=3)
            if off[1] > 0 else None)
    b.annotate(lab, xy=(x, y), xytext=off, textcoords='offset points',
               fontsize=5.9, color=col, ha=ha, va='center', arrowprops=lead)
b.annotate('single type; within-type selection', xy=(0.995, 0.9),
           fontsize=5.6, color=C['neu'], ha='right', va='bottom')
b.set_xlim(0.70, 1.005)
b.set_ylim(-0.4, 17.5)
b.set_xlabel('low-R&D share of the industry, $w_L$')
b.set_ylabel('trough depth\n($10^{-3}$ M RMB per firm, 95% CI)')
plabel(b, 'b', 'Fragmentation and depth')
save(fig, 'Fig1_valley')

# ================================================================ Fig 2
agg = ld('A6_agg_curve.csv')
dec = ld('A6_decomp.csv')
cp = ld('A8_composition.csv')
cg = cp.groupby('c').mean(numeric_only=True)

fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.05))
fig.subplots_adjust(wspace=0.34, hspace=0.52)

a = axs[0, 0]
a.plot(agg.c, agg.Pi, color=C['neg'],
       label=r'pool channel $\Pi(c)=\lambda\beta\sum_t n_t S_t$')
a.plot(agg.c, agg['W'] - agg.Pi, color=C['pos'],
       label=r'adoption surplus $A(c)$')
a.plot(agg.c, agg.W, color='k', lw=1.4, label=r'total $W(c)$')
j = int(np.argmin(agg.W.values))
a.axvline(agg.c[j], color='#999', lw=0.6, ls=':')
a.plot(agg.c[j], agg.W[j], 'ko', ms=3)
a.set_xlabel('Compatibility investment, $c$')
a.set_ylabel(r'M RMB per firm, yr$^{-1}$')
plabel(a, 'a', 'Levels: dilution before adoption pays')
a.legend(frameon=False, loc='upper left', handlelength=1.5)
a.set_ylim(0, 0.20)
a.annotate(f'trough $c$={agg.c[j]:.2f}', xy=(agg.c[j], agg.W[j]),
           xytext=(0.045, 0.021), fontsize=6.3, ha='left', va='bottom',
           arrowprops=dict(arrowstyle='->', lw=0.5, color='#555',
                           shrinkA=1, shrinkB=2,
                           connectionstyle='arc3,rad=-0.12'))

b = axs[0, 1]
b.axhline(0, color='k', lw=0.5)
b.plot(dec.c, -dec.pool, color=C['neg'], label='pool dilution (loss)')
b.plot(dec.c, dec.penalty, color=C['pos'], label='misalignment relief (gain)')
b.plot(dec.c, dec.analytic, color='k', lw=1.3, ls='--', label=r'net $dW/dc$')
b.plot(dec.c, dec.numeric, 'o', ms=2.2, color='#777', label='numerical')
b.set_xlabel('Compatibility investment, $c$')
b.set_ylabel(r'marginal effect (M RMB / unit $c$)')
plabel(b, 'b', 'Two marginal channels')
b.legend(frameon=False, loc='upper left', handlelength=1.4)
k = float(np.interp(0.0, dec.analytic.values, dec.c.values))  # 真零点，不是网格最近点
b.axvline(k, color='#999', lw=0.6, ls=':')
b.text(k, -0.052, f'$c$={k:.2f}', fontsize=5.8, ha='center', color='#555')

# ---- c: adoption rate by type
c_ = axs[1, 0]
for t, col, lab in (('H', C['H'], 'high-R&D ($w$=0.017)'),
                    ('M', C['M'], 'medium ($w$=0.078)'),
                    ('L', C['L'], 'low-R&D ($w$=0.906)')):
    c_.plot(cg.index, cg['rho_' + t], color=col, label=lab)
c_.axhline(0, color='k', lw=0.4)
c_.set_ylim(0, 1.05)
c_.set_xlabel('Compatibility investment, $c$')
c_.set_ylabel('adoption rate within type, $\\rho_t$')
plabel(c_, 'c', 'Who joins the pool')
for lab, ty, col in ((r'$H$ ($w$=0.017)', 0.905, C['H']),
                     (r'$M$ (0.078)', 0.760, C['M']),
                     (r'$L$ (0.906)', 0.170, C['L'])):
    c_.text(0.035, ty, lab, fontsize=6.0, color=col, ha='left', va='bottom')
vl = cg['V_L'].values
xstar = float(np.interp(0.0, vl, cg.index.values))
c_.axvline(xstar, color='#999', lw=0.6, ls=':')
c_.annotate('the excluded firm\nbecomes viable', xy=(xstar, 0.085),
            xytext=(0.63, 0.20), fontsize=6.1, color='#444', ha='left',
            arrowprops=dict(arrowstyle='->', lw=0.5, color='#777',
                            connectionstyle='arc3,rad=0.10'))

# ---- d: pool composition (stacked weight shares)
d_ = axs[1, 1]
rh = np.vstack([cg['rho_H'].values, cg['rho_M'].values, cg['rho_L'].values])
wt = (rh * W_CN[:, None])
share = wt / wt.sum(0)
d_.stackplot(cg.index, share[0], share[1], share[2],
             colors=[C['H'], C['M'], C['L']], lw=0.3,
             labels=['high-R&D', 'medium', 'low-R&D'])
d_.set_xlim(0, 1)
d_.set_ylim(0, 1)
d_.set_xlabel('Compatibility investment, $c$')
d_.set_ylabel('share of pool weight')
plabel(d_, 'd', 'The pool fills with low-quality data')
# 图例压在橙色带（L 份额）上，白色字无法分辨 —— 加白色底板 + 深色字
d_.legend(frameon=True, loc='upper left', handlelength=1.0, ncol=1,
          facecolor='white', edgecolor='none', framealpha=0.90,
          borderpad=0.30, labelspacing=0.30, borderaxespad=0.85,
          labelcolor='#222222')
d_.text(0.375, 0.50, f"mean pool quality  "
        f"{cg['pool_meanI'].iloc[0]:.2f} $\\rightarrow$ "
        f"{cg['pool_meanI'].iloc[-1]:.2f}",
        fontsize=5.8, color='#3a2a00', ha='left', va='center')
save(fig, 'Fig2_channels')

# ================================================================ Fig 3
# 两联：(a) 校准成本下的三区地图；(b) 同一地图随成本下降怎么变。
# (b) 的判据与 (a) 完全相同，只是把 κ 连续移动，所以两张图必须用同一个 TROUGH_TOL。
ph = ld('A6_phase_fine.csv')
K_SAFE = 0.0391
KSTAR = 0.07973
TROUGH_TOL = 2e-3


def up(gx, gy, Z, n=200):
    xi = np.linspace(gx.min(), gx.max(), n)
    yi = np.linspace(gy.min(), gy.max(), n)
    tmp = np.array([np.interp(xi, gx, row) for row in Z])
    return xi, yi, np.array([np.interp(yi, gy, tmp[:, j])
                             for j in range(tmp.shape[1])]).T


gx = np.sort(ph.gamma.unique())
gy = np.sort(ph.lam.unique())
Zg = ph.pivot(index='lam', columns='gamma', values='gain').values
Zd = ph.pivot(index='lam', columns='gamma', values='dip').values
xi, yi, G = up(gx, gy, Zg)
_, _, Dp = up(gx, gy, Zd)

fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.95),
                        gridspec_kw={'width_ratios': [1.0, 1.06]})
fig.subplots_adjust(wspace=0.30)

a = axs[0]
cmap = ListedColormap(['#2E6E4E', '#E0A33C', '#8C2F26'])
a.contourf(xi, yi, np.where(G <= K_SAFE, 2.0,
                            np.where(Dp < -TROUGH_TOL, 1.0, 0.0)),
           levels=[-0.5, 0.5, 1.5, 2.5], cmap=cmap)
# 等深线按 baseline 福利的百分比画，与图注的"in per cent of baseline welfare"一致
cs = a.contour(xi, yi, Dp, levels=[-0.0184, -0.0046], colors='w',
               linewidths=0.5, linestyles=':', alpha=0.9)
a.clabel(cs, fmt={-0.0184: '−20%', -0.0046: '−5%'}, fontsize=4.8,
         inline=True, inline_spacing=2, colors='w')
a.contour(xi, yi, Dp, levels=[-TROUGH_TOL], colors='w', linewidths=0.7,
          linestyles='--')
a.contour(xi, yi, G, levels=[K_SAFE], colors='w', linewidths=0.9)
a.text(0.185, 0.055, 'invest now', fontsize=6.4, color='w', weight='bold')
a.text(0.50, 0.265, 'all at once', fontsize=6.4, color='#402a00', weight='bold')
a.text(0.655, 0.635, 'not worth it', fontsize=6.4, color='w', weight='bold')
a.plot(0.45, 0.30, '*', ms=9, mfc='#FFF3C4', mec='k', mew=0.5, zorder=6)
a.annotate('calibrated\nChina', xy=(0.45, 0.30), xytext=(0.305, 0.085),
           fontsize=5.4, color='w', ha='left',
           arrowprops=dict(arrowstyle='->', lw=0.5, color='w'))
a.set_xlabel(r'misalignment penalty, $\gamma$')
a.set_ylabel(r'free-riding share, $\lambda$')
plabel(a, 'a', r'Three regimes, $\kappa$ = 0.039', pad=13, dx=-0.155)
a.set_xlim(xi.min(), xi.max())
a.set_ylim(yi.min(), yi.max())

# ---- (b) 三类区域的大小如何随 κ 变化 -------------------------------------
b = axs[1]
ks = np.logspace(np.log10(3e-4), np.log10(0.14), 200)
green = np.array([np.mean((G > k) & (Dp >= -TROUGH_TOL)) for k in ks]) * 100
amber = np.array([np.mean((G > k) & (Dp < -TROUGH_TOL)) for k in ks]) * 100
red = np.array([np.mean(G <= k) for k in ks]) * 100
b.stackplot(ks, green, amber, red, colors=['#2E6E4E', '#E0A33C', '#8C2F26'], lw=0)
b.set_xscale('log')
b.set_xlim(ks[0], ks[-1])
b.set_ylim(0, 100)
b.set_xlabel(r'cost per firm, $\kappa$  (M RMB, log scale)')
b.set_ylabel(r'share of the $(\gamma,\lambda)$ grid (%)')
plabel(b, 'b', r'The same map as $\kappa$ falls', pad=13, dx=-0.170)
# 括号里的份额是"贵 → 便宜"的方向，与标题的 as κ falls 一致
b.text(4.2e-4, 15, 'phase it\n36%, unchanged', fontsize=5.4, color='w',
       ha='left', va='center', weight='bold')
b.text(4.2e-4, 58, 'do it at once\n24% $\\rightarrow$ 39%', fontsize=5.4,
       color='#3a2000', ha='left', va='center', weight='bold')
b.text(4.2e-4, 92, 'not worth it\n39% $\\rightarrow$ 24%', fontsize=5.4,
       color='w', ha='left', va='center', weight='bold')
for x, lab, ha in ((0.00071, 'technical', 'right'),
                   (K_SAFE, 'calibrated', 'right'),
                   (KSTAR, r'$\kappa^{*}$', 'left')):
    b.axvline(x, color='k' if x == KSTAR else 'w',
              lw=0.8 if x == KSTAR else 0.7,
              ls=':' if x == KSTAR else (0, (1, 1.6)))
    b.text(x * (0.93 if ha == 'right' else 1.00), 101, lab, fontsize=5.2,
           ha=ha, va='bottom', color='#333')
b.annotate('', xy=(0.0012, 6), xytext=(0.032, 6),
           arrowprops=dict(arrowstyle='-|>', lw=0.8, color='w'))
b.text(0.0063, 8.4, 'cheaper kit', fontsize=5.4, color='w', ha='center')
save(fig, 'Fig4_map')

# ================================================================ Fig 4
anch = ld('A4_kappa_anchors.csv')
d4 = ld('A4_curve_China_2023_w_L0.906.csv')
Cg, Wg = d4.c.values, d4.W_mean.values
K, R = 0.0391, 0.05


def npv_ratio(T, h):
    base = sum(Wg[0] / (1 + R) ** t for t in range(1, h + 1))
    num = sum((np.interp(min(1.0, t / T), Cg, Wg)
               - (K / T if t <= T else 0.0)) / (1 + R) ** t
              for t in range(1, h + 1))
    return num / base


br6 = ld('A9_bridge.csv')

fig = plt.figure(figsize=(7.2, 2.72))
axA = fig.add_axes([0.058, 0.205, 0.222, 0.665])
axB = fig.add_axes([0.372, 0.205, 0.300, 0.665])
axC = fig.add_axes([0.760, 0.205, 0.212, 0.665])


def tag(ax, letter, text, dx=-0.20, pad=4, fs=6.2):
    ax.set_title(text, loc='center', pad=pad, fontsize=fs)
    ax.annotate(letter, xy=(dx, 1.0), xycoords='axes fraction',
                xytext=(0, pad), textcoords='offset points',
                fontsize=8.2, fontweight='bold', ha='left', va='bottom',
                annotation_clip=False, clip_on=False, zorder=10)


a = axA
lab_map = {'platform_high': 'national platform\n(5 yr, high)',
           'platform_low': 'national platform\n(5 yr, low)',
           'technical_high': 'reference panel\n(technical, high)',
           'technical_low': 'reference panel\n(technical, low)'}
name_col, val_col = anch.columns[0], anch.columns[1]
ys = np.arange(len(anch))[::-1]
cols = [C['cn2'] if 'platform' in str(n) else C['in'] for n in anch[name_col]]
for y, v, c_ in zip(ys, anch[val_col].values, cols):
    a.hlines(y, 3e-4, v, color=c_, lw=1.6)
    a.plot(v, y, 'o', ms=4.5, color=c_, mec='white', mew=0.5)
a.set_yticks(ys)
a.set_yticklabels([lab_map.get(str(n), str(n)) for n in anch[name_col]], fontsize=5.9)
a.set_xscale('log')
a.set_xlim(3e-4, 3e-1)
a.axvline(0.0797, color='k', lw=0.8, ls='--')
a.text(0.057, -0.62, r'break-even $\kappa^{*}$=0.080', fontsize=5.6, ha='right')
a.set_xlabel(r'cost per firm, $\kappa$ (M RMB, log scale)')
tag(a, 'a', 'Cost anchors vs break-even', dx=-0.34)
a.set_ylim(-0.95, len(anch) - 0.35)
for y, v, n in zip(ys, anch[val_col].values, anch[name_col]):
    r = 0.0797 / v
    a.text(v * 1.3, y, ('%.0f' % r if r >= 10 else '%.1f' % r) + '×',
           fontsize=5.4, va='center', color='#444')


b = axB
Ts = np.arange(1, 21)
Hs = np.arange(1, 21)
Z = np.array([[npv_ratio(T, h) for T in Ts] for h in Hs])
cf = b.contourf(Ts, Hs, Z, levels=np.arange(0.70, 1.90, 0.05), cmap='RdYlGn', extend='both')
b.contour(Ts, Hs, Z, levels=[1.0], colors='k', linewidths=0.9, linestyles='-')
b.contour(Ts, Hs, Z, levels=[0.9, 0.95, 1.05, 1.1], colors='k',
          linewidths=0.4, linestyles=':', alpha=0.6)
cs2 = b.contour(Ts, Hs, Z, levels=[0.8, 1.0, 1.2, 1.5, 1.8], colors='w',
                linewidths=0.45, alpha=0.95)
b.clabel(cs2, fmt='%.1f', fontsize=4.6, inline=True, inline_spacing=1.5)
for h in (5, 10, 20):
    b.axhline(h, color='#333', lw=0.4, ls=(0, (1, 2)))
b.text(19.6, 5.4, '5-yr horizon', fontsize=5.4, ha='right', color='#333')
b.text(19.6, 10.4, '10-yr', fontsize=5.4, ha='right', color='#333')
b.text(19.6, 19.2, '20-yr', fontsize=5.4, ha='right', va='top', color='#333')
b.plot([6], [5], 'ko', ms=3)
b.annotate('6 years: NPV = 1', xy=(6, 5), xytext=(7.4, 2.2), fontsize=5.4,
           arrowprops=dict(arrowstyle='->', lw=0.5, color='k'))
b.set_xlabel('years to complete, $T$')
b.set_ylabel('evaluation horizon, $h$ (years)')
tag(b, 'b', 'NPV of a phase-in', dx=-0.22)

# ---- (c) 过渡桥 B(T)
c = axC
c.plot(br6['T_years'], br6['bridge_cost'], '-o', color=C['in'], ms=3,
       mfc='white', mew=0.9)
c.axhline(0.0391, color=C['cn'], ls='--', lw=0.9)
c.axhline(0.0797, color=C['pos'], ls=':', lw=1.0)
c.text(1.0, 0.0450, r'$\kappa$', fontsize=6.2, color=C['cn'],
       ha='left', va='bottom')
c.text(1.0, 0.0825, r'$\kappa^{*}$', fontsize=6.2, color=C['pos'],
       ha='left', va='bottom')
i5 = br6.index[br6['T_years'] == 5][0]
c.plot([5], [br6['bridge_cost'].iloc[i5]], 'o', color=C['in'], ms=4.2)
c.annotate(r'$T$=5:  0.36$\kappa$', xy=(5.05, br6['bridge_cost'].iloc[i5]),
           xytext=(5.7, 0.0075), fontsize=5.4, color=C['in'], ha='left',
           arrowprops=dict(arrowstyle='-', lw=0.5, color=C['in']))
c.set_xlabel('phase-in length $T$ (years)')
c.set_ylabel('cost per firm (m RMB)')
tag(c, 'c', 'Holding the industry whole', dx=-0.34)
c.set_xlim(0.5, 11.5)
c.set_ylim(0, 0.112)
save(fig, 'Fig6_cost')

# ================================================================ Fig 5
# λ 扫描分两段落盘：A8_lambda_sweep 覆盖 0–0.30，A8_lambda_ext 覆盖 0.30–0.50。
# 两段必须用同一批种子与同一网格，A8b 里有 λ=0.30 的重叠自检（max|Δdip| ~ 1e-17），
# 所以这里直接拼接、去掉重复点即可。正文引用了 λ=0.50，图上必须画得到。
r5 = ld('A5_significance.csv')
ls_ = pd.concat([ld('A8_lambda_sweep.csv'), ld('A8_lambda_ext.csv')],
                ignore_index=True)
ls_ = ls_.drop_duplicates(subset=['w_L', 'lam', 'seed'], keep='first')
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8),
                       gridspec_kw={'width_ratios': [1.15, 1]})
fig.subplots_adjust(wspace=0.80)

a = ax[0]
for tag, col, lab in (('0.82', C['base'], r'$w_L$=0.82 (assumed)'),
                      ('0.906', C['cn'], r'$w_L$=0.906 (China)')):
    sub = ls_[ls_.w_L.astype(str) == tag]
    xs = sorted(sub.lam.unique())
    mean = np.array([-sub[sub.lam == x].dip_pct.mean() * 100 for x in xs])
    lo = np.array([-boot_ci(sub[sub.lam == x].dip_pct.values)[1] * 100 for x in xs])
    hi = np.array([-boot_ci(sub[sub.lam == x].dip_pct.values)[0] * 100 for x in xs])
    a.fill_between(xs, lo, hi, color=col, alpha=0.16, lw=0)
    a.plot(xs, mean, color=col, label=lab)
    tpos = {0.30: (0.148, 10.6 if tag == '0.906' else 4.4, 'right'),
            0.50: (0.512, 23.3 if tag == '0.906' else 15.9, 'left')}
    for lamx in (0.30, 0.50):
        txy, tha = tpos[lamx][:2], tpos[lamx][2]
        j = int(np.argmin(np.abs(np.array(xs) - lamx)))
        a.plot(xs[j], mean[j], 'o', ms=3.5, color=col, mec='white', mew=0.4, zorder=5)
        a.annotate(f'{mean[j]:.1f}%', xy=(xs[j], mean[j]),
                   xytext=(txy[0], txy[1]), fontsize=5.9, color=col,
                   ha=tha, va='center',
                   arrowprops=dict(arrowstyle='-', lw=0.4, color=col,
                                   shrinkA=1, shrinkB=2))
a.axvline(0.30, color='#999', lw=0.5, ls=':')
a.text(0.308, 2.0, r'calibrated $\lambda$', fontsize=5.6, color='#666',
       ha='left')
a.set_xlim(0, 0.575)
a.set_ylim(0, 31)
a.set_xlabel(r'free-riding share, $\lambda$')
a.set_ylabel('trough depth (% of $W(0)$)')
plabel(a, 'a', 'Depth rises steeply in non-excludability')
a.legend(frameon=False, loc='upper left')

b = ax[1]
sel = [('baseline ($w_L$=0.906)', 1),
       ('distance mode ($\\eta$=2.5)', 3),
       ('$\\eta$=1', 4), ('$\\eta$=4', 5),
       ('accuracy floor', 6),
       ('$\\lambda$=0.15', 7), ('$\\lambda$=0.50', 8)]
ys = np.arange(len(sel))[::-1]
for y, (lab, i) in zip(ys, sel):
    row = r5.iloc[i]
    b.plot([-row.dip_hi * 1000, -row.dip_lo * 1000], [y, y],
           color=C['neg'], lw=1.2, solid_capstyle='butt')
    b.plot(-row.dip * 1000, y, 'o', ms=3.2, color=C['neg'])
b.set_yticks(ys)
b.set_yticklabels([s[0] for s in sel], fontsize=6.0)
b.set_xlabel(r'trough depth ($10^{-3}$ M RMB per firm)')
b.set_xlim(0, float((-r5.dip_lo * 1000).max()) * 1.08)   # 零基线由左轴脊承担
plabel(b, 'b', 'Seven specifications')
save(fig, 'Fig3_robust')
print('done')
