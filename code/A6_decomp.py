"""
A6_decomp.py — 通道分解（跨 seed 汇总）+ (γ, λ) 政策相图。

单个体实现里 ρ*(c) 是阶梯函数，逐点微分无意义。解析命题是关于**总体**
（population）的，因此先在 32 个独立实现上取均值得到光滑的 W̄(c)、S̄(c)，
再在这个光滑对象上做微分与分解。

解析（c = 已消除的错配份额，γ_eff = γ(1−c)）：

    W(c) = Π(c) + A(c)
    Π(c) = λβ Σ_t n_t S_t(c)
    A(c) = Σ_t n_t E_t[(V_t − F)^+]
    V_t  = αI + (1−λ)β S_t − γ(1−c) d_t

包络引理 ⇒  A'(c) = Σ_t n_t ρ_t ∂V_t/∂c
          ∂V_t/∂c = (1−λ)β ∂S_t/∂c + γ d_t − γ(1−c) ∂d_t/∂c

于是

    dW/dc = Π'(c) + A'(c)
          = β Σ_t n_t[λ + (1−λ)ρ_t] ∂S_t/∂c          （P：池质量构成反馈）
          + γ Σ_t n_t ρ_t d_t                        （G：解除错配的直接收益）
          − γ(1−c) Σ_t n_t ρ_t ∂d_t/∂c               （D：质心的距离反馈）

三项在 c=0 处的相对大小决定 W 是否一开始下降。P 的符号由"边际进入者的
质量是否低于它进入的那个池"决定，D 的符号由"新进入者是否把质心推远"决定，
只有 G 恒为非负。注意 D 在本标定下不为零：距离本身不动，但采纳构成在变，
质心随之移动，所以 ∂d/∂c ≠ 0。
"""
import os
import numpy as np
import pandas as pd
from amodel import build, solve, welfare

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
W_CN = np.array([0.017, 0.078, 0.906])
BETA, THETA, NSEED = 0.5, 2.0, 24
CGRID = np.linspace(0, 1, 41)
H = 1e-2


_CACHE = {}


def pop(seed):
    """缓存 (firms, stats)：build 里的 1000×1000 距离矩阵是最贵的一步。"""
    if seed not in _CACHE:
        _CACHE[seed] = build(seed, W_CN)
    return _CACHE[seed]


def one(seed, c, gamma=0.45, lam=0.30):
    f, st = pop(seed)
    rho, S, d, V = solve(f, st, W_CN, c=c, gamma=gamma, lam=lam, theta=THETA)
    W = welfare(f, V, S, d, gamma=gamma, lam=lam, c=c)
    return rho, S, d, W


def aggregate(cgrid, seeds=range(NSEED), gamma=0.45, lam=0.30):
    R, Sb, Db, Wb = [], [], [], []
    for c in cgrid:
        r, s, dd, w = zip(*[one(sd, c, gamma, lam) for sd in seeds])
        R.append(np.mean(r, 0)); Sb.append(np.mean(s, 0))
        Db.append(np.mean(dd, 0)); Wb.append(np.mean(w))
    return np.array(R), np.array(Sb), np.array(Db), np.array(Wb)


print(f'=== 1. 汇总曲线（γ=0.45, λ=0.30, 中国标定, {NSEED} 个实现）===')
C = np.linspace(0, 1, 101)
R, S, D, W = aggregate(C)
i = int(np.argmin(W))
print(f'  W(0)={W[0]:.4f} 极小 W({C[i]:.2f})={W[i]:.4f}  '
      f'降幅={W[i]-W[0]:+.4f} ({(W[i]/W[0]-1)*100:+.1f}%)  W(1)={W[-1]:.4f}')
print(f'  Π(0)={0.3*BETA*(W_CN@S[0]):.4f} → Π({C[i]:.2f})='
      f'{0.3*BETA*(W_CN@S[i]):.4f}（{(S[i].mean()/S[0].mean()-1)*100:+.1f}% 池质量）')
print(f'  ρ_L: {R[0,2]:.3f} → {R[i,2]:.3f} → {R[-1,2]:.3f}')

print('\n=== 2. 解析分解 vs 数值微分（光滑汇总对象）===')
rows = []
for k in range(1, len(C) - 1, 10):
    c = C[k]
    h = C[k + 1] - C[k - 1]
    drho = (R[k + 1] - R[k - 1]) / h
    dSdc = (S[k + 1] - S[k - 1]) / h          # 精确：直接取汇总曲线的导数
    dddc = (D[k + 1] - D[k - 1]) / h
    pool = BETA * sum(W_CN[t] * (0.3 + 0.7 * R[k, t]) * dSdc[t]
                      for t in range(3))
    # 三项分解：G 是解除错配的直接收益，D 是采纳构成改变导致质心移动的反馈
    relief = 0.45 * sum(W_CN[t] * R[k, t] * D[k, t] for t in range(3))
    dist = -0.45 * (1 - c) * sum(W_CN[t] * R[k, t] * dddc[t] for t in range(3))
    num = (W[k + 1] - W[k - 1]) / h
    rows.append({'c': c, 'pool': pool, 'relief': relief, 'distance': dist,
                 'penalty': relief + dist,
                 'analytic': pool + relief + dist, 'numeric': num,
                 'dip_frac': ((relief + dist) / -pool) if pool < 0 else np.nan})
d = pd.DataFrame(rows)
print(d.round(4).to_string(index=False))
print(f'\n  最大偏差 = {np.abs(d.analytic-d.numeric).max():.2e}')

print('\n=== 3. 两项的符号结构 ===')
print('  池通道在整段为负；错配通道在整段为正；两者交点决定 dip 的位置')
print(d.assign(符号=lambda x: np.where(x.pool < 0, '池−', '池+')).round(4).to_string(index=False))

print('\n=== 4. (γ, λ) 政策相图（11×9 格）===')
KAPPA_HI = 0.0391
if os.environ.get('SKIP_PHASE'):
    print('  （跳过，使用已有 A6_phase.csv）')
    c = pd.read_csv(os.path.join(OUT, 'A6_phase.csv'))
    gam = lamg = None
else:
    gam = np.linspace(0.15, 0.85, 11)
    lamg = np.linspace(0.0, 0.7, 9)
    CP = np.linspace(0, 1, 21)
    cells = []
    for g in gam:
        for l in lamg:
            Wa = np.array([np.mean([one(sd, c, g, l)[3] for sd in range(8)])
                           for c in CP])
            j = int(np.argmin(Wa)); dip = Wa[j] - Wa[0]; gain = Wa[-1] - Wa[0]
            hd = (0 < j < len(Wa) - 1) and dip < -1e-4 and gain > abs(dip)
            cells.append({'gamma': g, 'lam': l, 'gain': gain, 'dip': dip,
                          'has_dip': hd, 'worth': gain > KAPPA_HI,
                          'regime': ('A invest now' if gain > KAPPA_HI and not hd else
                                     'B invest all-at-once' if gain > KAPPA_HI and hd else
                                     'C not worth it')})
    c = pd.DataFrame(cells)
print(c.regime.value_counts().to_string())
print(f"\n  λ=0 时 has_dip 比例 = {c[c.lam==0].has_dip.mean():.2f}")
print(f"  最大 dip = {c.dip.min():.4f} @ γ={c.loc[c.dip.idxmin(),'gamma']:.2f},"
      f" λ={c.loc[c.dip.idxmin(),'lam']:.2f}")
print(f"  κ* 的范围 = [{c.gain.min():.3f}, {c.gain.max():.3f}]")

d.to_csv(os.path.join(OUT, 'A6_decomp.csv'), index=False)
c.to_csv(os.path.join(OUT, 'A6_phase.csv'), index=False)
np.savetxt(os.path.join(OUT, 'A6_agg_curve.csv'),
           np.column_stack([C, W, 0.3 * BETA * (S @ W_CN), R[:, 2], S[:, 0]]),
           delimiter=',', header='c,W,Pi,rho_L,S_H', comments='')
print('\nsaved A6_*.csv')
