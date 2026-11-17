"""
A8_enrich.py — 为"图不够厚"补三块数据（不改任何已发表口径，纯新增）。

1. A8_composition.csv   沿 c 的采纳结构与池质量（中国 0.906 主标定）
     rho_H/M/L      —— 三类企业的采纳率，回答"谁先进池"
     pool_L_share   —— 低研发企业在池权重中的占比，回答"稀释到什么程度"
     pool_meanI     —— 池内加权平均数据质量，与 I* 对照
     V_H/M/L        —— 分类溢价，用于分配性（谁承担洼地）
2. A8_wL_sweep.csv      w_L 从 0.70 到 0.98 连续扫描，逐 seed 的 dip / c_min / W0 / W1
3. A8_lambda_sweep.csv  λ 从 0 到 0.30 连续扫描（两个 w_L），用来找 λ*（洼地消失的临界免费搭车份额）

用法：python A8_enrich.py            # 全部
      python A8_enrich.py comp wl lam
"""
import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from amodel import (build, solve, welfare, adopter_means, BASELINE_SHARES,  # noqa: E402
                    RANDOM_SEED)

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
# 与 A4/A5 完全一致的标定值（A4_shares.csv 的原值，不要四舍五入 —— 舍入会改变企业抽样）
W_CN = np.array([0.016511867905056758, 0.07762871230363488, 0.9058594197913084])
W_CN943 = np.array([0.016511867905056758, 0.04082100676527921, 0.942667125329664])
CGRID = np.linspace(0, 1, 51)
CGRID_COARSE = np.linspace(0, 1, 41)


def seeds(n):
    return [RANDOM_SEED + s for s in range(n)]


# ---------------------------------------------------------------- 1. 结构
def comp(nseed=40):
    rows = []
    for sd in seeds(nseed):
        f, st = build(sd, W_CN)
        for c in CGRID:
            rho, S, d, V = solve(f, st, W_CN, c=c)
            W = welfare(f, V, S, d, c=c)
            num = W_CN * rho
            den = num.sum()
            Ibar = adopter_means(f, V)          # 实际进池的数据质量
            row = {'seed': sd, 'c': round(float(c), 4),
                   'rho_H': rho[0], 'rho_M': rho[1], 'rho_L': rho[2],
                   'T100': float(np.dot(W_CN, rho)),
                   'pool_L_share': float(num[2] / den) if den > 0 else np.nan,
                   'pool_meanI': float((num * Ibar).sum() / den) if den > 0 else np.nan,
                   'S_H': S[0], 'S_L': S[2], 'W': W}
            for t, nm in enumerate('HML'):
                m = f['types'] == t
                row['V_' + nm] = float(V[m].mean()) if m.any() else np.nan
            rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'A8_composition.csv'), index=False)
    g = df.groupby('c').mean(numeric_only=True)
    print('  composition: %d rows, %d seeds' % (len(df), nseed))
    print('  c=0.0  rho=(%.2f,%.2f,%.2f) pool_L=%.3f meanI=%.3f'
          % (g.rho_H.iloc[0], g.rho_M.iloc[0], g.rho_L.iloc[0],
             g.pool_L_share.iloc[0], g.pool_meanI.iloc[0]))
    print('  c=0.4  rho=(%.2f,%.2f,%.2f) pool_L=%.3f meanI=%.3f'
          % (g.rho_H.iloc[10], g.rho_M.iloc[10], g.rho_L.iloc[10],
             g.pool_L_share.iloc[10], g.pool_meanI.iloc[10]))
    print('  c=1.0  rho=(%.2f,%.2f,%.2f) pool_L=%.3f meanI=%.3f'
          % (g.rho_H.iloc[-1], g.rho_M.iloc[-1], g.rho_L.iloc[-1],
             g.pool_L_share.iloc[-1], g.pool_meanI.iloc[-1]))
    return df


# ---------------------------------------------------------------- 2. （已移出）
# w_L 扫描见 A8_wL_full.py（40 个总体、0.70–1.00，Fig 1b 的唯一数据源）与 A8_wL_high.py
# （高端加密，用于确认"驼峰"）。原来的 24 总体粗网格 A8_wL_sweep.csv 已废弃。


# ---------------------------------------------------------------- 3. λ 扫描
def lam_sweep(nseed=20):
    rows = []
    for tag, w in (('0.82', BASELINE_SHARES), ('0.906', W_CN)):
        for lam in np.round(np.arange(0.0, 0.301, 0.025), 3):
            for sd in seeds(nseed):
                f, st = build(sd, w)
                Wc = []
                for c in CGRID_COARSE:
                    rho, S, d, V = solve(f, st, w, c=c, lam=lam)
                    Wc.append(welfare(f, V, S, d, c=c, lam=lam))
                Wc = np.array(Wc)
                i = int(np.argmin(Wc))
                rows.append({'w_L': tag, 'lam': lam, 'seed': sd,
                             'dip': Wc[i] - Wc[0], 'c_min': CGRID_COARSE[i],
                             'dip_pct': (Wc[i] - Wc[0]) / Wc[0]})
        sub = [r for r in rows if r['w_L'] == tag]
        print('  w_L=%s  dip(λ=0)=%.5f dip(λ=0.30)=%.5f'
              % (tag, np.mean([r['dip'] for r in sub if r['lam'] == 0.0]),
                 np.mean([r['dip'] for r in sub if r['lam'] == 0.30])))
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'A8_lambda_sweep.csv'), index=False)
    return df


if __name__ == '__main__':
    todo = sys.argv[1:] or ['comp', 'lam']
    if 'comp' in todo:
        print('=== 1. composition along c ===')
        comp()
    if 'lam' in todo:
        print('=== 3. lambda sweep ===')
        lam_sweep()
    print('done')
