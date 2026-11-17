"""
A10_federation.py — 联邦池：把同一笔钱按"区域"切开推进，会比一次建成更好吗？

背景
----
正文的结论是"一次建成，不要分期"。审稿人最自然的反驳是：
**"按区域推进不算分期吧？先建区域参考群体，再互认。"**
这个问题必须用同一套模型回答，否则 §6.2 的建议就是一句口号。

设计
----
两个区域（A = 中国口径 0.017/0.078/0.906，B = 印度口径 0.010/0.090/0.900），
区域间平均遗传距离是区域内的 φ = 1.5 倍。K = 2×3 = 6 个单元。

三条路径，**总成本相同**（都是一份覆盖两个基因库的参考群体：每企业 2κ；
分两阶段则 κ+κ）：
  P1 all-at-once   一次把区域内外全部打通（mA = 全 1）
  P2 geographic    先区域内、后区域间（mA = 块对角，mB = 跨区）
  P3 quality-tier  先精英块（H/M）、后含 L 的对（mA = 精英块，mB = 其余）
另给单区域基准 P0（K=3，成本 κ），用来把"联邦"与"不联邦"分开看。

报告口径
--------
depth      = min_p W(p) − W(0)          （绝对，百万元/企业）
depth_norm = depth / W(0)               （跨行业可比）
delta      = W(1) − W(0)
n_dips     = 路径上局部极小值个数（检验"两次洼地"）
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
import amodel  # noqa: E402
import amodel2 as A2  # noqa: E402

PG = np.linspace(0, 1, 41)
SEEDS = range(32)
PHI = 1.5
GAM, LAM = 0.45, 0.30
KAPPA = 0.039112


def masks(K, nreg=2):
    intra = np.zeros((K, K))
    for r in range(nreg):
        intra[3 * r:3 * r + 3, 3 * r:3 * r + 3] = 1.0
    cross = 1.0 - intra
    T = np.array([k % 3 for k in range(K)])
    q = np.isin(T, [0, 1]).astype(float)
    elite = np.outer(q, q)
    return {'ALL': np.ones((K, K)), 'INTRA': intra, 'CROSS': cross,
            'ELITE': elite, 'REST': 1.0 - elite}


def run(name, regions, mA_key, mB_key, two_stage, phi=PHI):
    W, R, D = [], [], []
    for s in SEEDS:
        firms, pk = A2.build2(amodel.RANDOM_SEED + s, regions, phi=phi)
        mk = masks(pk['K'], len(regions))
        w_, r_, d_ = [], [], []
        for p in PG:
            c1, c2 = A2.prog2(p, two_stage)
            out = A2.evaluateK(firms, pk, c1=c1, c2=c2,
                               mA=mk[mA_key] if mA_key else None,
                               mB=mk[mB_key] if mB_key else None,
                               gamma=GAM, lam=LAM)
            w_.append(out['W'])
            r_.append(out['T100'])
            d_.append(out['d'])
        W.append(w_)
        R.append(r_)
        D.append(d_)
    return np.array(W), np.array(R), np.array(D)


def dips(w):
    """局部极小（含端点不判）个数。"""
    n = 0
    for i in range(1, len(w) - 1):
        if w[i] < w[i - 1] - 1e-6 and w[i] < w[i + 1] - 1e-6:
            n += 1
    return n


def main():
    rows, curves = [], []

    specs = [
        ('P0 single region (CN)', ('CN',), None, None, False, 1.0),
        ('P1 all at once (CN+IN)', ('CN', 'IN'), 'ALL', None, False, 2.0),
        ('P2 geographic two-stage', ('CN', 'IN'), 'INTRA', 'CROSS', True, 2.0),
        ('P3 quality-tier two-stage', ('CN', 'IN'), 'ELITE', 'REST', True, 2.0),
    ]
    for name, regs, ka, kb, ts, cost_mult in specs:
        W, R, D = run(name, regs, ka, kb, ts)
        m = W.mean(0)
        i0 = 0
        j = int(np.argmin(m))
        dep = m[j] - m[i0]
        rows.append({'path': name, 'cost_in_kappa': cost_mult,
                     'W0': m[0], 'W1': m[-1], 'delta': m[-1] - m[0],
                     'depth': dep, 'depth_norm': dep / m[0],
                     'c_min': PG[j], 'mean_path': m.mean(),
                     'path_vs_W0': m.mean() - m[0],
                     'n_dips': dips(m), 'T100_end': R.mean(0)[-1]})
        for i, p in enumerate(PG):
            curves.append({'path': name, 'p': p, 'W_mean': m[i], 'W_sd': W[:, i].std(),
                           'T100': R.mean(0)[i]})
        print(f'{name:28s} depth={dep:+.5f} ({dep / m[0]:+.1%})  '
              f'delta={m[-1] - m[0]:+.5f}  c*={PG[j]:.2f}  dips={dips(m)}')

    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A10_summary.csv'), index=False)
    pd.DataFrame(curves).to_csv(os.path.join(OUT, 'A10_paths.csv'), index=False)

    # 联邦 vs 不联邦：终期改善的相对值
    s = pd.DataFrame(rows).set_index('path')
    d0 = s.loc['P0 single region (CN)', 'delta']
    d1 = s.loc['P1 all at once (CN+IN)', 'delta']
    print(f'\nfederation gain over single region: '
          f'delta {d0:.5f} -> {d1:.5f}  ({(d1 / d0 - 1):+.1%})')


if __name__ == '__main__':
    main()
