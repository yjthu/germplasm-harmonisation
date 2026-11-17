"""A8b_lambda_ext.py — 把 λ 扫描从 0.30 延长到 0.50。

动机：正文（§4.3、摘要、§6.4）引用 λ = 0.15 / 0.30 / 0.50 三档的洼地深度
（约 4% / 15% / 27%），但 A8_lambda_sweep.csv 只到 0.30，Fig 5a 也只画到 0.30。
读者在图上找不到正文最担心的那一档，这是"图与文不符"，必须补。

口径与 A8_enrich.lam_sweep 完全一致：同样的种子（RANDOM_SEED + 0..19）、
同样的 w_L（BASELINE_SHARES 与精确的 W_CN）、同样的 CGRID_COARSE（41 点）、
同一个 solve/welfare 默认参数（gamma=0.45, theta=2.0）。
先重算 λ=0.30 与已发布值比对，确认拼接无缝，再往右延伸。

输出：A8_lambda_ext.csv（列与 A8_lambda_sweep.csv 相同，含 λ=0.30 的重算行）
用法：python A8b_lambda_ext.py
"""
import os

import numpy as np
import pandas as pd

from amodel import build, solve, welfare
from A8_enrich import BASELINE_SHARES, W_CN, CGRID_COARSE, seeds

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
TAGS = (('0.82', BASELINE_SHARES), ('0.906', W_CN))
LAMS = np.round(np.arange(0.30, 0.501, 0.025), 3)      # 0.30 起，含自检点
NSEED = 20


def main():
    rows = []
    for tag, w in TAGS:
        for lam in LAMS:
            for sd in seeds(NSEED):
                f, st = build(sd, w)
                Wc = []
                for c in CGRID_COARSE:
                    rho, S, d, V = solve(f, st, w, c=c, lam=lam)
                    Wc.append(welfare(f, V, S, d, c=c, lam=lam))
                Wc = np.array(Wc)
                i = int(np.argmin(Wc))
                rows.append({'w_L': tag, 'lam': float(lam), 'seed': sd,
                             'dip': Wc[i] - Wc[0], 'c_min': CGRID_COARSE[i],
                             'dip_pct': (Wc[i] - Wc[0]) / Wc[0]})
        sub = [r for r in rows if r['w_L'] == tag]
        print('  w_L=%s  dip(λ=0.50)=%.5f'
              % (tag, np.mean([r['dip'] for r in sub if r['lam'] == 0.50])),
              flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(OUT, 'A8_lambda_ext.csv'), index=False)

    # ---- 自检：λ=0.30 必须与已发布值一致，否则两段不能拼
    old = pd.read_csv(os.path.join(OUT, 'A8_lambda_sweep.csv'))
    worst = 0.0
    for tag, _ in TAGS:
        a = old[(old.w_L.astype(str) == tag) & (np.isclose(old.lam, 0.30))]
        b = df[(df.w_L.astype(str) == tag) & (np.isclose(df.lam, 0.30))]
        a = a.sort_values('seed').reset_index(drop=True)
        b = b.sort_values('seed').reset_index(drop=True)
        assert len(a) == len(b), (tag, len(a), len(b))
        worst = max(worst, float(np.max(np.abs(a.dip.values - b.dip.values))))
        print('  overlap check w_L=%s  n=%d  max|Δdip|=%.3e'
              % (tag, len(a), float(np.max(np.abs(a.dip.values - b.dip.values)))))
    print('worst overlap deviation = %.3e' % worst)
    print('saved A8_lambda_ext.csv (%d rows)' % len(df))


if __name__ == '__main__':
    main()
