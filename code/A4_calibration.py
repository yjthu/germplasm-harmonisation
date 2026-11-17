"""
A4_calibration.py — 用公开数据替换两处外部假设：w_L 与 κ。

输出
  1. 基线复现校验：默认份额下 T100 是否回到 published 的 0.170
  2. 类型份额的官方标定（中国 2023、印度）
  3. κ 的两个独立成本基准（自底向上 / 自顶向下）与盈亏平衡 κ*
  4. 重标定后的 W(c)、dip、κ*、成本有效性
所有数字写入 A4_*.csv。
"""
import os
import numpy as np
import pandas as pd
from amodel import (build, evaluate, curve, BASELINE_SHARES, CNY_PER_USD,
                    N_FIRMS_CN)

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
CGRID = np.linspace(0, 1, 51)
SEEDS = range(40)


def summarise(W, tag, kappa=None):
    m = W.mean(0)
    i = int(np.argmin(m))
    local = 0 < i < len(m) - 1 and m[i] < m[0] and m[i] < m[-1]
    row = {'tag': tag, 'W0': m[0], 'W_mid': m[len(m) // 2], 'W1': m[-1],
           'c_at_min': float(CGRID[i]), 'dip': float(m[i] - m[0]),
           'dip_pct': float((m[i] - m[0]) / m[0]) if m[0] else np.nan,
           'gain_full': float(m[-1] - m[0]),
           'kstar': float(m[-1] - m[0]), 'nonmonotone': bool(local)}
    if kappa is not None:
        net = m - kappa * CGRID
        row['c_star'] = float(CGRID[int(np.argmax(net))])
        row['BC'] = float((m[-1] - m[0]) / kappa)
    return row


# ----------------------------------------------------------------- 1. 复现
print('=== 1. 基线复现（默认份额 w=(.03,.15,.82)）===')
W, R = curve(shares=BASELINE_SHARES, seeds=SEEDS, cgrid=[0.0])
print(f'  T100(c=0) = {R.mean(0)[0]:.4f}   [published 0.170, run_all 期望 0.170±1e-3]')

# ------------------------------------------------------------- 2. 份额标定
print('\n=== 2. 类型份额的官方标定 ===')
# 中国 2023（农业农村部口径，见 MANIFEST）
cn = {'n_firms': 8721, 'own_breeding': 500, 'integrated': 144, 'elite': 69,
      'marketing_only': 7900}
wH = cn['integrated'] / cn['n_firms']
wM = (cn['own_breeding'] - cn['integrated']) / cn['n_firms']
cn_hi = np.array([wH, wM, 1 - wH - wM])          # L = 0.942
cn_lo = np.array([wH, 1 - wH - cn['marketing_only'] / cn['n_firms'],
                  cn['marketing_only'] / cn['n_firms']])  # L = 0.906
# 印度：约 550 家私营企业，10–15% 参与研发（National Seed Congress 2023）
in_hi = np.array([0.02, 0.13, 0.85])
in_lo = np.array([0.01, 0.09, 0.90])

share_rows = [
    {'source': 'FARSYS baseline (assumption)', 'w_H': 0.03, 'w_M': 0.15, 'w_L': 0.82},
    {'source': 'China 2023, integrated-only as H (lower w_L)', 'w_H': wH,
     'w_M': cn['marketing_only'] and (1 - wH - 7900 / 8721), 'w_L': 7900 / 8721},
    {'source': 'China 2023, own-breeding split (upper w_L)', 'w_H': wH,
     'w_M': wM, 'w_L': 1 - wH - wM},
    {'source': 'India, 10-15% of ~550 firms do R&D (upper)', 'w_H': 0.02,
     'w_M': 0.13, 'w_L': 0.85},
    {'source': 'India (lower)', 'w_H': 0.01, 'w_M': 0.09, 'w_L': 0.90},
]
pd.DataFrame(share_rows).to_csv(os.path.join(OUT, 'A4_shares.csv'), index=False)
for r in share_rows:
    print(f"  {r['source']:52s} w=({r['w_H']:.3f},{r['w_M']:.3f},{r['w_L']:.3f})")

# --------------------------------------------------------------- 3. κ 基准
print('\n=== 3. κ 的两个独立成本基准 ===')
# (a) 自底向上：共同参考群体的技术成本
n_lines = 2000                     # 训练/参考群体规模（CGIAR/CIMMYT 量级）
geno_lo, geno_hi = 12.0, 30.0      # USD/sample：DArTag 12；GBS/SNP array >20–30
pheno_lo, pheno_hi = 100.0, 200.0  # USD/plot（发展中国家多点试验）
n_env = 2
c_lo_usd = n_lines * (geno_lo + n_env * pheno_lo)
c_hi_usd = n_lines * (geno_hi + n_env * pheno_hi)
# (b) 自顶向下：国家共享育种服务平台
#     CGIAR EiB 六年 68M USD，其中 M3+M4+M5 = 37.9M → 6.3M/yr
eib_module_per_yr = (6.367 + 10.434 + 21.099) / 6 * 1e6
c_plat_lo_usd = eib_module_per_yr * 5 * 0.5      # 单一国家、5 年、平台规模取半
c_plat_hi_usd = eib_module_per_yr * 5 * 1.5

kap = {
    'technical_low': c_lo_usd * CNY_PER_USD / 1e6 / N_FIRMS_CN,
    'technical_high': c_hi_usd * CNY_PER_USD / 1e6 / N_FIRMS_CN,
    'platform_low': c_plat_lo_usd * CNY_PER_USD / 1e6 / N_FIRMS_CN,
    'platform_high': c_plat_hi_usd * CNY_PER_USD / 1e6 / N_FIRMS_CN,
}
print(f'  (a) 参考群体技术成本  {c_lo_usd/1e6:.2f}–{c_hi_usd/1e6:.2f} M USD '
      f'= {c_lo_usd*CNY_PER_USD/1e6:.1f}–{c_hi_usd*CNY_PER_USD/1e6:.1f} M RMB')
print(f'  (b) 国家平台 5 年预算  {c_plat_lo_usd/1e6:.0f}–{c_plat_hi_usd/1e6:.0f} M USD '
      f'= {c_plat_lo_usd*CNY_PER_USD/1e6:.0f}–{c_plat_hi_usd*CNY_PER_USD/1e6:.0f} M RMB')
for k, v in kap.items():
    print(f'  κ({k:14s}) = {v:.5f} M RMB / firm')
pd.DataFrame([{'anchor': k, 'kappa_MRMB': v} for k, v in kap.items()]).to_csv(
    os.path.join(OUT, 'A4_kappa_anchors.csv'), index=False)

# -------------------------------------------------- 4. 重标定后的福利曲线
print('\n=== 4. 重标定后的 W(c) ===')
cases = [('FARSYS baseline', BASELINE_SHARES),
         ('China 2023 (w_L=0.906)', cn_lo),
         ('China 2023 (w_L=0.942)', cn_hi),
         ('India (w_L=0.85)', in_hi),
         ('India (w_L=0.90)', in_lo)]
rows = []
store = {}
for tag, sh in cases:
    Wc, Rc = curve(shares=sh, seeds=SEEDS, cgrid=CGRID)
    store[tag] = Wc
    # κ 用平台上限（最保守）
    rows.append(summarise(Wc, tag, kappa=kap['platform_high']))
    print(f'  {tag:26s} W0={rows[-1]["W0"]:.4f} W1={rows[-1]["W1"]:.4f} '
          f'dip={rows[-1]["dip"]:+.4f} @c={rows[-1]["c_at_min"]:.2f} '
          f'κ*={rows[-1]["kstar"]:.4f} c*(κ_hi)={rows[-1]["c_star"]:.2f}')
d = pd.DataFrame(rows)
d.to_csv(os.path.join(OUT, 'A4_recalibrated.csv'), index=False)

# 完整曲线（供画图）
for tag, Wc in store.items():
    safe = tag.replace(' ', '_').replace('(', '').replace(')', '').replace('=', '')
    np.savetxt(os.path.join(OUT, f'A4_curve_{safe}.csv'),
               np.column_stack([CGRID, Wc.mean(0), Wc.std(0)]), delimiter=',',
               header='c,W_mean,W_sd', comments='')

# ---------------------------------------------- 5. 成本有效性（相对 R&D）
print('\n=== 5. 成本有效性 ===')
ben = float(d.iloc[1]['gain_full']) * N_FIRMS_CN      # M RMB（用 w_L=.906 口径）
rd_cn = 7600.0                                         # 2023 企业科研投入 76 亿元
print(f'  全社会收益（N={N_FIRMS_CN}) = {ben:.0f} M RMB = 年度企业研发投入的 {ben/rd_cn*100:.1f}%')
for k, v in kap.items():
    print(f'  成本 {k:14s} = {v*N_FIRMS_CN:7.0f} M RMB '
          f'({v*N_FIRMS_CN/rd_cn*100:5.2f}% of R&D)  B/C = {ben/(v*N_FIRMS_CN):6.1f}')
print('\nsaved A4_*.csv')
