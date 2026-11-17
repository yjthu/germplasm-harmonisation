"""
run_A.py — 文章 A 的数值回归清单（沿用前作 run_all.py 的习惯）。

    python run_A.py              # 全部重算
    python run_A.py --verify-only   # 只跑校验，与 EXPECTED 对表

放进 CI 的意义：论文里每一个被引用的数字都绑定在这里。
任何改动（参数、网格、随机种子）只要移动了其中一项，就会立刻失败，
而不是等到审稿人复现时才发现。
"""
import os
import sys
import numpy as np
import pandas as pd

CODE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(CODE, os.pardir, 'results')
sys.path.insert(0, CODE)
from amodel import (build, evaluate, curve, solve, welfare, BASELINE_SHARES,  # noqa: E402
                    CNY_PER_USD, N_FIRMS_CN, RANDOM_SEED)

CGRID = np.linspace(0, 1, 51)
W_CN906 = np.array([0.017, 0.078, 0.906])
W_CN943 = np.array([0.017, 0.041, 0.943])
W_IN85 = np.array([0.020, 0.130, 0.850])
W_IN90 = np.array([0.010, 0.090, 0.900])
KAPPA = {'platform_high': 0.039112, 'platform_low': 0.013037,
         'technical_high': 0.000710, 'technical_low': 0.000350}

# §3.1 的精确份额（144 / 677 / 7900 除以 8721），§5.3 的桥表按此口径
SH_EXACT = np.array([0.016511867905056758, 0.07762871230363488,
                     0.9058594197913084])

_CURVE = {}
_BR = None


def gcurve(tag):
    if tag not in _CURVE:
        sh = {'base': BASELINE_SHARES, 'cn906': W_CN906, 'cn943': W_CN943,
              'in85': W_IN85, 'in90': W_IN90}[tag]
        _CURVE[tag] = curve(shares=sh, seeds=range(40), cgrid=CGRID)
    return _CURVE[tag]


def trough(Wm):
    m = Wm.mean(0)
    j = int(np.argmin(m))
    return m[j] - m[0], float(CGRID[j]), float(m[0]), float(m[-1])


def c_t100():
    _, R = gcurve('base')
    return float(R.mean(0)[0])


def c_dip(tag):
    return trough(gcurve(tag)[0])[0]


def c_cmin(tag):
    return trough(gcurve(tag)[0])[1]


def c_kstar(tag):
    Wm = gcurve(tag)[0].mean(0)
    return float(Wm[-1] - Wm[0])


def c_lambda(lam):
    Wm, _ = curve(shares=W_CN906, seeds=range(12), cgrid=CGRID,
                  mode='gamma', lam=lam)
    return trough(Wm)[0]


def c_distance(eta):
    Wm, _ = curve(shares=W_CN906, seeds=range(16), cgrid=CGRID,
                  mode='distance', eta=eta)
    return trough(Wm)[0]


_AGG = None


def aggregate():
    """24 个实现在 41 点网格上的汇总 (R, S, D, W)，两个分解检查共用。"""
    global _AGG
    if _AGG is not None:
        return _AGG
    cache, R, S, D, W = {}, [], [], [], []
    for c in np.linspace(0, 1, 41):
        acc = []
        for s in range(24):
            if s not in cache:
                cache[s] = build(s, W_CN906)
            f, st = cache[s]
            rho, Sb, d, V = solve(f, st, W_CN906, c=c, gamma=0.45, lam=0.30)
            acc.append((rho, Sb, d,
                        welfare(f, V, Sb, d, gamma=0.45, lam=0.30, c=c)))
        R.append(np.mean([a[0] for a in acc], 0))
        S.append(np.mean([a[1] for a in acc], 0))
        D.append(np.mean([a[2] for a in acc], 0))
        W.append(np.mean([a[3] for a in acc]))
    _AGG = tuple(map(np.array, (R, S, D, W)))
    return _AGG


def c_channels():
    """解析分解与数值微分的最大偏差（应 < 1e-3）。"""
    R, S, D, W = aggregate()
    C = np.linspace(0, 1, 41)
    worst = 0.0
    for k in range(1, len(C) - 1, 10):
        h = C[k + 1] - C[k - 1]
        dS = (S[k + 1] - S[k - 1]) / h
        dd = (D[k + 1] - D[k - 1]) / h
        pool = 0.5 * sum(W_CN906[t] * (0.3 + 0.7 * R[k, t]) * dS[t] for t in range(3))
        pen = 0.45 * sum(W_CN906[t] * R[k, t] * (D[k, t] - (1 - C[k]) * dd[t])
                         for t in range(3))
        worst = max(worst, abs((pool + pen) - (W[k + 1] - W[k - 1]) / h))
    return worst


def c_pool0():
    """池通道在 c=0.01 处的值（论文 §4.2 引用）。"""
    R, S, _, _ = aggregate()
    C = np.linspace(0, 1, 41)
    dS = (S[1] - S[0]) / (C[1] - C[0])
    return 0.5 * sum(W_CN906[t] * (0.3 + 0.7 * R[0, t]) * dS[t] for t in range(3))


def c_npv(T, horizon=5, r=0.05):
    W = gcurve('cn906')[0].mean(0)
    num = sum((np.interp(min(1, t / T), CGRID, W) -
               KAPPA['platform_high'] / T * (1 if t <= T else 0)) / (1 + r) ** t
              for t in range(1, horizon + 1))
    den = sum(W[0] / (1 + r) ** t for t in range(1, horizon + 1))
    return num / den


def c_kernel():
    """amodel2 在单区域、全掩码下必须与 amodel 逐位一致（4 个种子 × 5 个 c）。"""
    import amodel2 as A2
    worst = 0.0
    for s in range(4):
        f1, st1 = build(200 + s, W_CN906)
        f2, pk2 = A2.build2(200 + s, ('CN',))
        for c in np.linspace(0, 1, 5):
            w1 = evaluate(f1, st1, W_CN906, c, gamma=0.45, lam=0.30)['W']
            w2 = A2.evaluateK(f2, pk2, c1=c, c2=c,
                              mA=np.ones((3, 3)), mB=np.zeros((3, 3)),
                              gamma=0.45, lam=0.30)['W']
            worst = max(worst, abs(w1 - w2))
    return worst


def c_bridge(T=5):
    """把产业维持在不作为水平所需的财政成本（§5.3 的 B(T)）。

    口径与 A9_instruments.py 一致：精确份额（144 / 677 / 7900 除以 8721），
    而不是正文表格里三位小数的 0.017 / 0.078 / 0.906。两者在 c=0 处相差
    0.04%，但 B(T) 是两个均值之差，相对误差放大到 0.5%，因此必须同口径，
    否则 CI 复现不出 §5.3 的表。
    """
    global _BR
    if _BR is None:
        _BR = curve(shares=SH_EXACT, seeds=range(40), cgrid=CGRID)[0]
    W = _BR
    W0 = W[:, 0]
    gap = np.zeros(len(W))
    for t in range(1, T + 1):
        c = min(1.0, t / T)
        gap += np.maximum(0.0, W0 - np.array([np.interp(c, CGRID, W[i])
                                             for i in range(len(W))]))
    return float(gap.mean())


# name, callable, expected, tolerance
def c_cov_nest():
    """covmod 与 amodel2 在 K0=0 时必须逐位退回原模型（覆盖项的嵌套性）。"""
    import amodel2 as A2
    import covmod as CV
    worst = 0.0
    for s in range(3):
        f1, st1 = build(200 + s, W_CN906)
        f2, pk2 = A2.build2(200 + s, ('CN',))
        for c in (0.0, 0.4, 1.0):
            r1, S1, d1, V1 = solve(f1, st1, W_CN906, gamma=0.45, lam=0.30, c=c)
            r2, S2, d2, V2, _ = CV.solve_cov(f1, st1, W_CN906, c=c, K0=0.0,
                                             gamma=0.45, lam=0.30)
            r3, S3, d3, V3 = A2.solveK(f2, pk2, c1=c, c2=c, K0=0.0,
                                       gamma=0.45, lam=0.30)
            worst = max(worst, np.max(np.abs(V1 - V2)), np.max(np.abs(V1 - V3)))
    return worst


def c_gate(K0):
    """质量门槛在带覆盖项时的价值（§4.4 的 0.028 与 §4.6 的 0.016）。"""
    import covmod as CV
    d = []
    for s in range(40):
        f, st = build(RANDOM_SEED + s, W_CN906)
        _, S0, d0, _, _ = CV.solve_cov(f, st, W_CN906, c=0.0, K0=K0,
                                       gamma=0.45, lam=0.30)
        _, S1, d1, _, _ = CV.solve_cov(f, st, W_CN906, c=0.0, K0=K0,
                                       gamma=0.45, lam=0.30, gate=(1, 1, 0))
        d.append(CV.welfare_cov(f, S1, d1, c=0.0, gamma=0.45, lam=0.30)
                 - CV.welfare_cov(f, S0, d0, c=0.0, gamma=0.45, lam=0.30))
    return float(np.mean(d))


CHECKS = [
    ('T100 at c=0, published shares',        c_t100,            0.21823, 2e-3),
    ('trough depth, published shares',       lambda: c_dip('base'),  -0.00321, 2e-4),
    ('trough depth, China w_L=0.906',        lambda: c_dip('cn906'), -0.00771, 2e-4),
    ('trough depth, China w_L=0.943',        lambda: c_dip('cn943'), -0.01051, 2e-4),
    ('trough depth, India w_L=0.85',         lambda: c_dip('in85'),  -0.00444, 2e-4),
    ('trough depth, India w_L=0.90',         lambda: c_dip('in90'),  -0.00693, 2e-4),
    ('trough location, China w_L=0.906',     lambda: c_cmin('cn906'), 0.34,    1e-6),
    ('break-even kappa, published shares',   lambda: c_kstar('base'), 0.09464, 5e-4),
    ('break-even kappa, China w_L=0.906',    lambda: c_kstar('cn906'), 0.07986, 5e-4),
    ('break-even kappa, China w_L=0.943',    lambda: c_kstar('cn943'), 0.07310, 5e-4),
    ('trough at lambda=0.15',                lambda: c_lambda(0.15), -0.00010, 1e-4),
    ('trough at lambda=0.50',                lambda: c_lambda(0.50), -0.03702, 5e-4),
    ('trough under distance channel',        lambda: c_distance(2.5), -0.00863, 5e-4),
    ('analytic vs numerical dW/dc (max)',    c_channels,         0.0,      1e-3),
    ('pool channel at c=0.01',               c_pool0,          -0.07223, 1e-3),
    ('NPV ratio, T=1, 5-year horizon',       lambda: c_npv(1),   1.77385,  5e-3),
    ('NPV ratio, T=5, 5-year horizon',       lambda: c_npv(5),   1.08988,  5e-3),
    ('NPV ratio, T=10, 5-year horizon',      lambda: c_npv(10),  0.89469,  5e-3),
    ('two kernels agree (max |dW|)',         c_kernel,           0.0,      1e-9),
    ('bridge cost, T=5',                     lambda: c_bridge(5),  0.014211, 5e-5),
    ('bridge cost, T=10',                    lambda: c_bridge(10), 0.030344, 5e-5),
    ('coverage kernel nests at K0=0',        c_cov_nest,        0.0,      1e-9),
    ('quality floor value, no coverage',     lambda: c_gate(0.0),  0.01574, 5e-4),
    ('quality floor value, K0=0.02',         lambda: c_gate(0.02), 0.00270, 5e-4),
]

if __name__ == '__main__':
    verify = '--verify-only' in sys.argv
    print(f'{"check":42s} {"value":>11s} {"expected":>11s} {"status":>7s}')
    print('-' * 78)
    fails = 0
    rows = []
    for name, fn, exp, tol in CHECKS:
        got = float(fn())
        ok = abs(got - exp) <= tol
        fails += (not ok)
        print(f'{name:42s} {got:11.5f} {exp:11.5f} {"PASS" if ok else "FAIL":>7s}')
        rows.append({'check': name, 'value': got, 'expected': exp, 'pass': ok})
    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'A_verify.csv'), index=False)
    print('-' * 78)
    print(f'{len(CHECKS) - fails}/{len(CHECKS)} passed')
    sys.exit(0 if fails == 0 else 1)
