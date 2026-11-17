"""covmod.py — 覆盖项（coverage）扩展内核。

动机：原模型里 S_φ 是贡献者数据质量的加权平均，因此 500 家企业的池与 8,000 家
的每标记精度相同。真实育种中，预测精度既取决于训练群体的**质量**（S），也取决
于它**覆盖了行业种质的多少**：只能从参与企业取样，池子代表不了没参与的那部分。

做法：把可用精度写成质量乘以覆盖因子

    A_φ = S_φ · C(N),   C(N) = N / (N + K0),   N = Σ_ψ n_ψ ρ_ψ

N 是参与份额（0–1），K0 是半饱和参量：N = K0 时精度只到上限的一半。K0 有直接
读法——"池子要覆盖到行业多大比例才算成熟"。

嵌套性：K0 ≤ 0 时 C ≡ 1、A_φ ≡ S_φ，与 amodel.solve 逐位一致（同一 Euler 方案、
同一初值、同一容差）。
"""
import numpy as np
from model.config import K_EVOL as _K, RHO_H0, RHO_M0, RHO_L0
import amodel as A


def coverage(rho, w, K0, measure='head', meanI=None):
    """覆盖因子 C(N)。K0 <= 0 时返回 1，即原模型。

    measure='head' : N = Σ n_ψ ρ_ψ（按参与企业数计）
    measure='info' : N = Σ n_ψ ρ_ψ I_ψ（按带来的信息量计，弱企业贡献按自身质量折算）
    """
    if K0 <= 0:
        return 1.0
    r = np.asarray(rho, dtype=float)
    ww = np.asarray(w, dtype=float)
    if measure == 'info':
        if meanI is None:
            raise ValueError("measure='info' 需要 meanI")
        N = float(np.sum(ww * r * np.asarray(meanI, dtype=float)))
    else:
        N = float(np.sum(ww * r))
    return N / (N + K0) if N > 0 else 0.0


def _rho_star(firms, V):
    types, F = firms['types'], firms['F']
    out = np.zeros(3)
    for t in range(3):
        m = types == t
        if m.sum() > 0:
            out[t] = (F[m] < V[m]).mean()
    return np.clip(out, 0.0, 1.0)


def solve_cov(firms, stats, w, c=0.0, K0=0.10, gamma=A.GAMMA, lam=A.LAMBDA,
              theta=A.THETA, mode='gamma', eta=2.5, dt=0.1, t_max=50.0,
              tol=1e-4, rho0=None, measure='head', gate=None,
              pool_mode='conditional'):
    """带覆盖项的均衡，与 amodel.solve 同一 Euler 方案。返回 (rho, S_eff, d, V, C)。

    pool_mode='conditional' 时池质量用采纳者条件均值（与 amodel.solve 同义）。
    """
    if mode == 'distance':
        mD = stats['mean_D'] * np.exp(-eta * c)
        g_eff = gamma
    else:
        mD = stats['mean_D']
        g_eff = gamma * (1.0 - c)
    st = {'mean_I': stats['mean_I'], 'mean_D': mD, 'omega': np.exp(-theta * mD)}

    rho = np.array([RHO_H0, RHO_M0, RHO_L0] if rho0 is None else rho0, float)
    wg = np.asarray(w, float) if gate is None else (np.asarray(w, float) * np.asarray(gate, float))

    if pool_mode == 'conditional':
        def pool_fn(r, Ibar):
            S_, d_ = A.pool(st, r, wg, theta, Ibar)
            return S_ * coverage(r, wg, K0, measure, st['mean_I']), d_

        def prem_fn(S_, d_):
            return A.premiums(firms, S_, d_, gamma=g_eff, lam=lam)

        rho, Se, d, V = A.solve_flexible(firms, pool_fn, prem_fn, rho0=rho)
        C = coverage(rho, wg, K0, measure, st['mean_I'])
        return rho, Se, d, V, C

    for _ in range(int(t_max / dt)):
        S, d = A.pool(st, rho, wg, theta)
        Se = S * coverage(rho, w, K0, measure, stats['mean_I'])
        V = A.premiums(firms, Se, d, gamma=g_eff, lam=lam)
        rs = _rho_star(firms, V)
        rho = np.clip(rho + dt * _K * (rs - rho), 0.0, 1.0)
        if np.max(np.abs(rs - rho)) < tol:
            break
    S, d = A.pool(st, rho, wg, theta)
    C = coverage(rho, wg, K0, measure, stats['mean_I'])
    Se = S * C
    V = A.premiums(firms, Se, d, gamma=g_eff, lam=lam)
    return rho, Se, d, V, C


def welfare_cov(firms, Se, d, c=0.0, gamma=A.GAMMA, lam=A.LAMBDA, mode='gamma'):
    """与 amodel.welfare 同构，只把 S 换成 S_eff。"""
    types, I, F = firms['types'], firms['I'], firms['F']
    g_eff = gamma * (1.0 - c) if mode == 'gamma' else gamma
    S_i = np.array([Se[t] for t in types])
    d_i = np.array([d[t] for t in types])
    a = A.ALPHA * I + A.BETA * S_i - g_eff * d_i
    Vf = a - lam * A.BETA * S_i
    spill = lam * A.BETA * S_i
    return float(np.mean(spill + np.maximum(Vf - F, 0.0)))
