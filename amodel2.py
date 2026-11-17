"""
amodel2.py — amodel.py 的 K-单元推广（两区域/联邦池、按对施加兼容性）。

为什么需要第二个内核
--------------------
amodel.py 沿用前作的 3-类型结构：距离是 3×3，ρ 是 3 维，兼容性 c 是标量
（γ_eff = γ(1−c)）。要回答"分区域推进会不会更好"，必须让 c 作用在
*按对（pairwise）* 的距离上：区域内先对齐、区域间后对齐。于是

    d_k(c) = Σ_j n_j ρ_j D_kj (1 − r_kj) / Σ_j n_j ρ_j,     r_kj = max(c1·mA_kj, c2·mB_kj)

其中 mA/mB 是两张"哪些对已被覆盖"的 0/1 掩码。当 mA = mB = 1、c1 = c2 = c 时，
d_k = (1−c)·Σ n_j ρ_j D_kj / Σ n_j ρ_j，与 amodel 的标量口径**逐字一致**。
一致性由 run_A.py 的第 19 项校验（两内核 W 路径最大偏差 < 1e-9）守住。

第三个改动：门槛（gate）。gate_k = 0 的单元可以采纳、但**不进入池**
（其数据不计入 S）。这是 §6.2 "staged admission by data quality" 的模型对应物，
也是"材料与测量"类杠杆，而不是文件格式类杠杆。

不改变的：V = αI + (1−λ)βS − γd 的结构、F 的分布、最好反应动力学（k=0.2, dt=0.1）。
"""
import numpy as np

import amodel
from amodel import (ALPHA, BETA, GAMMA, THETA, LAMBDA, DELTA,
                    generate_firms, generate_distance_matrix)

# 两个"区域"的类型份额：A = 中国 2023，B = 更碎片化的一方（印度口径）
REGION_SHARES = {
    'CN': np.array([0.017, 0.078, 0.906]),
    'IN': np.array([0.010, 0.090, 0.900]),
    'PUB': np.array([0.030, 0.150, 0.820]),
}
RHO0_BY_TYPE = np.array([0.10, 0.02, 0.00])


# ----------------------------------------------------------------------
# 建总体
# ----------------------------------------------------------------------
def build2(seed, regions=('CN',), phi=1.5, n=1000):
    """返回 (firms, pack)。

    firms: types, I, F, cell, n_firms
    pack : mI (K,), mD (K,K), n (K,), K, T (每单元的类型)
    phi  : 区域间距离相对区域内距离的倍数。
    """
    if isinstance(regions, str):
        regions = (regions,)
    K = 3 * len(regions)
    R = len(regions)
    types_all, I_all, F_all, cell_all = [], [], [], []
    mI = np.zeros(K)
    mD_own = {}          # (r, i, j) -> 区域内类型对均值距离
    n_cal = np.zeros(K)  # 标定份额（进池用，与 amodel 的约定一致）
    n_emp = np.zeros(K)  # 样本实现数（加总福利用）

    for r, tag in enumerate(regions):
        sh = REGION_SHARES[tag] if isinstance(tag, str) else np.asarray(tag, float)
        sh = sh / sh.sum()
        if len(regions) == 1:
            # 单区域：完全复用 amodel.build，保证与主口径同源
            f, st = amodel.build(seed, sh, n=n)
            mI_in = st['mean_I']
            mD_in = st['mean_D']
        else:
            f = generate_firms(n, shares=sh, seed=seed + 101 * r)
            D, _ = generate_distance_matrix(f, seed=seed + 101 * r)
            tp = f['types']
            mI_in = np.array([f['I'][tp == t].mean() if (tp == t).any() else 0.0
                              for t in range(3)])
            mD_in = np.zeros((3, 3))
            for i in range(3):
                for j in range(3):
                    mi, mj = tp == i, tp == j
                    if mi.any() and mj.any():
                        mD_in[i, j] = D[np.ix_(mi, mj)].mean()
        for t in range(3):
            k = 3 * r + t
            mI[k] = mI_in[t]
            m = f['types'] == t
            n_cal[k] = sh[t] / R          # 区域等权
            n_emp[k] = m.sum()
        mD_own[r] = mD_in
        types_all.append(f['types'])
        I_all.append(f['I'])
        F_all.append(f['F'])
        cell_all.append(3 * r + f['types'])

    n_emp = n_emp / n_emp.sum()
    mD = np.zeros((K, K))
    for r1 in range(len(regions)):
        for r2 in range(len(regions)):
            for i in range(3):
                for j in range(3):
                    if r1 == r2:
                        v = mD_own[r1][i, j]
                    else:
                        v = phi * 0.5 * (mD_own[r1][i, j] + mD_own[r2][i, j])
                    mD[3 * r1 + i, 3 * r2 + j] = min(v, 1.0)

    firms = {'types': np.concatenate(types_all),
             'I': np.concatenate(I_all),
             'F': np.concatenate(F_all),
             'cell': np.concatenate(cell_all),
             'n_firms': int(sum(len(x) for x in types_all))}
    pack = {'mI': mI, 'mD': mD, 'n': n_cal, 'nc': n_emp, 'K': K,
            'T': np.array([k % 3 for k in range(K)])}
    return firms, pack


# ----------------------------------------------------------------------
# 池、求解、福利
# ----------------------------------------------------------------------
def _cov(pack, rho, gate, K0):
    """覆盖因子 C(N)=N/(N+K0)，N 为参与份额。K0<=0 时返回 1（原模型）。"""
    if K0 <= 0:
        return 1.0
    nin = pack['n'] * rho
    if gate is not None:
        nin = nin * np.asarray(gate, float)
    N = float(np.sum(nin))
    return N / (N + K0) if N > 0 else 0.0


def poolK(pack, rho, mD_pen, mD_omega=None, theta=THETA, gate=None, K0=0.0,
          Ibar=None):
    """S_k 与 d_k。gate_k=0 的单元不进池（但其采纳仍然发生）。

    mD_pen   : 进入 d_k 的距离（兼容性投资后*被缩短*的那个）
    mD_omega : 进入 ω 的距离（gamma 口径下**不变**，因为投资只削减罚金不改变
               种质本身；这与 amodel 的标量口径一致，也是两条口径的区别所在）
    Ibar     : 各单元进入池的数据质量；缺省用标定均值（旧口径），
               传入采纳者条件均值即乙方案（与 amodel.pool 同义）。
    """
    K = pack['K']
    if mD_omega is None:
        mD_omega = mD_pen
    nin = pack['n'] * rho
    if gate is not None:
        nin = nin * np.asarray(gate, float)
    mI = pack['mI'] if Ibar is None else np.asarray(Ibar, float)
    om = np.exp(-theta * mD_omega)
    S = np.zeros(K)
    d = np.zeros(K)
    for p in range(K):
        # 与 amodel.pool 相同的求和顺序，保证单区域时逐位一致
        num = sum(nin[j] * mI[j] * om[p, j] for j in range(K))
        den = sum(nin[j] * om[p, j] for j in range(K))
        S[p] = num / den if den > 1e-12 else 0.0
        dn = sum(nin[j] * mD_pen[p, j] for j in range(K))
        dd = sum(nin[j] for j in range(K))
        d[p] = dn / dd if dd > 1e-12 else 0.0
    if K0 > 0:
        S = S * _cov(pack, rho, gate, K0)
    return S, d


def premiumsK(firms, pack, S, d, gamma=GAMMA, lam=LAMBDA):
    cell = firms['cell']
    V = np.zeros(firms['n_firms'])
    for k in range(pack['K']):
        m = cell == k
        if m.any():
            V[m] = ALPHA * firms['I'][m] + (1 - lam) * BETA * S[k] - gamma * d[k]
    return V


def _target(firms, V, K):
    cell, F = firms['cell'], firms['F']
    rho = np.zeros(K)
    for k in range(K):
        m = cell == k
        if m.any():
            rho[k] = (F[m] < V[m]).mean()
    return np.clip(rho, 0.0, 1.0)


def _adopter_means_cell(firms, V, K):
    """各单元内部采纳者的数据质量均值（无人采纳时回落到单元总体均值）。"""
    cell, I, F = firms['cell'], firms['I'], firms['F']
    adopt = F < V
    out = np.zeros(K)
    for k in range(K):
        m = (cell == k) & adopt
        if m.any():
            out[k] = I[m].mean()
        else:
            mm = cell == k
            out[k] = I[mm].mean() if mm.any() else 0.0
    return out


def solveK(firms, pack, c1=0.0, c2=0.0, mA=None, mB=None, gamma=GAMMA,
           lam=LAMBDA, theta=THETA, gate=None, F_scale=1.0,
           k_ev=0.2, dt=0.1, t_max=50.0, tol=1e-4, K0=0.0,
           pool_mode='conditional'):
    """在两张掩码的覆盖度 (c1, c2) 下求最好反应不动点。"""
    K = pack['K']
    if mA is None:
        mA = np.ones((K, K))
    if mB is None:
        mB = np.zeros((K, K))
    relief = np.maximum(c1 * np.asarray(mA, float), c2 * np.asarray(mB, float))
    mD_pen = pack['mD'] * (1.0 - np.clip(relief, 0.0, 1.0))
    mD_om = pack['mD']          # 池权重用未被投资改变的距离

    rho = np.array([RHO0_BY_TYPE[t] for t in pack['T']], float)
    if pool_mode == 'conditional':
        firms = dict(firms)
        firms['F'] = firms['F'] * F_scale
        Ibar = np.asarray(pack['mI'], dtype=float).copy()
        S, d = poolK(pack, rho, mD_pen, mD_om, theta, gate, K0)
        hold = 0
        for _ in range(2000):
            V = premiumsK(firms, pack, S, d, gamma, lam)
            adopt = firms['F'] < V
            rho_s = _target(firms, V, K)
            Ibar_s = _adopter_means_cell(firms, V, K)
            S_s, d_s = poolK(pack, rho_s, mD_pen, mD_om, theta, gate, K0, Ibar_s)
            gap = max(np.max(np.abs(rho_s - rho)), np.max(np.abs(Ibar_s - Ibar)),
                      np.max(np.abs(S_s - S)))
            hold = hold + 1 if gap < 2e-3 else 0
            if hold >= 4:
                break
            rho = np.clip(rho + k_ev * (rho_s - rho), 0.0, 1.0)
            Ibar = Ibar + k_ev * (Ibar_s - Ibar)
            S = S + k_ev * (S_s - S)
            d = d + k_ev * (d_s - d)
        V_c = premiumsK(firms, pack, S, d, gamma, lam)
        rho_p = _target(firms, V_c, K)
        S, d = poolK(pack, rho_p, mD_pen, mD_om, theta, gate, K0,
                     _adopter_means_cell(firms, V_c, K))
        V = premiumsK(firms, pack, S, d, gamma, lam)
        return rho_p, S, d, V

    F = firms['F'] * F_scale
    n_steps = int(t_max / dt)
    for _ in range(n_steps):
        S, d = poolK(pack, rho, mD_pen, mD_om, theta, gate, K0)
        V = premiumsK(firms, pack, S, d, gamma, lam)
        rho_s = _target(firms, V, K)
        drift = k_ev * (rho_s - rho)
        rho = np.clip(rho + dt * drift, 0.0, 1.0)
        if np.max(np.abs(rho_s - rho)) < tol:
            break
    S, d = poolK(pack, rho, mD_pen, mD_om, theta, gate, K0)
    V = premiumsK(firms, pack, S, d, gamma, lam)
    return rho, S, d, V


def welfareK(firms, pack, V, S, lam=LAMBDA):
    """W = Σ_k n_k [λβ S_k + E_k(V_k − F)^+]；单位：百万元/企业/年。

    加总用**样本实现份额** nc（与 amodel.welfare 的 np.mean 同义），
    池权重用**标定份额** n（与 amodel.pool 同义）。两者不可混用。
    """
    cell, F = firms['cell'], firms['F']
    W = 0.0
    for k in range(pack['K']):
        m = cell == k
        if m.any():
            W += pack['nc'][k] * (lam * BETA * S[k]
                                  + np.mean(np.maximum(V[m] - F[m], 0.0)))
    return float(W)


def evaluateK(firms, pack, c1=0.0, c2=0.0, **kw):
    rho, S, d, V = solveK(firms, pack, c1=c1, c2=c2, **kw)
    W = welfareK(firms, pack, V, S, lam=kw.get('lam', LAMBDA))
    return {'W': W, 'rho': rho, 'S': S, 'd': d,
            'T100': float(np.dot(pack['n'], rho))}


# ----------------------------------------------------------------------
# 路径形状
# ----------------------------------------------------------------------
def prog2(p, two_stage):
    """把总进度 p∈[0,1] 映射成 (c1, c2)。两阶段各占一半时间。"""
    if two_stage:
        return min(1.0, 2 * p), max(0.0, 2 * p - 1)
    return p, p


def pathK(regions=('CN',), seeds=range(8), pgrid=np.linspace(0, 1, 51),
          mA=None, mB=None, two_stage=False, phi=1.5, **kw):
    """返回 (W[nseeds,np], T100[nseeds,np], rho[nseeds,np,K])。"""
    W, T, R = [], [], []
    for s in seeds:
        firms, pack = build2(amodel_seed(s), regions, phi=phi)
        w_, t_, r_ = [], [], []
        for p in pgrid:
            c1, c2 = prog2(p, two_stage)
            out = evaluateK(firms, pack, c1=c1, c2=c2, mA=mA, mB=mB, **kw)
            w_.append(out['W'])
            t_.append(out['T100'])
            r_.append(out['rho'])
        W.append(w_)
        T.append(t_)
        R.append(r_)
    return np.array(W), np.array(T), np.array(R)


def amodel_seed(s):
    from model.config import RANDOM_SEED
    return RANDOM_SEED + s
