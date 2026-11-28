# -*- coding: utf-8 -*-
"""
第三篇论文仿真：
  A 部分（方向三）单轴多位置转停序列的矩条件设计（零阶矩=残余等效零偏，循环平均积分=舒拉冲量）
  B 部分（方向四）双轴系统天向陀螺慢翻转间隔与舒拉周期的同步
运行：python3 sim_paper3.py [A|B|all]
"""
import os, sys, json, csv, itertools
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'common'))
from ins_err_model import *

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, 'results'), os.path.join(HERE, 'figures')
LAT = 34.0
W = 6.0 * D2R
EPS_B = np.array([np.cos(30 * D2R), np.sin(30 * D2R), 0.0]) * 0.01 * DPH
ACC_B = np.array([np.cos(-60 * D2R), np.sin(-60 * D2R), 0.0]) * 50 * UG
ZERO = np.zeros(3)


# =====================================================================
# A 部分：转停序列
# =====================================================================
def seq_segments(pos_deg, dwell, close_to=None):
    """pos_deg：一个循环内依次驻留的绝对角位置（°，按绝对角直线转动，不过滑环时角度范围<360°）
    dwell：各位置驻留时间（s）。close_to：循环末转到的绝对角（默认回到 pos_deg[0]；
    单向转位时取 pos_deg[0]+360）。返回一个循环的段表 [(dur, r, r)]"""
    segs = []
    n = len(pos_deg)
    nxt = list(pos_deg[1:]) + [pos_deg[0] if close_to is None else close_to]
    for k in range(n):
        segs.append((dwell[k], 0.0, 0.0))
        d = (nxt[k] - pos_deg[k]) * D2R
        if abs(d) > 1e-12:
            r = np.sign(d) * W
            segs.append((abs(d) / W, r, r))
    return segs


def _seg_int(a, r, d, t0, w=0.0):
    """段内 ∫e^{j(α-wt)}dt 与 ∫t e^{j(α-wt)}dt 的解析值；α=a+r(t-t0)"""
    a2 = a - w * t0
    k = r - w
    if abs(k) < 1e-15:
        e = np.exp(1j * a2)
        return d * e, e * (t0 * d + d * d / 2)
    e0, e1 = np.exp(1j * a2), np.exp(1j * (a2 + k * d))
    m0 = (e1 - e0) / (1j * k)
    s1 = e0 * (d * np.exp(1j * k * d) / (1j * k) - (np.exp(1j * k * d) - 1) / (1j * k) ** 2)
    return m0, t0 * m0 + s1


def cycle_moments(segs, a0, ws=None, h=None):
    """一个循环的：零阶矩 M0=∫e^{jα}dt，循环平均积分 <I>=M0-M1/T（舒拉冲量），
    以及舒拉频率处的精确谱分量 U(ω_s)。单位 s（乘以零偏矢量模值即为实际量）。h 给定时另返回 I(t)"""
    t0, a, M0, M1, U = 0.0, a0, 0j, 0j, 0j
    for d, r, _ in segs:
        m0, m1 = _seg_int(a, r, d, t0)
        M0 += m0; M1 += m1
        if ws:
            U += _seg_int(a, r, d, t0, ws)[0]
        t0 += d; a += r * d
    T = t0
    out = dict(T=T, M0=M0, M1=M1, Imean=M0 - M1 / T, U=U)
    if h:
        p = RateProfile(segs, a0)
        t = np.arange(0, p.T, h) + h / 2
        out['t'] = t
        out['I'] = np.cumsum(np.exp(1j * p.angle(t))) * h
    return out


def design_dwell(pos, d_nom, w_I=1.0, bounds=(20.0, 400.0)):
    """按矩条件求驻留时间：min |M0|^2 + w_I|<I>|^2 + 正则（偏离名义值），总时长不变"""
    n = len(pos)
    T0 = n * d_nom

    def res(d):
        cm = cycle_moments(seq_segments(pos, d), pos[0] * D2R)
        reg = 1e-3 * (d - d_nom)
        return np.concatenate([[cm['M0'].real, cm['M0'].imag,
                                np.sqrt(w_I) * cm['Imean'].real, np.sqrt(w_I) * cm['Imean'].imag,
                                (d.sum() - T0)], reg])

    sol = least_squares(res, np.full(n, d_nom), bounds=bounds, xtol=1e-12, ftol=1e-12)
    return sol.x


def part_A():
    m = StaticINSError(LAT, 0.25)
    T_END = 24 * 3600.0
    N = int(T_END / m.dt)
    tm = (np.arange(N) + 0.5) * m.dt
    Dn = 120.0
    P4 = [-135, 45, 135, -45]                      # 经典四位置正反转停次序
    P4u = [45, 135, 225, 315]                      # 单向四位置（需滑环）
    P8 = [-135, 45, 135, -45, -135, -45, 135, 45]  # 经典次序 + 其时间反演

    schemes = []
    schemes.append(('S1 单向四位置（需滑环），等驻留', P4u, [Dn] * 4, 405))
    schemes.append(('S2 经典四位置正反转停，等驻留', P4, [Dn] * 4, None))
    d4 = design_dwell(P4, Dn, w_I=0.0)
    schemes.append(('S3 四位置，驻留补偿（M0=0）', P4, list(d4), None))
    schemes.append(('S4 八位置时间反演次序，等驻留', P8, [Dn] * 8, None))
    d8 = design_dwell(P8, Dn, w_I=1.0)
    schemes.append(('S5 八位置，矩条件设计（M0=0，<I>=0）', P8, list(d8), None))

    # 搜索：8 步、每个位置访问两次、不过滑环的全部次序，等驻留与矩条件设计后的指标
    rows, search = [], []
    pos_set = [-135, -45, 45, 135]
    seen = set()
    for perm in set(itertools.permutations([0, 0, 1, 1, 2, 2, 3, 3])):
        if perm[0] != 0 or any(perm[i] == perm[(i + 1) % 8] for i in range(8)):
            continue
        pos = [pos_set[i] for i in perm]
        cm = cycle_moments(seq_segments(pos, [Dn] * 8), pos[0] * D2R)
        rot = sum(abs(pos[(i + 1) % 8] - pos[i]) for i in range(8))
        search.append((perm, abs(cm['M0']) / cm['T'], abs(cm['Imean']), rot))
    search.sort(key=lambda r: (round(r[1], 6), r[2]))
    with open(os.path.join(RES, 'search_8step_equal_dwell.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.writer(f); w.writerow(['sequence_deg', 'residual_bias_ratio', 'schuler_impulse_s', 'rotation_deg_per_cycle'])
        for perm, r0, s1, rot in search:
            w.writerow([' '.join(str(pos_set[i]) for i in perm), f'{r0:.5f}', f'{s1:.3f}', rot])
    print('8-step sequences searched:', len(search), ' min residual ratio (equal dwell):', search[0][1])

    out = []
    for name, pos, dw, close in schemes:
        segs = seq_segments(pos, dw, close)
        cm = cycle_moments(segs, pos[0] * D2R, ws=m.ws, h=0.05)
        prof = RateProfile(fill_to([], T_END, segs), pos[0] * D2R)
        a = prof.angle(tm)
        xg = m.propagate(nav_inputs(a, EPS_B, ZERO))
        xa = m.propagate(nav_inputs(a, ZERO, ACC_B))
        r = dict(scheme=name, positions=' '.join(map(str, pos)),
                 dwell=' '.join(f'{d:.1f}' for d in dw), T_cycle=cm['T'],
                 resid_ratio=abs(cm['M0']) / cm['T'], impulse_s=abs(cm['Imean']),
                 U_ws=abs(cm['U']),
                 gyro_pos_max=float(horiz_pos(xg).max()), acc_pos_max=float(horiz_pos(xa).max()),
                 gyro_pos_24h=float(horiz_pos(xg)[-1]))
        # 理论预测：等效残余零偏 + 舒拉冲量
        bg, ba = np.hypot(*EPS_B[:2]), np.hypot(*ACC_B[:2])
        r['pred_acc_resid'] = 2 * ba * r['resid_ratio'] / m.ws ** 2    # 常值加计零偏的舒拉峰值 2∇/ω²
        r['pred_gyro_imp'] = 2 * m.R * bg * r['impulse_s']
        r['pred_acc_imp'] = ba * r['impulse_s'] / m.ws
        out.append(r)
        print(f"{name:36s} T={cm['T']:.0f}s resid={r['resid_ratio']*100:7.3f}% imp={r['impulse_s']:8.3f}s "
              f"gyro={r['gyro_pos_max']:9.2f} acc={r['acc_pos_max']:7.2f}  dwell={r['dwell']}")
        if True:
            np.save(os.path.join(RES, f"tsA_{name[:2]}.npy"), np.c_[np.arange(N + 1)[::40] * m.dt,
                                                                    horiz_pos(xg)[::40], horiz_pos(xa)[::40]])
            np.save(os.path.join(RES, f"hodoA_{name[:2]}.npy"), np.c_[cm['t'], cm['I'].real, cm['I'].imag])
    with open(os.path.join(RES, 'partA_schemes.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
    return out


# =====================================================================
# B 部分：天向陀螺慢翻转（内框绕体系 x 轴 ±180° 翻转），外框连续单向旋转 6 (°)/s
# =====================================================================
EPS_Z = 0.01 * DPH
FLIP_T = 30.0                       # 翻转 180° 用时（6 (°)/s）


def flip_profile(Tf, T_END, t_first, offsets=(0.0,), dirs=(1, -1)):
    """内框翻转剖面：第 k 次翻转（k=0,1,...）开始于 t_first + k*Tf + offsets[k % len(offsets)]，
    翻转方向按 dirs 循环（(1,-1) 为往复翻转，(1,1,-1,-1) 为"正正反反"，内框转角范围 360°）"""
    rf = np.pi / FLIP_T
    starts = []
    k = 0
    while True:
        ts = t_first + k * Tf + offsets[k % len(offsets)]
        if ts > T_END + 10:
            break
        starts.append(ts); k += 1
    segs, tcur = [], 0.0
    for k, ts in enumerate(starts):
        sgn = dirs[k % len(dirs)]
        segs.append((max(ts - tcur, 0.0), 0, 0))
        segs.append((FLIP_T, sgn * rf, sgn * rf))
        tcur = ts + FLIP_T
    segs.append((T_END + 100, 0, 0))
    return RateProfile(segs, 0.0)


T_DSH = np.pi / (2 * W)              # 外框倍速半周起转用时 15 s
T_OUT = 2 * np.pi / W                # 外框转动周期 60 s


def outer_profile(T_END):
    # 倍速半周起转（见第二篇）后单向连续旋转
    return RateProfile(fill_to([(T_DSH, 2 * W, 2 * W)], T_END, [(T_OUT, W, W)]), 0.0)


def flip_times(Tf, mode):
    """返回 (翻转间隔, 首次翻转开始时刻, 时刻偏移模式, 方向模式)
    mode: 'full'  往复翻转，首段驻留 Tf
          'half'  往复翻转，首段驻留 Tf/2（航向误差三角波零均值）
          'same'  往复翻转，半驻留起始，间隔取外框周期整数倍，每次翻转从同一外框转角开始
          'ppmm'  "正正反反"翻转，半驻留起始，间隔取外框周期整数倍，每次翻转从同一外框转角开始
                  （本文设计：ε_y 天向投影、ε_y 切换冲量与 ε_z 过渡冲量同时成对相消）"""
    if mode == 'full':
        return Tf, Tf - FLIP_T, (0.0,), (1, -1)
    if mode == 'half':
        return Tf, Tf / 2 - FLIP_T / 2, (0.0,), (1, -1)
    Tf2 = max(1, round(Tf / T_OUT)) * T_OUT
    t1 = T_DSH + max(0, round((Tf2 / 2 - FLIP_T / 2 - T_DSH) / T_OUT)) * T_OUT
    if mode == 'same':
        return Tf2, t1, (0.0,), (1, -1)
    return Tf2, t1, (0.0,), (1, 1, -1, -1)


def flip_beta(Tf, mode, T_END, t):
    Tf2, t1, offs, dirs = flip_times(Tf, mode)
    return flip_profile(Tf2, T_END, t1, offs, dirs).angle(t)


def run_B(m, tm, alpha, Tf, mode, eps_b, acc_b, T_END):
    beta = np.zeros_like(tm) if Tf is None else flip_beta(Tf, mode, T_END, tm)
    return m.propagate(nav_inputs(alpha, eps_b, acc_b, beta=beta))


def flip_cycle_residuals(Tf, mode, h=0.01):
    """一个翻转大循环（4 次翻转）内，各体系陀螺漂移在导航系水平/天向的平均投影（相对零偏模值），
    以及水平舒拉冲量 <I>（s）。用于解释与设计"""
    Tf2, t1, offs, dirs = flip_times(Tf, mode)
    T = t1 + 4 * Tf2 + 10
    t = np.arange(0, T, h) + h / 2
    a = outer_profile(T).angle(t)
    b = flip_profile(Tf2, T, t1, offs, dirs).angle(t)
    sel = (t >= t1) & (t < t1 + 4 * Tf2)
    out = {}
    for name, eb in [('x', [1, 0, 0]), ('y', [0, 1, 0]), ('z', [0, 0, 1])]:
        u = nav_inputs(a[sel], np.array(eb, float), ZERO, beta=b[sel])
        zc = u[:, 0] + 1j * u[:, 1]
        I = np.cumsum(zc) * h
        out[name] = dict(h_mean=abs(zc.mean()), v_mean=abs(u[:, 2].mean()) if name != 'z' else abs(u[:, 2].mean()),
                         impulse=abs(I.mean() - 0))
    return out


def theory_triangle(m, Tf, epsz, nmax=399):
    """简化北向通道：δv_N'' + ω_s² δv_N = -g Ω_N ψ(t)，ψ 为零均值三角波（幅值 epsz·Tf/2，周期 2Tf）。
    返回稳态受迫位置误差峰值（谐波叠加），不含傅科分裂与起始瞬态"""
    WN = WIE * np.cos(m.L)
    A = epsz * Tf / 2
    wf = np.pi / Tf
    th = np.linspace(0, 2 * np.pi, 4001)
    r = np.zeros_like(th)
    for n in range(1, nmax + 1, 2):
        psi_n = 8 * A / (np.pi ** 2 * n ** 2)
        den = m.ws ** 2 - (n * wf) ** 2
        if abs(den) < 1e-3 * m.ws ** 2:
            return np.nan
        dv = -m.g * WN * psi_n / den
        r += dv / (n * wf) * np.sin(n * th)
    return np.abs(r).max()


def theory_full(m, Tf, eps=EPS_Z, nmax=301):
    """全 7 维静基座误差模型对零均值方波天向漂移（幅值 eps，半周期 Tf）的稳态周期响应峰值（谐波叠加）"""
    wf = np.pi / Tf
    th = np.linspace(0, 2 * np.pi, 2001)
    xs = np.zeros((7, th.size))
    for n in range(1, nmax + 1, 2):
        X = np.linalg.solve(1j * n * wf * np.eye(7) - m.F, m.B[:, 2]) * (4 * eps / (np.pi * n))
        xs += np.real(np.outer(X, np.exp(1j * n * th)))
    return np.hypot(xs[5], xs[6]).max()


def part_B():
    m = StaticINSError(LAT, 0.5)
    T_END = 72 * 3600.0
    N = int(T_END / m.dt)
    tm = (np.arange(N) + 0.5) * m.dt
    alpha = outer_profile(T_END).angle(tm)
    eps_b = EPS_B + np.array([0, 0, EPS_Z])
    epsz_b = np.array([0, 0, EPS_Z])
    Ts = m.Ts
    x0 = run_B(m, tm, alpha, None, 'half', eps_b, ACC_B, T_END)
    base = dict(pos_max=float(horiz_pos(x0).max()), az_max=float(np.abs(x0[:, 2]).max() / ASEC))
    print('no flip:', base)
    ratios = np.round(np.r_[np.arange(0.025, 0.30, 0.025), np.arange(0.30, 4.0001, 0.05)], 4)
    tab = []
    for r in ratios:
        Tf = r * Ts
        row = [r]
        for mode in ('full', 'half', 'same', 'ppmm'):
            x = run_B(m, tm, alpha, Tf, mode, eps_b, ACC_B, T_END)
            row += [horiz_pos(x).max(), np.abs(x[:, 2]).max() / ASEC]
        xz = run_B(m, tm, alpha, Tf, 'ppmm', epsz_b, ZERO, T_END)
        xh = run_B(m, tm, alpha, Tf, 'half', EPS_B, ACC_B, T_END)
        xh4 = run_B(m, tm, alpha, Tf, 'ppmm', EPS_B, ACC_B, T_END)
        row += [horiz_pos(xz).max(), horiz_pos(xh).max(), horiz_pos(xh4).max(), theory_triangle(m, Tf, EPS_Z)]
        tab.append(row)
        print(f'Tf/Ts={r:5.3f} full {row[1]:7.1f} half {row[3]:7.1f} same {row[5]:7.1f} ppmm {row[7]:7.1f} | '
              f'epsz(ppmm) {row[9]:7.1f} horiz(half) {row[10]:7.1f} horiz(ppmm) {row[11]:6.1f} theory {row[12]:7.1f}')
    tab = np.array(tab)
    np.savetxt(os.path.join(RES, 'partB_flip_sweep.csv'), tab, delimiter=',', fmt='%.5f',
               header='Tf_over_Ts,pos_full,az_full,pos_half,az_half,pos_same,az_same,pos_ppmm,az_ppmm,'
                      'pos_epsz_only_ppmm,pos_horiz_only_half,pos_horiz_only_ppmm,theory_epsz_forced', comments='')
    ts = {}
    for key, r, mode in [('ppmm_010', 0.10, 'ppmm'), ('half_010', 0.10, 'half'), ('full_010', 0.10, 'full'),
                         ('same_010', 0.10, 'same'), ('ppmm_100', 1.0, 'ppmm'), ('ppmm_150', 1.5, 'ppmm')]:
        x = run_B(m, tm, alpha, r * Ts, mode, eps_b, ACC_B, T_END)
        ts[key] = np.c_[np.arange(N + 1)[::60] * m.dt, x[::60]]
    ts['noflip'] = np.c_[np.arange(N + 1)[::60] * m.dt, x0[::60]]
    np.savez_compressed(os.path.join(RES, 'partB_timeseries.npz'), **ts)
    resid = {mode: flip_cycle_residuals(0.1 * Ts, mode) for mode in ('half', 'same', 'ppmm')}
    print(json.dumps(resid, indent=1))
    return dict(no_flip=base, Ts_min=Ts / 60, cycle_residuals_Tf_0p1Ts=resid)


if __name__ == '__main__':
    which = sys.argv[1] if len(sys.argv) > 1 else 'all'
    summ = {}
    if which in ('A', 'all'):
        summ['A'] = part_A()
    if which in ('B', 'all'):
        summ['B'] = part_B()
    with open(os.path.join(RES, f'summary_paper3_{which}.json'), 'w', encoding='utf-8') as f:
        json.dump(summ, f, ensure_ascii=False, indent=1, default=float)
