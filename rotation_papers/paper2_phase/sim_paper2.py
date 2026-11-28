# -*- coding: utf-8 -*-
"""
第二篇论文仿真：旋转调制转动事件（起转、换向、变速）的舒拉激励与时序设计
运行：python3 sim_paper2.py   → results/*.csv, results/summary_paper2.json, figures/*.png
"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'common'))
from ins_err_model import *

HERE = os.path.dirname(os.path.abspath(__file__))
RES, FIG = os.path.join(HERE, 'results'), os.path.join(HERE, 'figures')

LAT, DT, T_END = 34.0, 0.25, 24 * 3600.0
W = 6.0 * D2R                       # 名义转速 6 (°)/s，转动周期 60 s
EPS_MAG, EPS_DIR = 0.01, 30.0       # 水平陀螺漂移 0.01 (°)/h，方向 30°
ACC_MAG, ACC_DIR = 50.0, -60.0      # 水平加速度计零偏 50 μg，方向 -60°

m = StaticINSError(LAT, DT)
N = int(round(T_END / DT))
tm = (np.arange(N) + 0.5) * DT       # 区间中点
tk = np.arange(N + 1) * DT
TURN = 2 * np.pi / W


def vec(mag, deg):
    return np.array([np.cos(deg * D2R), np.sin(deg * D2R), 0.0]) * mag


EPS_B = vec(EPS_MAG * DPH, EPS_DIR)
ACC_B = vec(ACC_MAG * UG, ACC_DIR)
ZERO = np.zeros(3)


def run(prof, eps=EPS_B, acc=ACC_B, emis=None):
    a = prof.angle(tm)
    rb = None
    if emis is not None:
        rb = np.zeros((N, 3)); rb[:, 2] = prof.rate(tm)
    u = nav_inputs(a, eps, acc, rate_b=rb, emis=emis)
    return m.propagate(u)


def metrics(x):
    return dict(pos_max=float(horiz_pos(x).max()),
                posE_max=float(np.abs(x[:, 5]).max()),
                posN_max=float(np.abs(x[:, 6]).max()),
                vel_max=float(horiz_vel(x).max()),
                tilt_max_arcsec=float(np.hypot(x[:, 0], x[:, 1]).max() / ASEC),
                azim_end_arcsec=float(x[-1, 2] / ASEC))


# ---------------- 转动剖面 ----------------
def uni_plain(a0=0.0):
    return RateProfile(fill_to([], T_END, [(TURN, W, W)]), a0)


def uni_dsh(a0=0.0, acc=None):
    """倍速半周启动：前 180° 以 2Ω 转动，再以 Ω 连续转动。acc 为有限角加速度 (rad/s^2)"""
    if acc is None:
        segs = [(np.pi / (2 * W), 2 * W, 2 * W)]
    else:
        t1 = 2 * W / acc                      # 0 -> 2Ω
        t3 = W / acc                          # 2Ω -> Ω
        ang13 = 0.5 * 2 * W * t1 + 0.5 * (2 * W + W) * t3
        t2 = (np.pi - ang13) / (2 * W)
        segs = [(t1, 0, 2 * W), (t2, 2 * W, 2 * W), (t3, 2 * W, W)]
    return RateProfile(fill_to(segs, T_END, [(TURN, W, W)]), a0)


def uni_plain_acc(a0=0.0, acc=None):
    t1 = W / acc
    return RateProfile(fill_to([(t1, 0, W)], T_END, [(TURN, W, W)]), a0)


def recip(span_deg=360.0, first_frac=1.0, a0=0.0, overshoot_deg=0.0, start_dsh=False):
    """往复转动：正转 span 后反转 span（各加 overshoot）；first_frac<1 表示首段只转 span*first_frac"""
    sp = (span_deg + overshoot_deg) * D2R
    Tsp = sp / W
    segs = []
    if start_dsh:
        segs.append((np.pi / (2 * W), 2 * W, 2 * W))
        segs.append(((sp - np.pi) / W, W, W))
    else:
        segs.append((Tsp * first_frac, W, W))
    return RateProfile(fill_to(segs, T_END, [(Tsp, -W, -W), (Tsp, W, W)]), a0)


def rate_switch(paired=False, a_sw=37.0):
    """变速事件：以 Ω 连续转动若干周后在转角 a_sw 处切换为 Ω/2；paired=True 时在
    其后 180° 处再插入一次补偿切换（先 Ω→Ω/2 于 a_sw，再半周后以 Ω/2→... 见论文 3.3 节）"""
    n0 = 30                                    # 先转 30 周（已居中启动）
    segs = [(np.pi / (2 * W), 2 * W, 2 * W)] + [(TURN, W, W)] * n0
    W2 = W / 2
    if not paired:
        segs += [(a_sw * D2R / W, W, W)]
        return RateProfile(fill_to(segs, T_END, [(2 * np.pi / W2, W2, W2)]), 0.0)
    # 成对切换：a_sw 处 Ω→Ω' ，转过 180° 后 Ω'→Ω/2，令两次冲量相消：
    # 冲量 ∝ e^{jα}(1/Ω_before - 1/Ω_after)；第二次在 α+π，需 (1/Ω-1/Ω') = -(1/Ω'-2/Ω) → Ω' = 2Ω/3 ... 求解
    # 1/Ω - 1/Ω' = 1/Ω' - 2/Ω  →  2/Ω' = 3/Ω  →  Ω' = 2Ω/3
    W1 = 2 * W / 3
    segs += [(a_sw * D2R / W, W, W), (np.pi / W1, W1, W1)]
    return RateProfile(fill_to(segs, T_END, [(2 * np.pi / W2, W2, W2)]), 0.0)


# ---------------- 理论冲量（快速调制近似） ----------------
def impulse_pred(eps_b, acc_b, J_unit):
    """J_unit: 无量纲复冲量 Σ e^{jα}(1/(jΩ-)-1/(jΩ+))·W  → 实际冲量 = |b|·|J_unit|/W
    返回 (陀螺引起的水平位置舒拉峰值≈2R|Jg|, 加计引起的≈|Ja|/ω_s)"""
    bg = np.hypot(*eps_b[:2]); ba = np.hypot(*acc_b[:2])
    Jg = bg * abs(J_unit) / W
    Ja = ba * abs(J_unit) / W
    return 2 * m.R * Jg, Ja / m.ws


def main():
    out = {'params': dict(lat=LAT, dt=DT, T_hours=T_END / 3600, rate_dps=6.0,
                          eps_dph=EPS_MAG, acc_ug=ACC_MAG, Ts_min=m.Ts / 60)}
    rows = []

    def case(name, prof, Jpred=None, **kw):
        xg = run(prof, eps=kw.get('eps', EPS_B), acc=ZERO, emis=kw.get('emis'))
        xa = run(prof, eps=ZERO, acc=kw.get('acc', ACC_B))
        mg, ma = metrics(xg), metrics(xa)
        r = dict(case=name, gyro_pos_max=mg['pos_max'], acc_pos_max=ma['pos_max'],
                 gyro_vel_max=mg['vel_max'], acc_vel_max=ma['vel_max'],
                 gyro_azim_end=mg['azim_end_arcsec'])
        if Jpred is not None:
            pg, pa = impulse_pred(EPS_B, ACC_B, Jpred)
            r.update(pred_gyro=pg, pred_acc=pa)
        rows.append(r)
        print(f"{name:40s} gyro {r['gyro_pos_max']:9.3f} m   acc {r['acc_pos_max']:9.3f} m",
              '' if Jpred is None else f"  pred {r['pred_gyro']:.3f} / {r['pred_acc']:.3f}")
        return xg, xa

    # 0) 不旋转基准
    xg0, xa0 = case('不旋转（基准）', RateProfile([(T_END + 10, 0, 0)]))
    # 1) 单向连续，直接起转，起转相位扫描
    sweep = []
    for a0 in np.arange(0, 360, 15):
        p = uni_plain(a0 * D2R)
        xg, xa = run(p, acc=ZERO), run(p, eps=ZERO)
        sweep.append([a0, np.abs(xg[:, 5]).max(), np.abs(xg[:, 6]).max(), horiz_pos(xg).max(),
                      np.abs(xa[:, 5]).max(), np.abs(xa[:, 6]).max(), horiz_pos(xa).max()])
    sweep = np.array(sweep)
    np.savetxt(os.path.join(RES, 'start_phase_sweep.csv'), sweep, delimiter=',', fmt='%.6f',
               header='a0_deg,gyro_E,gyro_N,gyro_H,acc_E,acc_N,acc_H', comments='')
    out['start_phase_sweep'] = dict(gyro_H_min=float(sweep[:, 3].min()), gyro_H_max=float(sweep[:, 3].max()),
                                    gyro_E_min=float(sweep[:, 1].min()), gyro_E_max=float(sweep[:, 1].max()),
                                    acc_H_min=float(sweep[:, 6].min()), acc_H_max=float(sweep[:, 6].max()),
                                    acc_E_min=float(sweep[:, 4].min()), acc_E_max=float(sweep[:, 4].max()))
    print('start-phase sweep', out['start_phase_sweep'])

    xg1, xa1 = case('单向连续-直接起转', uni_plain(0.0), Jpred=1.0)
    xg2, xa2 = case('单向连续-倍速半周起转（理想）', uni_dsh(0.0), Jpred=0.0)
    for acc_dps2 in [100.0, 20.0, 5.0]:
        case(f'单向连续-直接起转（角加速度{acc_dps2:g}°/s²）', uni_plain_acc(0.0, acc_dps2 * D2R))
        case(f'单向连续-倍速半周起转（角加速度{acc_dps2:g}°/s²）', uni_dsh(0.0, acc_dps2 * D2R))
    # 2) 往复
    xr1g, xr1a = case('往复±360°-直接起转（起点即换向点）', recip(360), Jpred=0.0)
    case('往复±360°-倍速半周起转', recip(360, start_dsh=True), Jpred=1.0)
    case('往复±360°-首段半周（180°）后换向', recip(360, first_frac=0.5))
    xr4g, xr4a = case('往复±180°', recip(180))
    for ov in [1.0, 5.0]:
        case(f'往复±360°-换向超调{ov:g}°', recip(360, overshoot_deg=ov))
    # 3) 变速
    xs1g, xs1a = case('变速Ω→Ω/2（单次切换）', rate_switch(False), Jpred=1.0)
    xs2g, xs2a = case('变速Ω→2Ω/3→Ω/2（成对切换）', rate_switch(True), Jpred=0.0)
    # 4) 与转角耦合的误差：陀螺安装误差 2″（x、y 陀螺敏感 z 轴角速度）与 z 陀螺标度因数 1 ppm
    emis = np.zeros((3, 3)); emis[0, 2] = 2 * ASEC; emis[1, 2] = 0.0; emis[2, 2] = 1e-6
    case('安装误差2″+标度1ppm：单向直接起转', uni_plain(0.0), eps=ZERO, emis=emis)
    case('安装误差2″+标度1ppm：单向倍速半周起转', uni_dsh(0.0), eps=ZERO, emis=emis)
    case('安装误差2″+标度1ppm：往复±360°', recip(360), eps=ZERO, emis=emis)

    import csv
    with open(os.path.join(RES, 'cases_paper2.csv'), 'w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=sorted({k for r in rows for k in r}, key=lambda s: (s != 'case', s)))
        w.writeheader(); w.writerows(rows)
    out['cases'] = rows
    with open(os.path.join(RES, 'summary_paper2.json'), 'w', encoding='utf-8') as f:
        json.dump(out, f, ensure_ascii=False, indent=1)

    np.savez_compressed(os.path.join(RES, 'timeseries_paper2.npz'), t=tk[::40],
                        g_plain=xg1[::40], a_plain=xa1[::40], g_dsh=xg2[::40], a_dsh=xa2[::40],
                        g_r360=xr1g[::40], a_r360=xr1a[::40], g_r180=xr4g[::40], a_r180=xr4a[::40],
                        g_sw1=xs1g[::40], g_sw2=xs2g[::40], a_sw1=xs1a[::40], a_sw2=xs2a[::40])


if __name__ == '__main__':
    main()
