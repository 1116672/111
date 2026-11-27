# -*- coding: utf-8 -*-
"""
公共部分：真实轨迹、IMU 误差注入、观测噪声生成、运行滤波、误差统计
"""
import json
import os
import time

import numpy as np

import config as C
from ins_core import (DEG, ARCSEC, DPH, DPSH, UG, a2qua, earth, run_ins_kf,
                      HAVE_NUMBA)


# ------------------------------------------------------------------
# 真实轨迹：等高、匀速向东（航向 90°，俯仰、横滚为 0）
# ------------------------------------------------------------------
class EastTrajectory:
    def __init__(self, lat0_deg, lon0_deg, h0, ve):
        self.L = lat0_deg * DEG
        self.lon0 = lon0_deg * DEG
        self.h = h0
        self.ve = ve
        self.vn = np.array([ve, 0.0, 0.0])
        RMh, RNh, wnie, wnen, g = earth(self.L, self.h, self.vn)
        self.RMh, self.RNh, self.g = RMh, RNh, g
        self.att = np.array([0.0, 0.0, 90.0 * DEG])       # pitch, roll, heading
        # Cnb（航向正东，载体前向 y 指向东）
        self.Cbn = np.array([[0.0, 1.0, 0.0], [-1.0, 0.0, 0.0], [0.0, 0.0, 1.0]])
        wnin = wnie + wnen
        fn = np.cross(wnie + wnin, self.vn) - np.array([0.0, 0.0, -g])
        self.wb = self.Cbn.T @ wnin          # 真实角速度（载体系）[rad/s]
        self.fb = self.Cbn.T @ fn            # 真实比力（载体系）[m/s^2]

    def pos(self, t):
        t = np.asarray(t, dtype=float)
        lon = self.lon0 + self.ve * t / (self.RNh * np.cos(self.L))
        return np.stack([np.full_like(t, self.L), lon, np.full_like(t, self.h)], -1)

    def distance(self, t):
        """真实里程 re(t) = Ve * t"""
        return self.ve * np.asarray(t, dtype=float)


# ------------------------------------------------------------------
# IMU 误差参数
# ------------------------------------------------------------------
def imu_error_params(rng):
    e = C.IMU_ERR
    if e['mode'] == '3sigma':
        k = lambda v: np.asarray(v, dtype=float)
    elif e['mode'] == 'random':
        k = lambda v: rng.normal(0.0, np.abs(np.asarray(v, dtype=float)) / 3.0)
    else:
        raise ValueError("IMU_ERR['mode'] 只能是 '3sigma' 或 'random'")
    gi, ai = e['gyro_install_arcsec'], e['acc_install_arcsec']
    gE = k([gi['xy'], gi['xz'], gi['yx'], gi['yz'], gi['zx'], gi['zy']]) * ARCSEC
    aE = k([ai['xy'], ai['xz'], ai['yz']]) * ARCSEC
    Eg = np.array([[0, gE[0], gE[1]], [gE[2], 0, gE[3]], [gE[4], gE[5], 0]])
    Ea = np.array([[0, aE[0], aE[1]], [0, 0, aE[2]], [0, 0, 0]])
    p = dict(
        eps=k(e['gyro_bias_dph']) * DPH,
        Kg=np.diag(k(e['gyro_scale_ppm']) * 1e-6) + Eg,
        arw=np.abs(np.asarray(e['gyro_arw_dpsh'], float)) * DPSH
            / (1.0 if e['mode'] == '3sigma' else 3.0),
        acc_bias=k(e['acc_bias_ug']) * UG,
        Ka=np.diag(k(e['acc_scale_ppm']) * 1e-6) + Ea,
        vrw=np.abs(np.asarray(e['acc_vrw_ug_rtHz'], float)) * UG
            / (1.0 if e['mode'] == '3sigma' else 3.0),
    )
    return p


def make_imu(traj, N, dt, imu, rng):
    """生成带误差的角增量、速度增量 (N,3)"""
    w = (np.eye(3) + imu['Kg']) @ traj.wb + imu['eps']
    f = (np.eye(3) + imu['Ka']) @ traj.fb + imu['acc_bias']
    wm = np.empty((N, 3))
    vm = np.empty((N, 3))
    wm[:] = w * dt
    vm[:] = f * dt
    if np.any(imu['arw'] > 0):
        wm += rng.standard_normal((N, 3)) * (imu['arw'] * np.sqrt(dt))
    if np.any(imu['vrw'] > 0):
        vm += rng.standard_normal((N, 3)) * (imu['vrw'] * np.sqrt(dt))
    # 等效零偏（含安装 / 标度误差在当前运动下的投影），供画图对比
    eq = dict(gyro=w - traj.wb, acc=f - traj.fb)
    return wm, vm, eq


def colored_noise(rng, n, sigma, tau, dt, dim=3):
    """tau=0：白噪声；tau>0：一阶高斯-马尔可夫过程（稳态标准差 = sigma）"""
    w = rng.standard_normal((n, dim)) * sigma
    if tau <= 0:
        return w
    from scipy.signal import lfilter
    a = np.exp(-dt / tau)
    b = np.sqrt(1.0 - a * a)
    x = lfilter([b], [1.0, -a], w, axis=0)
    x[0] = w[0]
    return x


# ------------------------------------------------------------------
# 运行一次组合导航
# ------------------------------------------------------------------
def run_case(name, traj, meas_fn, obs_frame, r_std, mask, outdir, title):
    """
    meas_fn(t_obs, rng, Cnb_true) -> (n_obs,3) 观测速度（nav 或 body 系）
    r_std : 观测噪声标准差 (3,)，用于 R 阵
    """
    os.makedirs(outdir, exist_ok=True)
    S = C.SIM
    dt = S['dt_imu']
    N = int(round(S['days'] * 86400.0 / dt))
    n_kf = int(round(S['kf_period'] / dt))
    n_save = int(round(S['save_period'] / dt))
    rng = np.random.default_rng(S['seed'])

    imu = imu_error_params(rng)
    wm, vm, eq = make_imu(traj, N, dt, imu, rng)

    n_obs = N // n_kf
    t_obs = (np.arange(n_obs) + 1) * n_kf * dt
    meas = np.ascontiguousarray(meas_fn(t_obs, rng, traj.Cbn.T))

    # 初始导航状态 = 真值 + 初始对准误差
    ie = C.INIT_ERR
    pitch = traj.att[0] + ie['pitch_arcsec'] * ARCSEC
    roll = traj.att[1] + ie['roll_arcsec'] * ARCSEC
    head = traj.att[2] + ie['heading_arcsec'] * ARCSEC
    q0 = a2qua(pitch, roll, -head)
    vn0 = traj.vn + np.asarray(ie['vel_mps'], float)
    dp = np.asarray(ie['pos_m'], float)
    pos0 = traj.pos(0.0) + np.array([dp[1] / traj.RMh,
                                     dp[0] / (traj.RNh * np.cos(traj.L)), dp[2]])

    k = C.KF
    P0 = np.r_[np.asarray(k['p0_att_arcsec']) * ARCSEC,
               np.asarray(k['p0_vel_mps']),
               np.asarray(k['p0_pos_m'])[[1, 0, 2]] / np.array(
                   [traj.RMh, traj.RNh * np.cos(traj.L), 1.0]),
               np.asarray(k['p0_acc_bias_ug']) * UG,
               np.asarray(k['p0_gyro_bias_dph']) * DPH] ** 2
    qg = max(k['q_gyro_arw_dpsh'] * DPSH, np.max(imu['arw'])) ** 2
    qa = max(k['q_acc_vrw_ug_rtHz'] * UG, np.max(imu['vrw'])) ** 2
    qpsd = np.r_[[qg] * 3, [qa] * 3,
                 [(k['q_acc_bias_rw_ug_rth'] * UG / 60.0) ** 2] * 3,
                 [(k['q_gyro_bias_rw_dph_rth'] * DPH / 60.0) ** 2] * 3]
    r_obs = np.asarray(r_std, float) ** 2

    t0 = time.time()
    att, vnav, pos, bias, std = run_ins_kf(
        wm, vm, dt, n_kf, n_save, q0, vn0, pos0, meas,
        np.asarray(mask, np.int64), int(obs_frame), r_obs, P0, qpsd, True)
    cpu = time.time() - t0
    del wm, vm

    t = (np.arange(att.shape[0]) + 1) * n_save * dt
    ptrue = traj.pos(t)
    err = dict(
        att=(att - traj.att) / ARCSEC,                          # 角秒
        vel=vnav - traj.vn,                                       # m/s
        pos=np.stack([(pos[:, 1] - ptrue[:, 1]) * traj.RNh * np.cos(traj.L),
                      (pos[:, 0] - ptrue[:, 0]) * traj.RMh,
                      pos[:, 2] - ptrue[:, 2]], -1),              # 东/北/天 [m]
    )
    err['att'][:, 2] = (err['att'][:, 2] + 648000) % 1296000 - 648000
    hor = np.hypot(err['pos'][:, 0], err['pos'][:, 1])

    from ins_core import RE  # noqa
    res = dict(name=name, title=title, t=t, att=att, vn=vnav, pos=pos, ptrue=ptrue,
               bias=bias, std=std, err=err, hor=hor, eq=eq, imu=imu,
               traj=traj, cpu=cpu)
    summary = summarize(res)
    with open(os.path.join(outdir, 'summary.json'), 'w', encoding='utf-8') as fp:
        json.dump(summary, fp, ensure_ascii=False, indent=2)
    np.savez_compressed(os.path.join(outdir, 'results.npz'),
                        t=t, att=att, vn=vnav, pos=pos, pos_true=ptrue,
                        att_err_arcsec=err['att'], vel_err=err['vel'],
                        pos_err_enu=err['pos'], hor_err=hor, bias_est=bias, P_std=std)
    # 每小时一行的 CSV，便于 Excel 查看
    step = max(1, int(3600 / C.SIM['save_period']))
    sel = slice(step - 1, None, step)
    hdr = ('t_day,pitch_deg,roll_deg,heading_deg,vE,vN,vU,lat_deg,lon_deg,h_m,'
           'dpitch_as,droll_as,dheading_as,dvE,dvN,dvU,dE_m,dN_m,dU_m,dHor_m')
    data = np.column_stack([t[sel] / 86400, att[sel] / DEG, vnav[sel],
                            pos[sel, 0] / DEG, pos[sel, 1] / DEG, pos[sel, 2],
                            err['att'][sel], err['vel'][sel], err['pos'][sel], hor[sel]])
    np.savetxt(os.path.join(outdir, 'results_hourly.csv'), data, delimiter=',',
               header=hdr, comments='', fmt='%.9g')
    print(f"[{name}] 完成：解算 {cpu:.1f} s，最大水平位置误差 {summary['max_hor_err_m']:.1f} m "
          f"({summary['max_hor_err_nmi']:.3f} n mile) -> "
          f"{'未超过' if summary['within_1nmi'] else '超过'} 1 海里")
    return res, summary


def summarize(r):
    e = r['err']
    hor = r['hor']
    i = int(np.argmax(hor))
    over = np.where(hor > C.NMI)[0]
    s = dict(
        name=r['name'], title=r['title'], days=C.SIM['days'],
        numba=HAVE_NUMBA, cpu_s=round(r['cpu'], 2),
        max_hor_err_m=float(hor[i]), max_hor_err_nmi=float(hor[i] / C.NMI),
        max_hor_err_day=float(r['t'][i] / 86400),
        final_hor_err_m=float(hor[-1]),
        within_1nmi=bool(hor.max() <= C.NMI),
        first_exceed_day=(float(r['t'][over[0]] / 86400) if over.size else None),
        final_pos_err_ENU_m=[float(x) for x in e['pos'][-1]],
        max_abs_pos_err_ENU_m=[float(x) for x in np.abs(e['pos']).max(0)],
        final_att_err_arcsec=[float(x) for x in e['att'][-1]],
        rms_att_err_arcsec=[float(x) for x in np.sqrt((e['att'] ** 2).mean(0))],
        final_vel_err_mps=[float(x) for x in e['vel'][-1]],
        rms_vel_err_mps=[float(x) for x in np.sqrt((e['vel'] ** 2).mean(0))],
        distance_km=float(r['traj'].ve * r['t'][-1] / 1000),
        final_acc_bias_est_ug=[float(x) for x in r['bias'][-1, 0:3] / UG],
        final_gyro_bias_est_dph=[float(x) for x in r['bias'][-1, 3:6] / DPH],
        equiv_acc_bias_ug=[float(x) for x in r['eq']['acc'] / UG],
        equiv_gyro_bias_dph=[float(x) for x in r['eq']['gyro'] / DPH],
    )
    return s
