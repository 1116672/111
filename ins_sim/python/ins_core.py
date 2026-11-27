# -*- coding: utf-8 -*-
"""
捷联惯导解算 + 15 维卡尔曼滤波（速度观测）核心模块

状态量 X (15 维)：
    0-2   φE, φN, φU      姿态误差（失准角）           [rad]
    3-5   δvE, δvN, δvU   速度误差                     [m/s]
    6-8   δL, δλ, δh      位置误差（纬度/经度/高度）   [rad, rad, m]
    9-11  ∇x, ∇y, ∇z      加速度计零偏（载体系）       [m/s^2]
    12-14 εx, εy, εz      陀螺零偏（载体系）           [rad/s]

导航系 ENU，载体系 右-前-上。误差定义：
    C̃bn = (I - [φ×]) Cbn,  δv = ṽ - v,  δp = p̃ - p
观测：
    obs_frame = 0 (nav)  : z = ṽn_ins - ṽn_ref,        H = [0  I  0 0 0]
    obs_frame = 1 (body) : z = C̃nb ṽn_ins - ṽb_ref,     H = [-Cnb[vn×]  Cnb  0 0 0]
采用闭环（全反馈）校正。
"""
import numpy as np

try:
    from numba import njit
    HAVE_NUMBA = True
except ImportError:          # 没装 numba 也能跑，只是慢很多
    HAVE_NUMBA = False

    def njit(*args, **kwargs):
        if len(args) == 1 and callable(args[0]):
            return args[0]
        return lambda f: f

# ---------------- 地球参数 (WGS-84) ----------------
RE = 6378137.0
F_E = 1.0 / 298.257223563
E2 = F_E * (2.0 - F_E)
WIE = 7.2921151467e-5
G0 = 9.7803267714

DEG = np.pi / 180.0
ARCSEC = DEG / 3600.0
DPH = DEG / 3600.0                 # °/h -> rad/s
DPSH = DEG / 60.0                  # °/√h -> rad/√s
UG = 9.7803267714e-6               # ug -> m/s^2


@njit(cache=True)
def earth(L, h, vn):
    """返回 RMh, RNh, wnie, wnen, g"""
    sl = np.sin(L)
    cl = np.cos(L)
    sq = 1.0 - E2 * sl * sl
    RN = RE / np.sqrt(sq)
    RM = RN * (1.0 - E2) / sq
    RMh = RM + h
    RNh = RN + h
    wnie = np.array([0.0, WIE * cl, WIE * sl])
    wnen = np.array([-vn[1] / RMh, vn[0] / RNh, vn[0] * sl / cl / RNh])
    s2 = sl * sl
    g = G0 * (1.0 + 5.27094e-3 * s2 + 2.32718e-5 * s2 * s2) - 3.086e-6 * h
    return RMh, RNh, wnie, wnen, g


@njit(cache=True)
def cross(a, b):
    return np.array([a[1] * b[2] - a[2] * b[1],
                     a[2] * b[0] - a[0] * b[2],
                     a[0] * b[1] - a[1] * b[0]])


@njit(cache=True)
def askew(v):
    m = np.zeros((3, 3))
    m[0, 1] = -v[2]; m[0, 2] = v[1]
    m[1, 0] = v[2];  m[1, 2] = -v[0]
    m[2, 0] = -v[1]; m[2, 1] = v[0]
    return m


@njit(cache=True)
def qmul(p, q):
    return np.array([
        p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
        p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
        p[0] * q[2] + p[2] * q[0] + p[3] * q[1] - p[1] * q[3],
        p[0] * q[3] + p[3] * q[0] + p[1] * q[2] - p[2] * q[1]])


@njit(cache=True)
def rv2q(rv):
    n2 = rv[0] * rv[0] + rv[1] * rv[1] + rv[2] * rv[2]
    if n2 < 1e-16:
        c = 1.0 - n2 / 8.0
        s = 0.5 - n2 / 48.0
    else:
        n = np.sqrt(n2)
        c = np.cos(n / 2.0)
        s = np.sin(n / 2.0) / n
    return np.array([c, s * rv[0], s * rv[1], s * rv[2]])


@njit(cache=True)
def q2mat(q):
    q0, q1, q2, q3 = q[0], q[1], q[2], q[3]
    return np.array([
        [q0*q0 + q1*q1 - q2*q2 - q3*q3, 2*(q1*q2 - q0*q3), 2*(q1*q3 + q0*q2)],
        [2*(q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2*(q2*q3 - q0*q1)],
        [2*(q1*q3 - q0*q2), 2*(q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3]])


def a2qua(pitch, roll, yaw):
    """欧拉角(rad) -> 四元数 qnb，yaw 为北偏西为正（=-航向）"""
    sp, cp = np.sin(pitch / 2), np.cos(pitch / 2)
    sr, cr = np.sin(roll / 2), np.cos(roll / 2)
    sy, cy = np.sin(yaw / 2), np.cos(yaw / 2)
    return np.array([cp * cr * cy - sp * sr * sy,
                     sp * cr * cy - cp * sr * sy,
                     cp * sr * cy + sp * cr * sy,
                     cp * cr * sy + sp * sr * cy])


@njit(cache=True)
def m2att(C):
    """Cbn -> [pitch, roll, heading]，heading 北偏东为正"""
    pitch = np.arcsin(max(-1.0, min(1.0, C[2, 1])))
    roll = np.arctan2(-C[2, 0], C[2, 2])
    yaw = np.arctan2(-C[0, 1], C[1, 1])
    return np.array([pitch, roll, -yaw])


@njit(cache=True)
def build_F(Cbn, vn, L, h, fn):
    RMh, RNh, wnie, wnen, g = earth(L, h, vn)
    wnin = wnie + wnen
    sl, cl = np.sin(L), np.cos(L)
    tl, secl = sl / cl, 1.0 / cl
    vE, vN = vn[0], vn[1]
    Mp1 = np.zeros((3, 3))
    Mp1[1, 0] = -wnie[2]
    Mp1[2, 0] = wnie[1]
    Mp2 = np.zeros((3, 3))
    Mp2[0, 2] = vN / RMh ** 2
    Mp2[1, 2] = -vE / RNh ** 2
    Mp2[2, 0] = vE * secl * secl / RNh
    Mp2[2, 2] = -vE * tl / RNh ** 2
    Maa = askew(-wnin)
    Mav = np.zeros((3, 3))
    Mav[0, 1] = -1.0 / RMh
    Mav[1, 0] = 1.0 / RNh
    Mav[2, 0] = tl / RNh
    Map = Mp1 + Mp2
    Avn = askew(vn)
    Mva = askew(fn)
    Mvv = Avn @ Mav - askew(wnie + wnin)
    Mvp = Avn @ (Mp1 + Map)
    s2 = sl * sl
    Mvp[2, 0] -= G0 * (5.27094e-3 * 2.0 * sl * cl + 2.32718e-5 * 4.0 * s2 * sl * cl)
    Mvp[2, 2] += 3.086e-6
    Mpv = np.zeros((3, 3))
    Mpv[0, 1] = 1.0 / RMh
    Mpv[1, 0] = secl / RNh
    Mpv[2, 2] = 1.0
    Mpp = np.zeros((3, 3))
    Mpp[0, 2] = -vN / RMh ** 2
    Mpp[1, 0] = vE * tl * secl / RNh
    Mpp[1, 2] = -vE * secl / RNh ** 2
    F = np.zeros((15, 15))
    F[0:3, 0:3] = Maa
    F[0:3, 3:6] = Mav
    F[0:3, 6:9] = Map
    F[0:3, 12:15] = -Cbn
    F[3:6, 0:3] = Mva
    F[3:6, 3:6] = Mvv
    F[3:6, 6:9] = Mvp
    F[3:6, 9:12] = Cbn
    F[6:9, 3:6] = Mpv
    F[6:9, 6:9] = Mpp
    return F


@njit(cache=True)
def run_ins_kf(wm_all, vm_all, dt, n_kf, n_save, q0, vn0, pos0,
               meas, meas_mask, obs_frame, r_obs, P0diag, qpsd, use_kf):
    """
    wm_all, vm_all : (N,3) 角增量 / 速度增量（含全部器件误差）
    n_kf           : 每 n_kf 个 IMU 周期做一次滤波（观测）
    meas           : (N/n_kf, 3) 参考速度观测（nav 或 body 系）
    meas_mask      : (3,) 1 = 使用该分量
    r_obs          : (3,) 观测噪声方差
    qpsd           : (12,) 连续系统噪声 PSD [陀螺3, 加表3, 加表零偏3, 陀螺零偏3]
    返回按 n_save 抽样的导航结果、零偏估计和 P 阵标准差
    """
    N = wm_all.shape[0]
    ns = N // n_save
    out_att = np.zeros((ns, 3))
    out_vn = np.zeros((ns, 3))
    out_pos = np.zeros((ns, 3))
    out_bias = np.zeros((ns, 6))
    out_std = np.zeros((ns, 15))

    q = q0.copy()
    vn = vn0.copy()
    pos = pos0.copy()
    P = np.diag(P0diag)
    eps_hat = np.zeros(3)
    acc_hat = np.zeros(3)
    fsum = np.zeros(3)
    Tkf = n_kf * dt
    I15 = np.eye(15)

    for k in range(N):
        wm = wm_all[k] - eps_hat * dt
        vm = vm_all[k] - acc_hat * dt
        L, h = pos[0], pos[2]
        RMh, RNh, wnie, wnen, g = earth(L, h, vn)
        wnin = wnie + wnen
        Cbn = q2mat(q)
        # ---- 速度更新（含旋转补偿、有害加速度补偿）----
        dvb = vm + 0.5 * cross(wm, vm)
        dvn = Cbn @ dvb
        dvn = dvn - 0.5 * cross(wnin * dt, Cbn @ vm)
        gcc = np.array([0.0, 0.0, -g]) - cross(wnie + wnin, vn)
        vn1 = vn + dvn + gcc * dt
        # ---- 位置更新（梯形）----
        va = 0.5 * (vn + vn1)
        pos[0] = L + va[1] / RMh * dt
        pos[1] = pos[1] + va[0] / (RNh * np.cos(L)) * dt
        pos[2] = h + va[2] * dt
        vn = vn1
        # ---- 姿态更新 ----
        q = qmul(rv2q(-wnin * dt), qmul(q, rv2q(wm)))
        nq = np.sqrt(q[0] ** 2 + q[1] ** 2 + q[2] ** 2 + q[3] ** 2)
        q = q / nq
        fsum += Cbn @ vm

        # ---- 卡尔曼滤波 ----
        if use_kf and (k + 1) % n_kf == 0:
            j = (k + 1) // n_kf - 1
            Cbn = q2mat(q)
            fn = fsum / Tkf
            fsum[:] = 0.0
            F = build_F(Cbn, vn, pos[0], pos[2], fn)
            FT = F * Tkf
            Phi = I15 + FT + 0.5 * (FT @ FT)
            Qk = np.zeros((15, 15))
            Qg = Cbn @ np.diag(qpsd[0:3]) @ Cbn.T
            Qa = Cbn @ np.diag(qpsd[3:6]) @ Cbn.T
            Qk[0:3, 0:3] = Qg * Tkf
            Qk[3:6, 3:6] = Qa * Tkf
            for i in range(6):
                Qk[9 + i, 9 + i] = qpsd[6 + i] * Tkf
            P = Phi @ P @ Phi.T + Qk
            # 观测量与观测矩阵
            if obs_frame == 0:
                z = vn - meas[j]
                Hf = np.zeros((3, 15))
                Hf[0, 3] = 1.0; Hf[1, 4] = 1.0; Hf[2, 5] = 1.0
            else:
                Cnb = Cbn.T
                z = Cnb @ vn - meas[j]
                Hf = np.zeros((3, 15))
                Hf[:, 0:3] = -(Cnb @ askew(vn))
                Hf[:, 3:6] = Cnb
            x = np.zeros(15)
            for i in range(3):          # 序贯标量更新
                if meas_mask[i] == 0:
                    continue
                Hi = Hf[i]
                PHt = P @ Hi
                s = Hi @ PHt + r_obs[i]
                K = PHt / s
                x = x + K * (z[i] - Hi @ x)
                P = P - np.outer(K, PHt)
            P = 0.5 * (P + P.T)
            # 全反馈校正
            q = qmul(rv2q(x[0:3]), q)
            vn = vn - x[3:6]
            pos = pos - x[6:9]
            acc_hat = acc_hat + x[9:12]
            eps_hat = eps_hat + x[12:15]

        if (k + 1) % n_save == 0:
            m = (k + 1) // n_save - 1
            out_att[m] = m2att(q2mat(q))
            out_vn[m] = vn
            out_pos[m] = pos
            out_bias[m, 0:3] = acc_hat
            out_bias[m, 3:6] = eps_hat
            for i in range(15):
                out_std[m, i] = np.sqrt(max(P[i, i], 0.0))
    return out_att, out_vn, out_pos, out_bias, out_std
