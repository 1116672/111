# -*- coding: utf-8 -*-
"""
静基座捷联惯导线性误差模型（东-北-天导航系，含地球自转与傅科耦合）
状态 x = [phiE, phiN, phiU, dvE, dvN, drE, drN]（rad, m/s, m）
输入 u = [epsE^n, epsN^n, epsU^n, accE^n, accN^n]：导航系下的陀螺漂移(rad/s)和加速度计零偏(m/s^2)

    phiE' =  WU*phiN - WN*phiU - dvN/R                - epsE
    phiN' = -WU*phiE + dvE/R - WU*drN/R               - epsN
    phiU' =  WN*phiE + tanL*dvE/R + WN*drN/R          - epsU
    dvE'  = -g*phiN + 2*WU*dvN                        + accE
    dvN'  =  g*phiE - 2*WU*dvE                        + accN
    drE'  = dvE,   drN' = dvN

离散化：零阶保持（输入取区间中点值），Phi = expm(F dt)，Gam = ∫expm(F s)ds·B。
递推 x_{k+1} = Phi x_k + Gam u_k 通过特征分解化为 7 个一阶复模态，用 scipy.signal.lfilter
向量化计算（Phi 的特征值互异：0、±jWie、舒拉-傅科四个根）。
"""
import numpy as np
from scipy.linalg import expm
from scipy.signal import lfilter

D2R = np.pi / 180.0
DPH = D2R / 3600.0          # (°)/h -> rad/s
UG = 9.7803e-6              # μg -> m/s^2
ASEC = D2R / 3600.0         # 角秒 -> rad

WIE = 7.292115e-5
RE = 6378137.0


def gravity(lat):
    s2 = np.sin(lat) ** 2
    return 9.7803253359 * (1 + 0.00193185265241 * s2) / np.sqrt(1 - 0.00669437999013 * s2)


class StaticINSError:
    def __init__(self, lat_deg=34.0, dt=0.25, earth_rate=True):
        self.L = lat_deg * D2R
        self.g = gravity(self.L)
        self.R = RE
        self.ws = np.sqrt(self.g / self.R)
        self.Ts = 2 * np.pi / self.ws
        self.dt = dt
        w = WIE if earth_rate else 0.0
        WN, WU = w * np.cos(self.L), w * np.sin(self.L)
        R, g, L = self.R, self.g, self.L
        F = np.zeros((7, 7))
        F[0, 1] = WU; F[0, 2] = -WN; F[0, 4] = -1 / R
        F[1, 0] = -WU; F[1, 3] = 1 / R; F[1, 6] = -WU / R
        F[2, 0] = WN; F[2, 3] = np.tan(L) / R; F[2, 6] = WN / R
        F[3, 1] = -g; F[3, 4] = 2 * WU
        F[4, 0] = g; F[4, 3] = -2 * WU
        F[5, 3] = 1.0; F[6, 4] = 1.0
        B = np.zeros((7, 5))
        B[0, 0] = B[1, 1] = B[2, 2] = -1.0
        B[3, 3] = B[4, 4] = 1.0
        self.F, self.B = F, B
        M = np.zeros((12, 12))
        M[:7, :7] = F * dt
        M[:7, 7:] = B * dt
        E = expm(M)
        self.Phi, self.Gam = E[:7, :7], E[:7, 7:]
        lam, V = np.linalg.eig(self.Phi)
        self.lam, self.V, self.Vi = lam, V, np.linalg.inv(V)

    def propagate(self, u, x0=None):
        """u: (N,5) 区间中点输入；返回 x: (N+1,7)，x[0]=x0"""
        N = u.shape[0]
        w = (self.Vi @ self.Gam) @ u.T                     # (7,N)
        z = np.empty((7, N + 1), dtype=complex)
        z0 = np.zeros(7, dtype=complex) if x0 is None else self.Vi @ x0
        z[:, 0] = z0
        for i in range(7):
            zi, _ = lfilter([1.0], [1.0, -self.lam[i]], w[i], zi=[self.lam[i] * z0[i]])
            z[i, 1:] = zi
        return np.real(self.V @ z).T

    def propagate_loop(self, u, x0=None):
        """直接递推（用于校验）"""
        N = u.shape[0]
        x = np.zeros((N + 1, 7))
        if x0 is not None:
            x[0] = x0
        for k in range(N):
            x[k + 1] = self.Phi @ x[k] + self.Gam @ u[k]
        return x


# ---------------- 转台角度剖面 ----------------
def piecewise_angle(segments, t, a0=0.0):
    """segments: [(duration_s, rate_rad_s), ...] 按顺序循环使用直到覆盖 t 的末端；
    返回 t 时刻的角度（分段线性，速率阶跃变化）"""
    tt, aa = [0.0], [a0]
    T_end = t[-1] + 1.0
    k = 0
    while tt[-1] < T_end:
        d, r = segments[k % len(segments)]
        tt.append(tt[-1] + d)
        aa.append(aa[-1] + r * d)
        k += 1
    return np.interp(t, tt, aa)


def profile_from_events(events, t):
    """events: [(t_i, angle_i)] 分段线性角度节点"""
    te, ae = zip(*events)
    return np.interp(t, te, ae)


def Rz(a):
    c, s = np.cos(a), np.sin(a)
    Z, O = np.zeros_like(a), np.ones_like(a)
    return np.array([[c, -s, Z], [s, c, Z], [Z, Z, O]]).transpose(2, 0, 1)


def Rx(b):
    c, s = np.cos(b), np.sin(b)
    Z, O = np.zeros_like(b), np.ones_like(b)
    return np.array([[O, Z, Z], [Z, c, -s], [Z, s, c]]).transpose(2, 0, 1)


def nav_inputs(alpha, eps_b, acc_b, beta=None, rate_b=None, emis=None):
    """由转台角度得到导航系输入。
    alpha: 绕天向轴转角（外框），beta: 绕内框（体系 x 轴）转角，可为 None
    eps_b (3,), acc_b (3,)：体系常值陀螺漂移(rad/s)、加速度计零偏(m/s^2)
    rate_b/emis：可选，转台角速度在体系的投影 (N,3) 与陀螺安装误差/标度因数矩阵 (3,3)，
                 用于计算与转动角速度耦合的误差 emis @ rate_b"""
    C = Rz(alpha)
    if beta is not None:
        C = C @ Rx(beta)
    eps = np.broadcast_to(eps_b, (len(alpha), 3)).copy()
    if rate_b is not None and emis is not None:
        eps = eps + rate_b @ emis.T
    eps_n = np.einsum('nij,nj->ni', C, eps)
    acc_n = np.einsum('nij,j->ni', C, acc_b)
    return np.hstack([eps_n, acc_n[:, :2]])


def horiz_pos(x):
    return np.hypot(x[:, 5], x[:, 6])


def horiz_vel(x):
    return np.hypot(x[:, 3], x[:, 4])


# ---------------- 分段线性角速度剖面（精确积分为分段二次角度） ----------------
class RateProfile:
    """segs: [(duration, rate_start, rate_end), ...]，段内角速度线性变化（rad/s）"""

    def __init__(self, segs, a0=0.0):
        d = np.array([s[0] for s in segs], float)
        r0 = np.array([s[1] for s in segs], float)
        r1 = np.array([s[2] for s in segs], float)
        self.t0 = np.concatenate([[0.0], np.cumsum(d)])[:-1]
        self.d, self.r0, self.acc = d, r0, np.where(d > 0, (r1 - r0) / np.where(d > 0, d, 1), 0)
        inc = r0 * d + 0.5 * self.acc * d ** 2
        self.a_start = a0 + np.concatenate([[0.0], np.cumsum(inc)])[:-1]
        self.T = self.t0[-1] + d[-1]

    def angle(self, t):
        i = np.clip(np.searchsorted(self.t0, t, side='right') - 1, 0, len(self.d) - 1)
        tau = t - self.t0[i]
        return self.a_start[i] + self.r0[i] * tau + 0.5 * self.acc[i] * tau ** 2

    def rate(self, t):
        i = np.clip(np.searchsorted(self.t0, t, side='right') - 1, 0, len(self.d) - 1)
        return self.r0[i] + self.acc[i] * (t - self.t0[i])


def fill_to(segs, T_total, cycle):
    """在 segs 之后不断追加周期段 cycle，直到总时长 >= T_total"""
    segs = list(segs)
    tot = sum(s[0] for s in segs)
    while tot < T_total + 10:
        for s in cycle:
            segs.append(s)
            tot += s[0]
    return segs
