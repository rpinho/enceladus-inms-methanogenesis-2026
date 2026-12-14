"""Build fit-ready spectra from extracted L1A windows (FREEZE + amendment A2).

A spectrum is a set of rows (one per (m/z, counter)) with:
  y        summed counts,
  ch       integer m/z,
  expo     sum over IPs of f(t_IP) * dt * gain_factor  (f = interpolated m/z 18 rate profile),
  B        expected background counts (background rate per IP * n_IP * gain factor).
Model: lambda_row = B_row + expo_row * sum_i c_i X_i(ch_row).
"""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
IP = 0.031104          # s per integration period
C2GAIN = 4459.6        # C2 -> C1 response ratio (IDL inms_compute_density.pro)
C1MAX_RATE = 5e5       # A2.2
BKG_WIN = (-15 * 60e3, -5 * 60e3)


@dataclass
class Spectrum:
    name: str
    ch: np.ndarray
    counter: np.ndarray   # 1 or 2
    y: np.ndarray
    expo: np.ndarray
    B: np.ndarray
    n_ip: np.ndarray
    window_s: tuple
    speed: float
    ram_angle: float


def load(fly):
    d = np.load(ROOT / f"work/l1a_{fly}.npz")
    return {k: d[k] for k in d.files}


def select(d, source, vmax=9.0):
    w = d["source"] == source
    w &= np.isfinite(d["mass_per_charge"]) & (d["mass_per_charge"] < 200)
    vc = d["velocity_comp"]
    w &= ~(np.isfinite(vc) & (vc > vmax))  # A2.4: drop velocity-stepped scan
    return {k: v[w] for k, v in d.items()}


def calibrated_rate(r):
    """Per-IP C1-equivalent rate and the counter used (A2.2)."""
    dt = IP * np.maximum(r["coadd_cnt"], 1)
    r1 = r["c1counts"] / dt
    use2 = (r1 > C1MAX_RATE) | (r["c2counts"] * C2GAIN / dt > C1MAX_RATE)
    rate = np.where(use2, r["c2counts"] * C2GAIN / dt, r1)
    return rate, np.where(use2, 2, 1), dt


def esd_outliers(x, alpha=0.05, max_out=10):
    """Generalized ESD (Rosner 1983). Returns indices of outliers in x."""
    x = np.asarray(x, float)
    idx = np.arange(x.size)
    removed, Rs, lams = [], [], []
    xs, ids = x.copy(), idx.copy()
    n = x.size
    for i in range(1, max_out + 1):
        if xs.size < 3:
            break
        mu, sd = xs.mean(), xs.std(ddof=1)
        if sd == 0:
            break
        j = int(np.argmax(np.abs(xs - mu)))
        Rs.append(abs(xs[j] - mu) / sd)
        p = 1 - alpha / (2 * (n - i + 1))
        t = stats.t.ppf(p, n - i - 1)
        lams.append((n - i) * t / np.sqrt((n - i - 1 + t**2) * (n - i + 1)))
        removed.append(ids[j])
        xs, ids = np.delete(xs, j), np.delete(ids, j)
    k = max([i + 1 for i in range(len(Rs)) if Rs[i] > lams[i]], default=0)
    return np.array(removed[:k], dtype=int)


def running(x, t, width_ms, fn):
    out = np.empty_like(x)
    for k in range(x.size):
        s = np.abs(t - t[k]) <= width_ms / 2
        out[k] = fn(x[s])
    return out


def build(fly, source, window="A3", tsplit=None, drop_spikes_m2=False, thresh=10.0, name=None):
    """Return Spectrum. window=(t0,t1) ms overrides the A1 data-defined plume window.
    tsplit='in'/'out' keeps only t<0 / t>=0 inside the window."""
    r = select(load(fly), source)
    rate, cnt, dt = calibrated_rate(r)
    m = np.round(r["mass_per_charge"]).astype(int)
    t = r["time_ca"]
    bw = (t >= BKG_WIN[0]) & (t < BKG_WIN[1])
    # background per mass (C1 rate), median over IPs of that mass
    bk = {mm: np.mean(r["c1counts"][bw & (m == mm)] / dt[bw & (m == mm)]) if np.any(bw & (m == mm)) else 0.0
          for mm in np.unique(m)}
    i18 = m == 18
    b18 = np.median(r["c1counts"][bw & i18] / dt[bw & i18]) if np.any(bw & i18) else 0.0
    if isinstance(window, str) and window == "A3" and source == "osnb":
        window = (-1000.0, 4000.0)          # A3.2
    if isinstance(window, str):
        hi = i18 & (rate > thresh * max(b18, 1.0 / IP))
        # contiguous interval around CA
        t18, h18 = t[i18], hi[i18]
        k0 = int(np.argmin(np.abs(t18)))
        if not h18[k0]:
            raise RuntimeError(f"{fly} {source}: m/z 18 not above threshold at CA")
        a = k0
        while a > 0 and h18[a - 1]:
            a -= 1
        b = k0
        while b < h18.size - 1 and h18[b + 1]:
            b += 1
        window_rule = (t18[a], t18[b])
        if window == "A3":                   # A3.1: end when 1.5 s running median < 10% of peak
            near = i18 & (t >= window_rule[0]) & (t <= window_rule[1])
            tt, rr = t[near], running(rate[near], t[near], 1500.0, np.median)
            kp = int(np.argmax(rr))
            below = np.nonzero(rr[kp:] < 0.1 * rr[kp])[0]
            end = tt[kp + below[0]] if below.size else window_rule[1]
            window = (window_rule[0], end)
        else:                                # "rule": frozen rule as written
            window = window_rule
    w = (t >= window[0]) & (t <= window[1])
    if tsplit == "in":
        w &= t < 0
    elif tsplit == "out":
        w &= t >= 0
    # f(t): m/z 18 calibrated rate minus background, interpolated
    prof = np.maximum(rate[i18] - b18, 0.0)
    if source == "osnb":                     # A3.3: sweep envelope
        prof = running(prof, t[i18], 1500.0, np.max)
    f_t = np.interp(t, t[i18], prof)
    if drop_spikes_m2:
        i2 = np.nonzero(w & (m == 2))[0]
        x = rate[i2] / np.maximum(f_t[i2], 1e-9)
        out = esd_outliers(x)
        w[i2[out]] = False
    rows = []
    for mm in np.unique(m[w]):
        for c in (1, 2):
            s = w & (m == mm) & (cnt == c)
            if not np.any(s):
                continue
            g = 1.0 if c == 1 else 1.0 / C2GAIN
            y = (r["c1counts"] if c == 1 else r["c2counts"])[s].sum()
            expo = (f_t[s] * dt[s]).sum() * g
            B = bk.get(mm, 0.0) * dt[s].sum() * g
            rows.append((mm, c, y, expo, B, s.sum()))
    rows = np.array(rows, dtype=float)
    sp = np.sqrt(r["sc_vel_t_x"] ** 2 + r["sc_vel_t_y"] ** 2 + r["sc_vel_t_z"] ** 2)
    speed = float(np.nanmedian(sp[w]))
    ram = float(np.nanmedian(r["ram_angle_t"][w]))
    return Spectrum(name or f"{fly}-{source}", rows[:, 0].astype(int), rows[:, 1].astype(int), rows[:, 2],
                    rows[:, 3], rows[:, 4], rows[:, 5].astype(int), (window[0] / 1e3, window[1] / 1e3), speed, ram)


def ram_coefficient(speed_kms, theta_deg, mass, Ta=273.0, Tl=300.0):
    """Archive IDL inms_ram_coefficient.pro (A2.3)."""
    from scipy.special import erf
    k, NA = 1.3806503e-23, 6.02214199e23
    S = (1000.0 * speed_kms * np.cos(np.radians(theta_deg))) / np.sqrt((1000.0 * 2.0 * k * Ta) / (mass / NA))
    return np.sqrt(Ta / Tl) * (np.exp(-S**2) + S * np.sqrt(np.pi) * (1 + erf(S)))
