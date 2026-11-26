r"""
unit_yield_snr.py - neuron yield and spike-band SNR per recording day.

For every session folder under --root (<root>\<day>_ks) it takes the newest finished
Kilosort_* results folder and its current labels (cluster_group.tsv: after autocurate and any
Phy curation you saved), then:

  yield  = number of clusters labelled good (and mua) per day
  SNR    = for each unit: |peak of its mean waveform| / noise, on its best channel, where
           - the signal is band-passed 300-6000 Hz (--band), the same filter for spikes and noise
           - the mean waveform is averaged over the unit's spikes inside --windows evenly spaced
             stretches of --win-s seconds each (spread over the whole day, so every recording
             of a concatenated day is sampled)
           - noise = median(|x|) / 0.6745 of the band-passed signal in the same stretches
             (robust noise SD, Quiroga et al. 2004; spikes barely affect it)
           - best channel = largest peak-to-peak of the mean waveform

Outputs in --out (default <root>\_qc):
  units.csv        one row per unit: day, cluster, label, spikes, rate, channel, shank,
                   amplitude (uV), peak-to-peak (uV), noise (uV), SNR
  days.csv         one row per day: good / mua counts, median and quartile SNR of good units
  yield_snr.png    two panels sharing the date axis: units per day; SNR of every good unit

Usage (Anaconda Prompt):
  conda activate kilosort
  python unit_yield_snr.py --root D:\data
Options: --uv-per-bit 0.195  --windows 12  --win-s 20  --band 300 6000  --min-spikes 20
"""
import argparse
import csv
import re
import sys
from pathlib import Path

import numpy as np
from scipy.signal import butter, sosfiltfilt


def keep_awake(what="sorting"):
    """Stop the computer sleeping while this process runs.
       Windows: SetThreadExecutionState + console QuickEdit off (a click can't pause the run).
       macOS:   caffeinate -i -w <this pid> (released automatically when the process ends)."""
    if sys.platform == "win32":
        import ctypes
        k32 = ctypes.windll.kernel32
        k32.SetThreadExecutionState(0x80000000 | 0x00000001)   # ES_CONTINUOUS | ES_SYSTEM_REQUIRED
        try:
            h = k32.GetStdHandle(-10)
            mode = ctypes.c_uint32()
            if k32.GetConsoleMode(h, ctypes.byref(mode)):
                k32.SetConsoleMode(h, (mode.value & ~0x0040) | 0x0080)
        except Exception:
            pass
        print(f"Sleep blocked and QuickEdit disabled while {what} runs.")
    elif sys.platform == "darwin":
        import os
        import subprocess
        try:
            subprocess.Popen(["caffeinate", "-i", "-w", str(os.getpid())],
                             stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
            print(f"Sleep blocked (caffeinate) while {what} runs.")
        except Exception:
            print("WARNING: could not start caffeinate; keep the Mac awake yourself.")


def read_params(d):
    p = {}
    for line in (d / "params.py").read_text().splitlines():
        if "=" in line:
            k, v = line.split("=", 1)
            p[k.strip()] = v.strip()
    n_ch = int(p["n_channels_dat"])
    fs = float(p["sample_rate"])
    dat = p["dat_path"].strip("[]r ").strip("'\"")
    return n_ch, fs, Path(dat)


def read_groups(d):
    for name in ("cluster_group.tsv", "cluster_KSLabel.tsv"):
        f = d / name
        if f.exists():
            with open(f) as fh:
                r = csv.reader(fh, delimiter="\t")
                next(r, None)
                return {int(row[0]): row[1] for row in r if len(row) >= 2}
    return {}


def latest_results(session):
    res = [p for p in session.glob("Kilosort_*") if (p / "spike_times.npy").exists()]
    return sorted(res)[-1] if res else None


def analyse_day(session, res, a):
    n_ch, fs, dat = read_params(res)
    if not dat.is_absolute() or not dat.exists():
        dat = session / f"{session.name}.dat"
    chan_map = np.load(res / "channel_map.npy").ravel()
    shanks = np.load(res / "channel_shanks.npy").ravel() if (res / "channel_shanks.npy").exists() \
        else np.zeros(len(chan_map))
    st = np.load(res / "spike_times.npy").ravel().astype(np.int64)
    clu = np.load(res / "spike_clusters.npy").ravel().astype(np.int64)
    groups = read_groups(res)
    want = {c for c, g in groups.items() if g in ("good", "mua")}
    ids = np.array(sorted(want), dtype=np.int64)
    pos = {c: i for i, c in enumerate(ids)}

    data = np.memmap(dat, dtype=np.int16, mode="r").reshape(-1, n_ch)
    n_tot = data.shape[0]
    duration = n_tot / fs
    sos = butter(3, [a.band[0], a.band[1]], btype="bandpass", fs=fs, output="sos")
    nb, na = int(round(0.001 * fs)), int(round(0.0015 * fs))
    offs = np.arange(-nb, na)
    pad = int(0.05 * fs)
    win = int(a.win_s * fs)
    starts = np.linspace(pad, max(pad, n_tot - win - pad - 1), a.windows).astype(np.int64)

    acc = np.zeros((len(ids), len(offs), len(chan_map)), np.float64)
    cnt = np.zeros(len(ids), np.int64)
    noise_w = []
    keep_spk = np.isin(clu, ids)
    st_k, clu_k = st[keep_spk], clu[keep_spk]
    order = np.argsort(st_k)
    st_k, clu_k = st_k[order], clu_k[order]

    for s in starts:
        raw = np.asarray(data[s - pad:s + win + pad, :][:, chan_map], dtype=np.float32)
        f = sosfiltfilt(sos, raw, axis=0).astype(np.float32)
        core = f[pad:pad + win]
        noise_w.append(np.median(np.abs(core), axis=0) / 0.6745)
        lo, hi = np.searchsorted(st_k, [s + nb, s + win - na])
        if hi <= lo:
            continue
        t_local = st_k[lo:hi] - (s - pad)
        ci = np.array([pos[c] for c in clu_k[lo:hi]])
        for j in range(0, len(t_local), 4000):
            idx = t_local[j:j + 4000, None] + offs[None, :]
            w = f[idx]                                            # n x samples x channels
            np.add.at(acc, ci[j:j + 4000], w)
            np.add.at(cnt, ci[j:j + 4000], 1)

    noise = np.median(np.array(noise_w), axis=0)               # per channel, in bits
    uv = a.uv_per_bit
    m = re.search(r"(\d{4})_(\d{2})_(\d{2})", session.name)
    date = f"{m.group(1)}-{m.group(2)}-{m.group(3)}" if m else ""
    n_spk = np.bincount(clu, minlength=int(clu.max()) + 1)
    rows = []
    for c, i in pos.items():
        row = {"day": session.name, "date": date, "cluster_id": c, "label": groups[c],
               "n_spikes": int(n_spk[c]), "rate_hz": round(n_spk[c] / duration, 3),
               "spikes_sampled": int(cnt[i]), "channel": "", "shank": "", "amp_uv": "",
               "ptp_uv": "", "noise_uv": "", "snr": ""}
        if cnt[i] >= a.min_spikes:
            mean = acc[i] / cnt[i]
            ptp = mean.max(0) - mean.min(0)
            b = int(ptp.argmax())
            amp = float(np.abs(mean[:, b]).max())
            row.update(channel=int(chan_map[b]), shank=int(shanks[b]),
                       amp_uv=round(amp * uv, 1), ptp_uv=round(float(ptp[b]) * uv, 1),
                       noise_uv=round(float(noise[b]) * uv, 2),
                       snr=round(amp / float(noise[b]), 2) if noise[b] > 0 else "")
        rows.append(row)
    return rows, date, duration


def plot(days, units, out_png):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt
    from datetime import datetime
    from matplotlib.patches import Patch
    from matplotlib.ticker import MaxNLocator

    ink, ink2, grid, surf = "#0b0b0b", "#52514e", "#e6e5e1", "#fcfcfb"
    c_good, c_mua = "#2a78d6", "#eb6834"                      # categorical slots 1 and 2
    plt.rcParams.update({"font.size": 10, "axes.edgecolor": grid, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2, "text.color": ink})
    d = [datetime.strptime(r["date"], "%Y-%m-%d") for r in days]
    good = np.array([r["n_good"] for r in days])
    mua = np.array([r["n_mua"] for r in days])

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True, facecolor=surf,
                                   gridspec_kw={"height_ratios": [1, 1.2], "hspace": 0.12})
    for ax in (ax1, ax2):
        ax.set_facecolor(surf)
        ax.grid(axis="y", color=grid, linewidth=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        ax.tick_params(length=0)

    width = 3.2
    ax1.bar(d, good, width=width, color=c_good, edgecolor=surf, linewidth=1, label="good")
    ax1.bar(d, mua, width=width, bottom=good, color=c_mua, edgecolor=surf, linewidth=1, label="mua")
    for x, g in zip(d, good):
        ax1.text(x, g / 2, str(g), ha="center", va="center", fontsize=8, color="white")
    ax1.set_ylabel("Units per day")
    ax1.yaxis.set_major_locator(MaxNLocator(integer=True))
    ax1.legend(handles=[Patch(color=c_good, label="good"), Patch(color=c_mua, label="mua")],
               loc="lower right", bbox_to_anchor=(1, 1.0), frameon=False, ncol=2)
    ax1.set_title("Neuron yield and spike-band SNR per recording day", loc="left",
                  fontsize=13, fontweight="bold", pad=12)

    rng = np.random.default_rng(0)
    for x, r in zip(d, days):
        s = np.array([u["snr"] for u in units if u["day"] == r["day"] and u["label"] == "good"
                      and u["snr"] != ""], float)
        if len(s) == 0:
            continue
        jitter = (rng.random(len(s)) - 0.5) * 1.6
        xs = mdates.date2num(x) + jitter
        ax2.scatter(xs, s, s=10, color=c_good, alpha=0.45, linewidths=0)
        q1, med, q3 = np.percentile(s, [25, 50, 75])
        xn = mdates.date2num(x)
        ax2.plot([xn, xn], [q1, q3], color=ink, linewidth=2, solid_capstyle="round")
        ax2.plot([xn - 1.3, xn + 1.3], [med, med], color=ink, linewidth=2.2, solid_capstyle="round")
    ax2.set_ylabel("SNR of good units (peak / noise SD)")
    ax2.set_ylim(bottom=0)
    ax2.text(0, -0.16, "Dots: one good unit each. Black: median and interquartile range. "
             "300-6000 Hz band; noise = median(|x|)/0.6745 on the unit's best channel.",
             transform=ax2.transAxes, fontsize=8, color=ink2)
    ax2.xaxis.set_major_locator(mdates.MonthLocator())
    ax2.xaxis.set_minor_locator(mdates.WeekdayLocator(byweekday=mdates.TH))
    ax2.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    fig.savefig(out_png, dpi=200, bbox_inches="tight", facecolor=surf)
    fig.savefig(out_png.with_suffix(".svg"), bbox_inches="tight", facecolor=surf)


def main():
    ap = argparse.ArgumentParser(description="Neuron yield and spike-band SNR per day")
    ap.add_argument("--root", required=True, help="folder holding the <day>_ks session folders")
    ap.add_argument("--out", default=None, help=r"output folder (default <root>\_qc)")
    ap.add_argument("--uv-per-bit", type=float, default=0.195, help="0.195 for Intan headstages")
    ap.add_argument("--windows", type=int, default=12)
    ap.add_argument("--win-s", type=float, default=20.0)
    ap.add_argument("--band", type=float, nargs=2, default=[300.0, 6000.0])
    ap.add_argument("--min-spikes", type=int, default=20, help="min sampled spikes for an SNR")
    a = ap.parse_args()
    keep_awake("the QC")

    root = Path(a.root)
    out = Path(a.out) if a.out else root / "_qc"
    out.mkdir(parents=True, exist_ok=True)
    sessions = sorted(p for p in root.iterdir()
                      if p.is_dir() and (p / f"{p.name}.dat").exists())
    units, days = [], []
    for s in sessions:
        res = latest_results(s)
        if res is None:
            print(f"  {s.name}: no finished Kilosort_ folder, skipped")
            continue
        try:
            rows, date, dur = analyse_day(s, res, a)
        except Exception as e:
            print(f"  {s.name}: FAILED {e}")
            continue
        g = [r for r in rows if r["label"] == "good"]
        snr = np.array([r["snr"] for r in g if r["snr"] != ""], float)
        q = np.percentile(snr, [25, 50, 75]) if len(snr) else [np.nan] * 3
        days.append({"day": s.name, "date": date, "results": res.name, "hours": round(dur / 3600, 2),
                     "n_good": len(g), "n_mua": sum(r["label"] == "mua" for r in rows),
                     "snr_q1": round(q[0], 2), "snr_median": round(q[1], 2), "snr_q3": round(q[2], 2)})
        units += rows
        print(f"  {s.name}: {len(g)} good, {days[-1]['n_mua']} mua, median SNR {q[1]:.1f}")

    if not days:
        print("No sorted days found.")
        return
    with open(out / "units.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(units[0].keys()))
        w.writeheader()
        w.writerows(units)
    with open(out / "days.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(days[0].keys()))
        w.writeheader()
        w.writerows(days)
    plot(days, units, out / "yield_snr.png")
    print(f"Saved units.csv, days.csv and yield_snr.png in {out}")


if __name__ == "__main__":
    main()
