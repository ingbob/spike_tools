r"""
autocurate_phy.py - batch auto-curation of Kilosort4 / Phy results using the algorithms of
Peter Petersen's phy2-plugins (https://github.com/petersenpeter/phy2-plugins), without opening Phy.

Steps:
  0. Merge Kilosort duplicates: two clusters are merged when their templates are >= 95 % similar
     (--merge-sim), share the same peak channel and their cross-correlogram has a clean
     refractory period (cross-contamination <= --rog-thres). Most similar pairs first.
  1. StableMahalanobisDetection (alt+x) -> spikes beyond the chi-square 99.99 % threshold
     (the plugin's default) are split off into an outlier cluster labelled noise.
  2. Label: good if refractory contamination <= --rog-thres, else mua; < 100 spikes -> noise.
     Clusters already labelled noise are left untouched.
  3. Optional (--isi): ImprovedISIAnalysis (alt+i) splits short-ISI spikes whose amplitude or
     waveform jumps into a cluster labelled mua, as a suggestion to review. It runs AFTER the label
     is set, so removing short-ISI spikes can never turn a cluster good.

Phy reads the result directly: open the folder with  phy template-gui params.py
The previous spike_clusters.npy / cluster_group.tsv / cluster_info.tsv and Phy's cache (.phy)
are moved to  AutoCuration_<time>\  so every run can be undone.

Usage (Anaconda Prompt, phy2 environment):
  conda activate phy2
  python autocurate_phy.py D:\data\2026_04_09_ks\Kilosort_2026-11-03_202419
  python autocurate_phy.py --root D:\data            # every finished Kilosort_* folder
  python autocurate_phy.py <folder> --dry-run           # report only, change nothing
  python autocurate_phy.py --undo <folder>              # restore the state before the last run
Options: --no-merge  --merge-sim 0.95  --no-mahal  --isi  --mahal-p 0.9999  --isi-ms 1.5
         --rog-thres 0.33  --min-spikes 100
"""
import argparse
import csv
import shutil
import sys
import time
import warnings
from pathlib import Path

import numpy as np
from scipy.stats import chi2


# ---------------------------------------------------------------------------- loading
class Sort:
    def __init__(self, d):
        d = Path(d)
        self.dir = d
        self.st = np.load(d / "spike_times.npy").ravel().astype(np.int64)
        self.clu_raw = np.load(d / "spike_clusters.npy")
        self.clu = self.clu_raw.ravel().astype(np.int64)
        self.tpl = np.load(d / "spike_templates.npy").ravel().astype(np.int64)
        self.amp = np.load(d / "amplitudes.npy").ravel().astype(np.float64)
        self.pcf = np.load(d / "pc_features.npy", mmap_mode="r")          # n_spikes x n_pcs x n_feat_chans
        self.pci = np.load(d / "pc_feature_ind.npy")                       # n_templates x n_feat_chans
        self.fs = self._fs()
        self.groups = read_groups(d)

    def _fs(self):
        for line in (self.dir / "params.py").read_text().splitlines():
            if line.strip().startswith("sample_rate"):
                return float(line.split("=")[1])
        raise ValueError("sample_rate not found in params.py")

    def features(self, spikes):
        """n x (n_pcs * n_chans) on the channel set of the cluster's dominant template.
           Spikes from other templates are mapped channel-by-channel (missing channels = 0)."""
        tp = self.tpl[spikes]
        dom = np.bincount(tp).argmax()
        chans = self.pci[dom]
        raw = np.asarray(self.pcf[np.sort(spikes)])[np.argsort(np.argsort(spikes))]
        out = np.zeros((len(spikes), raw.shape[1], len(chans)), np.float32)
        for t in np.unique(tp):
            sel = tp == t
            if t == dom:
                out[sel] = raw[sel]
                continue
            pos = {c: j for j, c in enumerate(self.pci[t])}
            for k, c in enumerate(chans):
                if c in pos:
                    out[sel, :, k] = raw[sel][:, :, pos[c]]
        return out.reshape(len(spikes), -1)


def read_groups(d):
    for name in ("cluster_group.tsv", "cluster_KSLabel.tsv"):
        p = Path(d) / name
        if p.exists():
            with open(p) as f:
                r = csv.reader(f, delimiter="\t")
                next(r, None)
                return {int(row[0]): row[1] for row in r if len(row) >= 2}
    return {}


# ---------------------------------------------------------------------------- plugin algorithms
def stable_mahalanobis(X):
    """mahalanobis_v2.py: standardise, regularised covariance, SVD pseudo-inverse."""
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1
    Xs = (X - mu) / sd
    cov = np.cov(Xs, rowvar=False) + np.eye(Xs.shape[1]) * 1e-6
    U, s, Vt = np.linalg.svd(cov)
    s[s < 1e-8] = 1e-8
    inv = (U / s) @ Vt
    diff = Xs - Xs.mean(0)
    return np.nan_to_num(np.sqrt(np.einsum("ij,jk,ik->i", diff, inv, diff)), nan=np.inf)


def isi_suspicious(t_sec, amps, feats, isi=0.0015):
    """shortISI_v3.py (ImprovedISIAnalysis): short-ISI spikes whose amplitude or waveform
       differs from the neighbouring spikes."""
    n = len(t_sec)
    sus = np.zeros(n, bool)
    if n < 3:
        return sus
    prev = np.diff(t_sec, prepend=t_sec[0] - 1)
    nxt = np.diff(t_sec, append=t_sec[-1] + 1)
    cand = np.where((prev < isi) | (nxt < isi))[0]
    amp_sd = amps.std()
    for i in cand:
        w = slice(max(0, i - 1), min(n, i + 2))
        amp_var = amps[w].std()
        f = feats[w].astype(np.float64)
        f = f - f.mean(1, keepdims=True)
        nrm = np.linalg.norm(f, axis=1)
        nrm[nrm == 0] = 1
        corr = (f @ f.T) / np.outer(nrm, nrm)
        wave_var = np.mean(1 - corr)                         # mean correlation distance (cdist incl. diagonal)
        if amp_var > amp_sd * 1.5 or wave_var > 0.1:
            sus[i] = True
    return sus


def fract_rogue(t_sec, t_ref_ms=1.5):
    """Refractory contamination: ACG counts within +-t_ref vs. 10-50 ms baseline (per ms)."""
    n = len(t_sec)
    if n < 2:
        return 0.0
    ref = (np.searchsorted(t_sec, t_sec + t_ref_ms / 1000, "right") - np.arange(n) - 1).sum()
    base = (np.searchsorted(t_sec, t_sec + 0.050, "right") - np.searchsorted(t_sec, t_sec + 0.010, "right")).sum()
    return float(ref / t_ref_ms / (base / 40.0)) if base > 0 else 0.0


# ---------------------------------------------------------------------------- merging
def cross_rogue(ta, tb, ref_ms=1.5):
    """Refractory contamination between two spike trains (cross-correlogram):
       pairs within +-ref_ms relative to the 10-50 ms baseline, per ms."""
    if len(ta) < 2 or len(tb) < 2:
        return 0.0
    near = (np.searchsorted(tb, ta + ref_ms / 1000, "right") - np.searchsorted(tb, ta - ref_ms / 1000, "left")).sum()
    base = ((np.searchsorted(tb, ta + 0.050, "right") - np.searchsorted(tb, ta + 0.010, "left")) +
            (np.searchsorted(tb, ta - 0.010, "right") - np.searchsorted(tb, ta - 0.050, "left"))).sum()
    return float((near / (2 * ref_ms)) / (base / 80.0)) if base > 0 else 0.0


def find_merges(S, clu, labels, sim_thres=0.95, rog_thres=0.33, min_spikes=100):
    """Kilosort duplicates: template similarity >= sim_thres, same peak channel and a clean
       cross-correlogram (cross-refractory contamination <= rog_thres). Greedy, most similar first;
       a group is only extended if the cross-correlogram with the whole group stays clean."""
    sim_path = S.dir / "similar_templates.npy"
    templates = np.load(S.dir / "templates.npy")
    if sim_path.exists():
        sim = np.load(sim_path)
    else:
        flat = templates.reshape(len(templates), -1)
        flat = flat / (np.linalg.norm(flat, axis=1, keepdims=True) + 1e-12)
        sim = flat @ flat.T
    peak = np.abs(templates).max(axis=1).argmax(axis=1)

    order = np.argsort(clu, kind="stable")
    ids, starts = np.unique(clu[order], return_index=True)
    ends = np.append(starts[1:], len(order))
    spikes = {int(c): np.sort(order[a:b]) for c, a, b in zip(ids, starts, ends)}
    cand = [c for c, sp in spikes.items()
            if labels.get(c, "unsorted") != "noise" and len(sp) >= min_spikes]
    dom = {c: int(np.bincount(S.tpl[spikes[c]]).argmax()) for c in cand}

    pairs = []
    for i, a in enumerate(cand):
        for b in cand[i + 1:]:
            s = float(sim[dom[a], dom[b]])
            if s >= sim_thres and peak[dom[a]] == peak[dom[b]]:
                pairs.append((s, a, b))
    pairs.sort(reverse=True)

    group = {c: c for c in cand}
    members = {c: [c] for c in cand}
    times = {c: S.st[spikes[c]] / S.fs for c in cand}
    merges = []
    for s, a, b in pairs:
        ga, gb = group[a], group[b]
        if ga == gb:
            continue
        ta = np.sort(np.concatenate([times[m] for m in members[ga]]))
        tb = np.sort(np.concatenate([times[m] for m in members[gb]]))
        cr = cross_rogue(ta, tb)
        if cr > rog_thres:
            merges.append({"cluster_a": a, "cluster_b": b, "similarity": round(s, 3),
                           "cross_rogue": round(cr, 3), "merged": "no (CCG not clean)"})
            continue
        keep, gone = (ga, gb) if len(ta) >= len(tb) else (gb, ga)
        for m in members[gone]:
            group[m] = keep
        members[keep] += members.pop(gone)
        merges.append({"cluster_a": a, "cluster_b": b, "similarity": round(s, 3),
                       "cross_rogue": round(cr, 3), "merged": f"yes, into {keep}"})
    new_clu = clu.copy()
    merged_into = {}
    for keep, ms in members.items():
        for m in ms:
            if m != keep:
                new_clu[spikes[m]] = keep
                merged_into[m] = keep
    return new_clu, merged_into, merges


# ---------------------------------------------------------------------------- main routine
def autocurate(folder, use_merge=True, merge_sim=0.95, use_mahal=True, use_isi=False,
               mahal_p=0.9999, isi_ms=1.5, rog_thres=0.33, min_spikes=100, dry_run=False, log=print):
    S = Sort(folder)
    labels = dict(S.groups)
    t0 = time.time()

    # 0. merge Kilosort duplicates
    merged_into, merges = {}, []
    clu = S.clu.copy()
    if use_merge:
        clu, merged_into, merges = find_merges(S, clu, labels, merge_sim, rog_thres, min_spikes)
        for m in merged_into:
            labels.pop(m, None)

    next_id = int(max(S.clu.max(), clu.max())) + 1
    report = []
    order = np.argsort(clu, kind="stable")
    ids, starts = np.unique(clu[order], return_index=True)
    ends = np.append(starts[1:], len(order))

    for c, a, b in zip(ids, starts, ends):
        c = int(c)
        sp = np.sort(order[a:b])                              # spike indices, time-ordered
        lab = labels.get(c, "unsorted")
        absorbed = sorted(m for m, k in merged_into.items() if k == c)
        row = {"cluster_id": c, "n_spikes": len(sp), "old_label": lab,
               "merged_from": " ".join(map(str, absorbed)), "mahal_outliers": 0, "mahal_id": "",
               "isi_split": 0, "isi_id": "", "fractRogue": "", "new_label": lab}
        if lab == "noise" or len(sp) < min_spikes:
            if len(sp) < min_spikes and lab != "noise":
                labels[c] = row["new_label"] = "noise"
            report.append(row)
            continue

        feats = S.features(sp)
        keep = np.ones(len(sp), bool)

        # 1. Mahalanobis outliers
        if use_mahal and len(sp) >= 2 * feats.shape[1]:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                dist = stable_mahalanobis(feats.astype(np.float64))
            thr = np.sqrt(chi2.ppf(mahal_p, feats.shape[1]))
            out = dist > thr
            if out.any():
                clu[sp[out]] = next_id
                labels[next_id] = "noise"
                row.update(mahal_outliers=int(out.sum()), mahal_id=next_id)
                next_id += 1
                keep &= ~out

        # 2. label from the cluster as it is now (merged + outliers removed), BEFORE any ISI split,
        #    so the refractory test still sees every short-ISI spike
        fr = fract_rogue(S.st[sp[keep]] / S.fs, isi_ms)
        row["fractRogue"] = round(fr, 3)
        labels[c] = row["new_label"] = "good" if fr <= rog_thres else "mua"

        # 3. optional short-ISI split: a suggestion to review in Phy, does not change the label above
        if use_isi:
            k = np.where(keep)[0]
            sus = isi_suspicious(S.st[sp[k]] / S.fs, S.amp[sp[k]], feats[k], isi_ms / 1000)
            n_sus = int(sus.sum())
            if 10 <= n_sus <= 0.5 * len(k):
                clu[sp[k[sus]]] = next_id
                labels[next_id] = "mua"
                row.update(isi_split=n_sus, isi_id=next_id)
                next_id += 1
        report.append(row)

    n_good = sum(1 for r in report if r["new_label"] == "good")
    n_mahal = sum(r["mahal_outliers"] for r in report)
    n_isi = sum(r["isi_split"] for r in report)
    log(f"  {Path(folder)}: {len(np.unique(S.clu))} clusters, {len(merged_into)} merged away "
        f"(similarity >= {merge_sim}), {n_mahal} outlier spikes, "
        + (f"{n_isi} short-ISI spikes split, " if use_isi else "")
        + f"{n_good} good ({time.time()-t0:.0f} s)")

    if dry_run:
        return report

    bak = S.dir / time.strftime("AutoCuration_%Y-%m-%d_%H%M%S")
    bak.mkdir()
    for name in ("spike_clusters.npy", "cluster_group.tsv", "cluster_info.tsv"):
        if (S.dir / name).exists():
            shutil.move(str(S.dir / name), str(bak / name))
    if (S.dir / ".phy").exists():                              # Phy cache would show stale clusters
        shutil.move(str(S.dir / ".phy"), str(bak / ".phy"))

    np.save(S.dir / "spike_clusters.npy", clu.astype(S.clu_raw.dtype).reshape(S.clu_raw.shape))
    with open(S.dir / "cluster_group.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["cluster_id", "group"])
        for cid in sorted(set(np.unique(clu).tolist())):
            w.writerow([cid, labels.get(cid, "unsorted")])
    with open(bak / "autocuration_report.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(report[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(report)
    if merges:
        with open(bak / "merges.tsv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(merges[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(merges)
    log(f"    saved; previous state in {bak.name}")
    return report


def undo(folder, log=print):
    d = Path(folder)
    baks = sorted(d.glob("AutoCuration_*"))
    if not baks:
        log(f"  {d}: nothing to undo")
        return
    bak = baks[-1]
    for name in ("spike_clusters.npy", "cluster_group.tsv", "cluster_info.tsv"):
        if (bak / name).exists():
            if (d / name).exists():
                (d / name).unlink()
            shutil.move(str(bak / name), str(d / name))
    if (bak / ".phy").exists():
        if (d / ".phy").exists():
            shutil.rmtree(d / ".phy")
        shutil.move(str(bak / ".phy"), str(d / ".phy"))
    bak.rename(d / ("undone_" + bak.name))
    log(f"  {d}: restored state from {bak.name}")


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


def main():
    ap = argparse.ArgumentParser(description="Auto-curation with Petersen phy2-plugins algorithms")
    ap.add_argument("folders", nargs="*", help="Kilosort/Phy result folders (containing params.py)")
    ap.add_argument("--root", help="process every finished Kilosort_* folder below this folder")
    ap.add_argument("--no-merge", action="store_true", help="skip merging Kilosort duplicates")
    ap.add_argument("--merge-sim", type=float, default=0.95, help="template similarity needed to merge")
    ap.add_argument("--no-mahal", action="store_true")
    ap.add_argument("--isi", action="store_true", help="also split suspicious short-ISI spikes (off by default)")
    ap.add_argument("--no-isi", action="store_true", help=argparse.SUPPRESS)
    ap.add_argument("--mahal-p", type=float, default=0.9999, help="chi-square quantile for outliers")
    ap.add_argument("--isi-ms", type=float, default=1.5)
    ap.add_argument("--rog-thres", type=float, default=0.33)
    ap.add_argument("--min-spikes", type=int, default=100)
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--undo", action="store_true", help="restore the state before the last run")
    ap.add_argument("--force", action="store_true", help="with --root: also folders already auto-curated")
    a = ap.parse_args()

    folders = [Path(f) for f in a.folders]
    if a.root:
        for p in sorted(Path(a.root).rglob("params.py")):
            d = p.parent
            if (d / "spike_times.npy").exists() and d.name.startswith("Kilosort_") and \
                    (a.force or a.undo or not any(d.glob("AutoCuration_*"))):
                folders.append(d)
    if not folders:
        if a.root:
            print("Nothing to do: every finished Kilosort_* folder is already auto-curated (use --force to redo).")
            return
        ap.error("give result folders or --root")

    if not a.dry_run:
        keep_awake("auto-curation")
    print(f"{len(folders)} folder(s)")
    failed = 0
    for d in folders:
        try:
            if a.undo:
                undo(d)
            else:
                autocurate(d, not a.no_merge, a.merge_sim, not a.no_mahal, a.isi and not a.no_isi,
                           a.mahal_p, a.isi_ms, a.rog_thres, a.min_spikes, a.dry_run)
        except Exception as e:
            failed += 1
            print(f"  FAILED {d}: {e}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
