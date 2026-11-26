r"""
KilosortWrapper4 - a Python / Kilosort4 port of brendonw1/KilosortWrapper (MATLAB).

What it does, for a session folder that contains  <basename>.dat  +  <basename>.xml  (NeuroScope):
  1. Reads the XML (sampling rate, channel count, anatomical + spike groups, spike window).
  2. Builds the probe / channel map. Uses chanMap.mat in the folder if present (real geometry),
     otherwise generates one from the XML groups with the classic layouts
     (staggered / poly3 / poly5 / twohundred / neurogrid, taken from the XML notes field).
     Dead channels = channels that are in an anatomical group but not in any spike group.
  3. Derives Kilosort4 settings from the XML + geometry (KilosortConfiguration equivalent),
     then applies optional overrides from a JSON config file.
  4. Optionally copies the .dat to a fast SSD for sorting.
  5. Runs Kilosort4 into  <basepath>\Kilosort_YYYY-MM-DD_HHMMSS  (copies the XML there).
     params.py always points at the original .dat, so Phy works after the SSD copy is deleted.
  6. PhyAutoClustering: labels clusters noise / mua / good in cluster_group.tsv.
  7. Optional Neurosuite export (.res/.clu/.fet/.spk per spike group) for Klusters/NeuroScope.

Usage (Anaconda Prompt on Windows / Terminal on macOS, in the kilosort environment):
  python kilosort_wrapper.py D:\data\2026_04_09_ks
  python kilosort_wrapper.py --root D:\data --all             # every session folder under root
  python kilosort_wrapper.py <folder> --ssd C:\ks_temp --neurosuite
  python kilosort_wrapper.py <folder> --config my_config.json --dry-run
  python kilosort_wrapper.py --autocluster-only <Kilosort_... folder>
  python kilosort_wrapper.py --neurosuite-only  <Kilosort_... folder>   # e.g. after Phy curation
"""
import argparse
import csv
import json
import os
import re
import shutil
import sys
import time
import traceback
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import scipy.io

WRAPPER_JSON = "kilosort_wrapper.json"

# Readers for formats other than NeuroScope (SpikeGLX, Open Ephys, Intan,
# Plexon, ...). Optional: the NeuroScope path works without it.
try:
    from session_readers import Session, detect_format, read_with_spikeinterface
    _READERS = True
except ImportError as _e:                                   # pragma: no cover
    _READERS = False
    _READERS_ERR = _e


def log(msg, logfile=None):
    line = f"{time.strftime('%Y-%m-%d %H:%M:%S')}  {msg}"
    print(line, flush=True)
    if logfile:
        with open(logfile, "a", encoding="utf-8") as f:
            f.write(line + "\n")


# =============================================================================
# XML
# =============================================================================
def _groups(section):
    out = []
    if section is None:
        return out
    for g in section.iter("group"):
        out.append([int(c.text) for c in g.iter("channel")])
    return out


def load_xml(xml_path):
    root = ET.parse(xml_path).getroot()
    acq = root.find("acquisitionSystem")
    par = {
        "n_channels": int(acq.findtext("nChannels")),
        "fs": float(acq.findtext("samplingRate")),
        "n_bits": int(acq.findtext("nBits")),
        "anat_groups": _groups(root.find("anatomicalDescription")),
        "spk_groups": _groups(root.find("spikeDetection")),
        "n_samples": int(root.findtext(".//neuroscope/spikes/nSamples") or 40),
        "peak_sample": int(root.findtext(".//neuroscope/spikes/peakSampleIndex") or 16),
    }
    # per-group spike window overrides the global one (old-style XMLs)
    sd = root.find("spikeDetection")
    if sd is not None:
        g = sd.find(".//group")
        if g is not None and g.findtext("nSamples"):
            par["n_samples"] = int(g.findtext("nSamples"))
            par["peak_sample"] = int(g.findtext("peakSampleIndex") or par["n_samples"] // 2)
    notes = (root.findtext(".//generalInfo/notes") or "").lower()
    layouts = {"poly3": "poly3", "poly5": "poly5", "twohundred": "twohundred",
               "neurogrid": "neurogrid", "grid": "neurogrid", "staggered": "staggered"}
    par["layout"] = next((v for k, v in layouts.items() if k in notes), "staggered")
    if par["n_bits"] != 16:
        raise ValueError(f"{xml_path}: nBits={par['n_bits']}, only int16 data is supported")
    return par


# =============================================================================
# Channel map (createChannelMapFile_KSW equivalent)
# =============================================================================
def _layout_coords(n, layout):
    """x, y for one shank of n channels, in XML group order (same rules as the MATLAB wrapper)."""
    i = np.arange(1, n + 1)
    if layout == "staggered":
        x = np.where(i % 2 == 1, -20.0, 20.0)
        y = -i * 20.0
    elif layout in ("poly3", "poly5"):
        step = 18.0
        if layout == "poly3":
            cycle, dy, extra = np.array([-1, 0, 1]) * step, 20.0, n % 3
            x_extra = np.zeros(extra)
        else:
            cycle, dy, extra = np.array([-2, -1, 0, 1, 2]) * step, 28.0, n % 5
            x_extra = step * (-1.0) ** np.arange(1, extra + 1)
        x = np.concatenate([x_extra, cycle[np.arange(n - extra) % len(cycle)]])
        y = np.zeros(n)
        for xv in np.unique(x):
            idx = np.where(x == xv)[0]
            k = np.arange(1, len(idx) + 1)
            if layout == "poly3":
                y[idx] = -k * dy + (-10 + extra * 20 if xv == 0 else 0)
            else:
                y[idx] = -k * dy - (14 if abs(xv) == step else 0)
    elif layout == "twohundred":
        x = np.zeros(n)
        y = np.where(i % 2 == 1, 0.0, 200.0)
    elif layout == "neurogrid":
        x = (n - i).astype(float)
        y = -i * 50.0
    else:
        raise ValueError(f"unknown layout {layout}")
    return x, y


def create_channel_map(basepath, xml, layout=None, logfile=None):
    """Returns (full, probe). full: arrays for all n_channels. probe: Kilosort4 dict (connected only)."""
    n = xml["n_channels"]
    anat = xml["anat_groups"]
    spk_chans = {c for g in xml["spk_groups"] for c in g}
    cm_path = Path(basepath) / "chanMap.mat"

    if cm_path.exists():
        m = scipy.io.loadmat(cm_path)
        xc = np.asarray(m["xcoords"], float).ravel()
        yc = np.asarray(m["ycoords"], float).ravel()
        kc = np.asarray(m["kcoords"], float).ravel()
        con = np.asarray(m.get("connected", np.ones(n)), float).ravel().astype(bool)
        if len(xc) != n:
            raise ValueError(f"chanMap.mat has {len(xc)} channels, XML says {n}")
        source = "chanMap.mat"
        if spk_chans:
            xml_con = np.array([c in spk_chans for c in range(n)])
            if not np.array_equal(xml_con, con):
                diff = np.where(xml_con != con)[0].tolist()
                log(f"    NOTE: chanMap.mat 'connected' differs from XML spike groups on channels {diff}; "
                    f"using XML spike groups (wrapper convention)", logfile)
                con = xml_con
    else:
        layout = layout or xml["layout"]
        xc, yc, kc = np.zeros(n), np.zeros(n), np.zeros(n)
        for a, grp in enumerate(anat, start=1):
            x, y = _layout_coords(len(grp), layout)
            off = a * 50 if layout == "neurogrid" else ((a - 1) * 200 if layout == "twohundred" else a * 200)
            xc[grp], yc[grp] = x + off, y
            kc[grp] = (a - 1) // 4 + 1 if layout == "neurogrid" else a
        con = np.array([c in spk_chans for c in range(n)]) if spk_chans else np.ones(n, bool)
        con &= kc > 0
        scipy.io.savemat(cm_path, {
            "chanMap": np.arange(1, n + 1), "chanMap0ind": np.arange(n), "connected": con.astype(float)[:, None],
            "xcoords": xc, "ycoords": yc, "kcoords": kc})
        source = f"generated ({layout}) -> chanMap.mat"

    idx = np.where(con)[0]
    probe = {"chanMap": idx.astype(np.int32), "xc": xc[idx].astype(np.float32),
             "yc": yc[idx].astype(np.float32), "kcoords": kc[idx].astype(np.float32), "n_chan": len(idx)}
    full = {"xc": xc, "yc": yc, "kcoords": kc, "connected": con, "source": source}
    return full, probe


# =============================================================================
# Settings (KilosortConfiguration equivalent)
# =============================================================================
def kilosort_configuration(xml, probe, overrides=None):
    fs = xml["fs"]
    yc, xc, kc = probe["yc"], probe["xc"], probe["kcoords"]
    dy, dx = [], []
    for k in np.unique(kc):
        s = kc == k
        dy += np.diff(np.unique(yc[s])).tolist()
        dx += np.diff(np.unique(xc[s])).tolist()
    settings = {
        "n_chan_bin": xml["n_channels"],
        "fs": fs,
        "batch_size": 60000,
        "nblocks": 1,
        "Th_universal": 9,
        "Th_learned": 8,
        "nt": int(round(0.002 * fs)) | 1,               # ~2 ms, odd
        "dmin": float(np.median(dy)) if dy else None,
        "dminx": float(np.median(dx)) if dx else 32.0,
        "x_centers": int(len(np.unique(kc))),
        "whitening_range": int(min(32, probe["n_chan"])),
    }
    if overrides:
        settings.update(overrides)
    return {k: v for k, v in settings.items() if v is not None}


# =============================================================================
# Sessions
# =============================================================================
def _neuroscope_session(basepath, basename, layout, logfile):
    """The original path: <basename>.dat + <basename>.xml, int16, NeuroScope."""
    dat = basepath / f"{basename}.dat"
    xml_path = basepath / f"{basename}.xml"
    for p in (dat, xml_path):
        if not p.exists():
            raise FileNotFoundError(f"missing {p}")
    xml = load_xml(xml_path)
    size = dat.stat().st_size
    n_ch = xml["n_channels"]
    if size % (2 * n_ch):
        raise ValueError(f"{dat.name} size {size} is not a multiple of {n_ch} ch x 2 bytes")
    full, probe = create_channel_map(basepath, xml, layout, logfile)
    return Session(basename=basename, fmt="neuroscope", n_channels=n_ch, fs=xml["fs"],
                   dtype="int16", n_samples=size // (2 * n_ch), probe=probe, full=full,
                   dat_path=dat, source_path=basepath, xml_path=xml_path)


def open_session(basepath, basename=None, fmt=None, stream=None, layout=None, logfile=None):
    """Describe a session in any supported format. See session_readers.py."""
    basepath = Path(basepath).resolve()
    basename = basename or (basepath.stem if basepath.is_file() else basepath.name)
    if not _READERS:
        raise ImportError(
            f"session_readers.py could not be imported ({_READERS_ERR}); only the "
            f"NeuroScope .dat + .xml format is available.")
    fmt = fmt or detect_format(basepath)
    if fmt == "neuroscope":
        return _neuroscope_session(basepath, basename, layout, logfile)
    return read_with_spikeinterface(basepath, fmt, stream, basename)


# =============================================================================
# Main wrapper
# =============================================================================
def pick_device(torch, name="auto", gpu_id=0):
    """auto: NVIDIA CUDA if present, else Apple Silicon MPS, else CPU."""
    if name == "auto":
        if torch.cuda.is_available():
            return torch.device(f"cuda:{gpu_id}")
        mps = getattr(getattr(torch, "backends", None), "mps", None)
        if mps is not None and mps.is_available():
            return torch.device("mps")
        return torch.device("cpu")
    if name == "cuda":
        return torch.device(f"cuda:{gpu_id}")
    return torch.device(name)


# =============================================================================
# (wrapper)
# =============================================================================
def kilosort_wrapper(basepath, basename=None, ssd_path=None, create_subdirectory=True,
                     perform_auto_cluster=True, export_neurosuite=False, config=None,
                     gpu_id=0, layout=None, dry_run=False, device_name="auto",
                     fmt=None, stream=None):
    basepath = Path(basepath).resolve()
    basename = basename or (basepath.stem if basepath.is_file() else basepath.name)
    out_parent = basepath.parent if basepath.is_file() else basepath
    logfile = out_parent / "kilosort_wrapper.log"
    log(f"=== KilosortWrapper4: {basepath}", logfile)

    S = open_session(basepath, basename, fmt, stream, layout, logfile)
    size = S.dat_path.stat().st_size if S.dat_path is not None else \
        S.n_samples * S.n_channels * np.dtype(S.dtype).itemsize
    probe, full, xml = S.probe, S.full, {"fs": S.fs, "n_channels": S.n_channels}

    overrides = json.loads(Path(config).read_text()) if config else None
    settings = kilosort_configuration(xml, probe, overrides)
    log(f"    {S.describe()} | channel map: {full['source']} | "
        f"{probe['n_chan']}/{S.n_channels} channels, {settings['x_centers']} shank(s)", logfile)
    if S.stream:
        log(f"    stream: {S.stream}", logfile)
    for n in S.notes:
        log(f"    NOTE: {n}", logfile)
    log(f"    settings: {settings}", logfile)
    if dry_run:
        return None

    savepath = out_parent / time.strftime("Kilosort_%Y-%m-%d_%H%M%S") if create_subdirectory else out_parent
    savepath.mkdir(exist_ok=True)
    if S.xml_path is not None:
        shutil.copy2(S.xml_path, savepath / S.xml_path.name)

    # --- optional SSD copy (only possible for a flat file) -----------------
    sort_dat, ssd_copy = S.dat_path, None
    if ssd_path and S.dat_path is not None:
        ssd = Path(ssd_path)
        ssd.mkdir(parents=True, exist_ok=True)
        if shutil.disk_usage(ssd).free > size * 1.1:
            ssd_copy = ssd / S.dat_path.name
            log(f"    copying {S.dat_path.name} to SSD {ssd_copy} ...", logfile)
            shutil.copyfile(S.dat_path, ssd_copy)
            sort_dat = ssd_copy
        else:
            log("    Not sufficient space on SSD drive. Sorting from the original location instead", logfile)
    elif ssd_path:
        log("    --ssd ignored: this format is streamed, there is no flat file to copy", logfile)

    import torch
    from kilosort import run_kilosort
    device = pick_device(torch, device_name, gpu_id)
    log(f"    device: {device}", logfile)
    if str(device).startswith("cpu"):
        log("    WARNING: no GPU (CUDA or Apple MPS) in use - running on CPU (very slow)", logfile)

    meta = {"basepath": str(basepath), "basename": basename, "format": S.fmt,
            "stream": S.stream, "streamed": S.streamed,
            "dat_path": str(S.dat_path) if S.dat_path is not None else None,
            "xml_path": str(S.xml_path) if S.xml_path is not None else None,
            "settings": settings, "chanmap_source": full["source"],
            "probe": {k: (v.tolist() if hasattr(v, "tolist") else v) for k, v in probe.items()},
            "started": time.strftime("%Y-%m-%d %H:%M:%S")}
    (savepath / WRAPPER_JSON).write_text(json.dumps(meta, indent=1))

    t0 = time.time()
    try:
        run_kilosort(settings=settings, probe=probe,
                     filename=(sort_dat if sort_dat is not None else S.source_path),
                     results_dir=savepath, data_dtype=S.dtype, device=device,
                     file_object=S.file_object)
    finally:
        if ssd_copy is not None and ssd_copy.exists():
            ssd_copy.unlink()

    if S.dat_path is not None:
        _fix_params_py(savepath, S.dat_path)
    meta["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    (savepath / WRAPPER_JSON).write_text(json.dumps(meta, indent=1))
    n_clu = len(np.unique(np.load(savepath / "spike_clusters.npy")))
    log(f"    Kilosort4 done in {(time.time()-t0)/60:.1f} min: {n_clu} clusters -> {savepath}", logfile)

    if perform_auto_cluster:
        phy_auto_clustering(savepath, logfile=logfile)
    if export_neurosuite:
        kilosort_to_neurosuite(savepath, logfile=logfile)
    log("    Kilosort wrapper finished", logfile)
    return savepath


def _fix_params_py(savepath, dat):
    """Point params.py at the .dat with a RELATIVE path (e.g. '../2026_04_09_ks.dat'), so the
    results still open in Phy after the session folder is moved or copied to another computer.
    Falls back to an absolute path when no relative path exists (e.g. different Windows drives)."""
    p = Path(savepath) / "params.py"
    if not p.exists():
        return
    try:
        rel = Path(os.path.relpath(Path(dat).resolve(), Path(savepath).resolve())).as_posix()
        new_line = f"dat_path = r'{rel}'"
    except ValueError:
        new_line = f"dat_path = r'{Path(dat).resolve()}'"
    txt = p.read_text()
    txt = re.sub(r"^dat_path\s*=.*$", lambda m: new_line, txt, flags=re.M)
    p.write_text(txt)


def relink_params(root, logfile=None):
    """Rewrite dat_path in every Kilosort_*/params.py under root to the relative '../<session>.dat'
    (use after moving sorted data to another computer or drive)."""
    n = 0
    for params in sorted(Path(root).rglob("params.py")):
        res = params.parent
        if not res.name.startswith("Kilosort_"):
            continue
        dat = res.parent / f"{res.parent.name}.dat"
        if not dat.exists():
            log(f"    skipped {res}: {dat.name} not found next to it", logfile)
            continue
        _fix_params_py(res, dat)
        n += 1
        log(f"    relinked {res}", logfile)
    log(f"{n} results folder(s) relinked", logfile)


def _load_meta(savepath):
    return json.loads((Path(savepath) / WRAPPER_JSON).read_text())


def _cluster_templates(savepath):
    """Template (nt x nchan) for every cluster in spike_clusters.npy (handles Phy-curated output)."""
    st = np.load(savepath / "spike_times.npy").ravel().astype(np.int64)
    clu = np.load(savepath / "spike_clusters.npy").ravel()
    tpl_idx = np.load(savepath / "spike_templates.npy").ravel()
    templates = np.load(savepath / "templates.npy")
    ids = np.unique(clu)
    tmpl = {}
    for c in ids:
        t = tpl_idx[clu == c]
        tmpl[c] = templates[np.bincount(t).argmax()]
    return st, clu, ids, tmpl


# =============================================================================
# PhyAutoClustering equivalent
# =============================================================================
def phy_auto_clustering(savepath, r_thres=0.7, mpr_thres=2.0, rog_thres=0.33, min_spikes=100,
                        t_ref_ms=1.5, logfile=None):
    """Label clusters noise / mua / good and write cluster_group.tsv (read by Phy).
       noise: n < min_spikes, or waveform nearly identical on all channels of its shank
              (meanR >= r_thres and maxPwRatio < mpr_thres) -> e.g. stimulation / movement artifacts
       mua:   fraction of ACG counts inside +-t_ref_ms relative to baseline > rog_thres
       good:  everything else"""
    savepath = Path(savepath)
    meta = _load_meta(savepath)
    fs = meta["settings"]["fs"]
    kc = np.asarray(meta["probe"]["kcoords"])
    st, clu, ids, tmpl = _cluster_templates(savepath)
    t_sec = st / fs

    # back up previous labels
    bak = savepath / time.strftime("PhyAutoClustering_%Y-%m-%d_%H%M%S")
    bak.mkdir()
    for f in ("cluster_group.tsv", "spike_clusters.npy"):
        if (savepath / f).exists():
            shutil.copy2(savepath / f, bak / f)

    rows, counts = [], {"noise": 0, "mua": 0, "good": 0}
    order = np.argsort(clu, kind="stable")
    bounds = np.searchsorted(clu[order], ids)
    bounds = np.append(bounds, len(clu))
    for j, c in enumerate(ids):
        ts = np.sort(t_sec[order[bounds[j]:bounds[j + 1]]])
        n = len(ts)
        w = tmpl[c]                                           # nt x nchan
        ptp = w.max(0) - w.min(0)
        peak_ch = int(ptp.argmax())
        sh = kc == kc[peak_ch]
        ws = w[:, sh]
        amp = np.abs(ws[np.abs(w[:, peak_ch]).argmax()])      # per-channel |amplitude| at peak time
        max_pw_ratio = float(amp.max() / (amp.mean() + 1e-12))
        good_ch = ws.std(0) > 1e-6
        if good_ch.sum() > 1:
            r = np.corrcoef(ws[:, good_ch].T)
            mean_r = float(r[np.triu_indices_from(r, 1)].mean())
        else:
            mean_r = 0.0
        # ACG: pairs within refractory window vs baseline 10-50 ms (rates per ms)
        ref = np.searchsorted(ts, ts + t_ref_ms / 1000, "right") - np.arange(n) - 1
        b1 = np.searchsorted(ts, ts + 0.010, "right")
        b2 = np.searchsorted(ts, ts + 0.050, "right")
        base_rate = (b2 - b1).sum() / 40.0
        fract_rogue = float(ref.sum() / t_ref_ms / base_rate) if base_rate > 0 else 0.0

        if n < min_spikes or (mean_r >= r_thres and max_pw_ratio < mpr_thres):
            lab = "noise"
        elif fract_rogue > rog_thres:
            lab = "mua"
        else:
            lab = "good"
        counts[lab] += 1
        rows.append([int(c), lab, n, round(mean_r, 3), round(max_pw_ratio, 2), round(fract_rogue, 3), int(kc[peak_ch])])

    with open(savepath / "cluster_group.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["cluster_id", "group"])
        w.writerows([r[:2] for r in rows])
    with open(bak / "autoclustering_metrics.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(["cluster_id", "group", "n_spikes", "meanR", "maxPwRatio", "fractRogue", "shank"])
        w.writerows(rows)
    log(f"    PhyAutoClustering: {counts['good']} good, {counts['mua']} mua, {counts['noise']} noise "
        f"(metrics in {bak.name})", logfile)


# =============================================================================
# Kilosort2Neurosuite equivalent
# =============================================================================
def kilosort_to_neurosuite(savepath, chunk=20000, n_pca_fit=20000, logfile=None):
    """Write <basename>.res/.clu/.fet/.spk.<g> per XML spike group into savepath.
       Klusters cluster id = Phy cluster id + 2 (0/1 are reserved for artifact/noise in Klusters);
       clusters labelled 'noise' in cluster_group.tsv are written as 1."""
    savepath = Path(savepath)
    meta = _load_meta(savepath)
    xml_path = Path(meta["xml_path"])
    if not xml_path.exists():                      # data moved to another computer / drive
        xml_path = savepath / f"{meta['basename']}.xml"
    xml = load_xml(xml_path)
    basename, n_ch = meta["basename"], xml["n_channels"]
    chan_map = np.asarray(meta["probe"]["chanMap"])
    dat_path = Path(meta["dat_path"])
    if not dat_path.exists():
        dat_path = savepath.parent / f"{meta['basename']}.dat"
    data = np.memmap(dat_path, dtype=np.int16, mode="r").reshape(-1, n_ch)
    n_tot = data.shape[0]
    sb, sa = xml["peak_sample"], xml["n_samples"] - xml["peak_sample"]
    offs = np.arange(-sb, sa)

    st, clu, ids, tmpl = _cluster_templates(savepath)
    noise = set()
    gfile = savepath / "cluster_group.tsv"
    if gfile.exists():
        with open(gfile) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("group") == "noise":
                    noise.add(int(r["cluster_id"]))

    # cluster -> spike group via the file channel with the largest template amplitude
    grp_of_chan = {c: g for g, chans in enumerate(xml["spk_groups"], start=1) for c in chans}
    clu_grp = {}
    for c in ids:
        w = tmpl[c]
        fch = int(chan_map[int((w.max(0) - w.min(0)).argmax())])
        clu_grp[c] = grp_of_chan.get(fch, 0)
    lut = np.zeros(int(clu.max()) + 1, dtype=int)
    for c, g in clu_grp.items():
        lut[c] = g
    spike_grp = lut[clu]

    orig = savepath / "OriginalClus"
    orig.mkdir(exist_ok=True)
    for g, chans in enumerate(xml["spk_groups"], start=1):
        sel = np.where(spike_grp == g)[0]
        if len(sel) == 0:
            continue
        sel = sel[np.argsort(st[sel], kind="stable")]
        times, cl = st[sel], clu[sel]
        kl = np.where(np.isin(cl, list(noise)), 1, cl + 2)
        chans = np.asarray(chans)
        nc = len(chans)

        def waves(t):
            idx = np.clip(t[:, None] + offs[None, :], 0, n_tot - 1)
            w = data[idx.ravel()][:, chans].reshape(len(t), len(offs), nc).astype(np.float32)
            w -= np.median(w, axis=1, keepdims=True)
            bad = (t - sb < 0) | (t + sa > n_tot)
            w[bad] = 0
            return w                                           # n x samples x channels

        # PCA basis per channel (3 PCs) from a subsample
        rng = np.random.default_rng(0)
        fit = waves(np.sort(rng.choice(times, min(n_pca_fit, len(times)), replace=False)))
        pcs = []
        for k in range(nc):
            x = fit[:, :, k] - fit[:, :, k].mean(0)
            _, _, vt = np.linalg.svd(x, full_matrices=False)
            pcs.append(vt[:3].T)                               # samples x 3
        pcs = np.stack(pcs)                                    # nc x samples x 3
        n_feat = 3 * nc + 1 + nc + 1

        stem = savepath / basename
        with open(f"{stem}.res.{g}", "w") as fres, open(f"{stem}.clu.{g}", "w") as fclu, \
             open(f"{stem}.fet.{g}", "w") as ffet, open(f"{stem}.spk.{g}", "wb") as fspk:
            fclu.write(f"{len(np.unique(kl))}\n")
            ffet.write(f"{n_feat}\n")
            for i0 in range(0, len(times), chunk):
                t = times[i0:i0 + chunk]
                w = waves(t)
                np.clip(w, -32768, 32767).astype(np.int16).tofile(fspk)   # channel-fastest
                feats = np.einsum("nsc,csp->ncp", w, pcs).reshape(len(t), -1)
                power = np.sqrt((w ** 2).mean(axis=(1, 2)))[:, None]
                rng_ = (w.max(1) - w.min(1))
                fet = np.hstack([feats, power, rng_]).round().astype(np.int64)
                fet = np.hstack([fet, t[:, None]])
                np.savetxt(ffet, fet, fmt="%d", delimiter=" ")
                np.savetxt(fres, t, fmt="%d")
                np.savetxt(fclu, kl[i0:i0 + chunk], fmt="%d")
        shutil.copy2(f"{stem}.clu.{g}", orig / f"{basename}.clu.{g}")
        log(f"    Neurosuite: group {g}: {len(times)} spikes, {len(np.unique(kl))} clusters", logfile)


# =============================================================================
# CLI
# =============================================================================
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


def find_sessions(root, fmt=None):
    """Sortable sessions up to 2 levels below root.

    Without --format: folders holding <name>.dat and <name>.xml (NeuroScope),
    as before. With --format: folders that `detect_format` recognises as that
    format, so --all works for SpikeGLX, Open Ephys, Plexon and the rest.
    """
    root = Path(root)
    dirs = [root] + [p for p in root.glob("*") if p.is_dir()] \
                  + [p for p in root.glob("*/*") if p.is_dir()]
    out = []
    if fmt in (None, "neuroscope"):
        for d in dirs:
            if (d / f"{d.name}.dat").exists() and (d / f"{d.name}.xml").exists():
                out.append(d)
        if fmt == "neuroscope" or out:
            return sorted(set(out))
    if not _READERS:
        return sorted(set(out))
    for d in dirs:
        try:
            if detect_format(d) == (fmt or detect_format(d)):
                out.append(d)
        except (ValueError, FileNotFoundError):
            continue
    # Single files (Plexon .plx, Intan .rhd) sitting directly under root
    if fmt not in (None, "neuroscope"):
        for f in sorted(root.glob("*")):
            if f.is_file():
                try:
                    if detect_format(f) == fmt:
                        out.append(f)
                except (ValueError, FileNotFoundError):
                    continue
    # Don't descend into our own results folders
    out = [d for d in out if not d.name.startswith("Kilosort_")]
    return sorted(set(out))


def already_sorted(d):
    return any((p / "spike_times.npy").exists() for p in d.glob("Kilosort_*")) or (d / "spike_times.npy").exists()


def main():
    ap = argparse.ArgumentParser(description="Kilosort4 wrapper (port of brendonw1/KilosortWrapper)")
    ap.add_argument("basepaths", nargs="*", help="session folders (default: current folder)")
    ap.add_argument("--basename", help="default: folder name")
    ap.add_argument("--root", help="with --all: search this folder for sessions")
    ap.add_argument("--all", action="store_true", help="sort every session under --root not yet sorted")
    ap.add_argument("--force", action="store_true", help="with --all: re-sort sessions that already have results")
    ap.add_argument("--ssd", help="fast disk folder to copy the .dat to while sorting")
    ap.add_argument("--no-subdir", action="store_true", help="write results into the session folder itself")
    ap.add_argument("--no-autocluster", action="store_true")
    ap.add_argument("--neurosuite", action="store_true", help="also export .res/.clu/.fet/.spk for Klusters")
    ap.add_argument("--config", help="JSON file with Kilosort4 setting overrides")
    ap.add_argument("--layout", choices=["staggered", "poly3", "poly5", "twohundred", "neurogrid"],
                    help="probe layout when no chanMap.mat exists (default: from XML notes, else staggered)")
    ap.add_argument("--gpu", type=int, default=0, help="CUDA GPU index")
    ap.add_argument("--device", default="auto", choices=["auto", "cuda", "mps", "cpu"],
                    help="auto = CUDA if present, else Apple Silicon (mps), else CPU")
    ap.add_argument("--format", dest="fmt", default=None,
                    help="recording format; default: detected from the files. One of: "
                         "neuroscope, spikeglx, openephys, intan, plexon, neuralynx, "
                         "blackrock, nwb, mearec")
    ap.add_argument("--stream", default=None,
                    help="which stream to sort for formats that have several "
                         "(e.g. imec0.ap, or the amplifier stream); default: the wideband one")
    ap.add_argument("--dry-run", action="store_true", help="check files and print settings only")
    ap.add_argument("--autocluster-only", metavar="RESULTS_DIR")
    ap.add_argument("--neurosuite-only", metavar="RESULTS_DIR")
    ap.add_argument("--relink", metavar="DIR",
                    help="after moving data: point every Kilosort_*/params.py under DIR to ../<session>.dat")
    a = ap.parse_args()
    if not a.dry_run:
        keep_awake("sorting")

    if a.autocluster_only:
        phy_auto_clustering(a.autocluster_only)
        return
    if a.neurosuite_only:
        kilosort_to_neurosuite(a.neurosuite_only)
        return
    if a.relink:
        relink_params(a.relink)
        return

    if a.all:
        if not a.root:
            ap.error("--all needs --root")
        sessions = [d for d in find_sessions(a.root, a.fmt)
                    if a.force or not already_sorted(d)]
    else:
        sessions = [Path(p) for p in a.basepaths] or [Path.cwd()]
    print(f"{len(sessions)} session(s) to process")

    status = {}
    for d in sessions:
        try:
            kilosort_wrapper(d, a.basename, a.ssd, not a.no_subdir, not a.no_autocluster,
                             a.neurosuite, a.config, a.gpu, a.layout, a.dry_run, a.device,
                             fmt=a.fmt, stream=a.stream)
            status[str(d)] = "dry-run" if a.dry_run else "ok"
        except Exception as e:
            print(f"FAILED {d}: {e}\n{traceback.format_exc()}")
            status[str(d)] = "FAILED"
    print("\nSummary:")
    for d, s in status.items():
        print(f"  {s:8s} {d}")
    sys.exit(1 if "FAILED" in status.values() else 0)


if __name__ == "__main__":
    main()
