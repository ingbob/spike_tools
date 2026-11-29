# Spike-sorting tools: Kilosort4 wrapper, auto-curation, QC, Phy split plugin

Works on Windows and macOS (Apple Silicon or Intel), each tool installed into its own conda environment.

| Tool | Command | Environment | What it does |
|---|---|---|---|
| `kilosort_wrapper.py` | `kswrapper` | Kilosort4 | Sorts sessions (`<name>.dat` + `<name>.xml`); settings from XML + chanMap.mat; good/mua/noise labels |
| `unit_yield_snr.py` | `unitqc` | Kilosort4 | Units per day and spike-band SNR; CSVs + plot |
| `autocurate_phy.py` | `autocurate` | Phy 2 | Merges Kilosort duplicates, removes outlier spikes, relabels |
| `phy_waveform_split/` | Phy plugin | Phy 2 | Split clusters by drawing a line / polygon in the waveform view |
| `phy_plugins/` | Phy plugins | Phy 2 | `RobustMahalanobisDetection` (alt+shift+r): MCD outlier split that artifacts cannot skew. `ClusterLabelColumn`: live, sortable good/mua/noise column in the cluster list |
| `matlab/ce_process_ks.m` | MATLAB function | MATLAB + CellExplorer | Loads a sorted day into CellExplorer correctly |
| `session_readers.py` | — | — | Readers for SpikeGLX, Open Ephys, Intan, Plexon etc. (used by `kswrapper`); run it directly to inspect a session |
| `test_session_readers.py` | `python test_session_readers.py` | `ks4` | Self-test: format detection, the SpikeInterface adapter, and the NeuroScope path |
| `WORKFLOW.md` | — | — | Worked example: one day start to finish, with the gotchas met on the Mac |
| `setup_mac.command` | double-click | — | One-shot setup on the Apple Silicon Mac (installs all three commands, the plugin and the GL patch) |
| `CLAUDE.md` | — | — | Project context for continuing this work with Claude (attach it or open this folder) |

## Credits and prior work

This repository stands on other people's work, and most of it is a port or reimplementation rather
than something new:

- **`kilosort_wrapper.py` is a Python/Kilosort4 port of
  [brendonw1/KilosortWrapper](https://github.com/brendonw1/KilosortWrapper)** (MATLAB), by Brendon
  Watson and contributors. The settings derivation from a NeuroScope XML, the channel-map layouts
  (staggered / poly3 / poly5 / twohundred / neurogrid), the `Kilosort_<timestamp>` output
  convention and the PhyAutoClustering label rules all come from there.
- **`autocurate_phy.py` implements the algorithms of
  [petersenpeter/phy2-plugins](https://github.com/petersenpeter/phy2-plugins)** outside Phy —
  chiefly `StableMahalanobisDetection`. Those plugins are by **Peter Petersen** (original phy1
  versions), **Thomas Hainmueller** (phy2 compatibility) and **Mingze Dou** (the newer
  implementations), and ask to be cited:
  [![DOI](https://zenodo.org/badge/126424002.svg)](https://zenodo.org/badge/latestdoi/126424002)
- **[Kilosort4](https://github.com/MouseLand/Kilosort)** (Marius Pachitariu, Shashwat Sridhar,
  Carsen Stringer and contributors, MouseLand) does the sorting. GPLv3. This repository calls it;
  it does not include it.
- **[phy](https://github.com/cortex-lab/phy)** (Cyrille Rossant and the Cortex Lab) is the curation
  GUI the output is written for.
- **[CellExplorer](https://github.com/petersen-lab/CellExplorer)** (Peter Petersen, Buzsáki lab) is
  what `matlab/ce_process_ks.m` feeds.

**Licensing note.** At the time of writing, neither `brendonw1/KilosortWrapper` nor
`petersenpeter/phy2-plugins` carries a license file, which by default means all rights reserved.
If you intend to redistribute or build on this repository, check with those authors first. This is
not legal advice.

## Install

> **On the Apple Silicon Mac, double-click `setup_mac.command` instead** -- the environment layout
> there is different (no `phy2` env; `autocurate` lives in `ks4`). See
> [macOS / Apple Silicon notes](#macos--apple-silicon-notes). The instructions below describe the
> lab PC.

Open **Terminal** (macOS) or **Anaconda Prompt** (Windows) and go to this folder:

```
cd /path/to/spike_tools
```

**1. Kilosort4 environment** (use your environment's name):

```
conda activate kilosort
python install_tools.py kswrapper unitqc
kswrapper -h
```

**2. Phy 2 environment:**

```
conda activate phy2
python install_tools.py autocurate
python phy_waveform_split/install.py
python phy_plugins/install_robust_mahalanobis.py
autocurate -h
```

Then restart Phy. The waveform-split plugin is registered next to any plugins you already have
(Petersen's included). `phy_waveform_split/README.md` explains how to use it.

`install_tools.py` copies each script into the active environment (`bin/` on macOS, `Scripts\` on
Windows) and adds a launcher, so the command works from any folder once that environment is active.
Re-run it to update. Remove a tool with `python install_tools.py --uninstall <tool>`, and the plugin
with `python phy_waveform_split/install.py --uninstall`.

## Typical day

```
conda activate kilosort
kswrapper /Volumes/Data/recordings/2026_09_11_ks          # one session
kswrapper --root /Volumes/Data/recordings --all --dry-run  # what would be sorted
kswrapper --root /Volumes/Data/recordings --all            # sort everything not yet sorted

conda activate phy2
autocurate --root /Volumes/Data/recordings --dry-run
autocurate --root /Volumes/Data/recordings
cd /Volumes/Data/recordings/2026_09_11_ks/Kilosort_<time>
phy template-gui params.py

conda activate kilosort
unitqc --root /Volumes/Data/recordings          # -> <root>/_qc/units.csv, days.csv, yield_snr.png
```

Every tool has `-h` for all options.

## Recording formats

`kswrapper` reads its own convention natively and everything else through SpikeInterface:

| Format | Files | How it reads | Dependency |
|---|---|---|---|
| NeuroScope (this pipeline) | `<name>.dat` + `<name>.xml` | direct, int16 | none |
| SpikeGLX / Neuropixels | `*.ap.bin` + `*.ap.meta` | direct (flat file) | SpikeInterface |
| Open Ephys | `structure.oebin` + `continuous.dat` | direct when flat, else streamed | SpikeInterface |
| Intan | `.rhd` / `.rhs` | streamed | SpikeInterface |
| Plexon | `.plx` / `.pl2` | streamed | SpikeInterface |
| Neuralynx, Blackrock, NWB, MEArec | — | streamed | SpikeInterface |

```
conda activate ks4
pip install spikeinterface          # once, for anything but NeuroScope
```

The format is detected from the files; `--format` forces it and `--stream` picks one of several
streams (`imec0.ap`, an amplifier stream, ...). Geometry comes from the format's own metadata --
the SpikeGLX meta, the Open Ephys settings, or an attached probe file -- so no `chanMap.mat` is
needed outside the NeuroScope path.

**Direct vs streamed.** When a recording is one plain binary file whose size is exactly
samples x channels x itemsize, the path is handed to Kilosort: nothing is copied, `params.py` keeps
a working `dat_path`, and phy can draw raw traces. Otherwise the recording is passed as Kilosort's
`file_object` and read lazily through SpikeInterface -- still no copy, but phy has no flat file to
read, so its trace view is unavailable and `--ssd` has nothing to stage. The log says which applies.

Check what the readers make of a session without sorting anything:

```
python session_readers.py /path/to/session
python session_readers.py /path/to/run_g0 --format spikeglx --stream imec0.ap
kswrapper /path/to/session --dry-run
```

`--all` works for any format: `kswrapper --root <dir> --all --format spikeglx`. Without `--format`
it looks for NeuroScope sessions as before.

## macOS / Apple Silicon notes

**Setup on this Mac: double-click `setup_mac.command`.** It installs all three commands into
`ks4`, adds the waveform-split plugin to `~/.phy`, applies the PyOpenGL patch, and verifies.
What it does, if you prefer to do it by hand, is below.

This Mac is laid out differently from the lab PC:

| | Lab PC | This Mac |
|---|---|---|
| Kilosort4 env | conda `kilosort` | conda **`ks4`** |
| Phy | conda `phy2` | **no conda env** -- phy 2.1.0 as an isolated `uv` tool |
| `kswrapper`, `unitqc` | `kilosort` env | `ks4` env |
| `autocurate` | `phy2` env | **`ks4` env** (see below) |

- **`autocurate` belongs in `ks4` here.** `autocurate_phy.py` never imports phy -- it needs only
  numpy and scipy and edits the Phy folder's `.npy`/`.tsv` files directly. So there is no reason to
  keep a second environment on this Mac just for it:

  ```
  conda activate ks4
  python install_tools.py kswrapper unitqc autocurate
  ```

- **phy is a `uv` tool, not a conda env.** The command is `~/.local/bin/phy` (so `~/.local/bin` must
  be on your PATH -- `uv tool update-shell` does that) and its environment is
  `~/.local/share/uv/tools/phy/`. `phy template-gui params.py` works from any shell, with no env
  activated. Anything that must *import* phy runs through phy's own python:

  ```
  uv tool run --from phy python phy_waveform_split/install.py
  uv tool run --from phy python phy_plugins/install_robust_mahalanobis.py
  uv tool run --from phy python phy_waveform_split/fix_blank_views.py
  ```

- **Blank views: yes, the patch is needed here.** phy 2.1.0 pulls in PyOpenGL 3.1.10, and
  `phy/plot/gloo/program.py` still calls `.decode()` on shader variable names (lines 443 and 526),
  which 3.1.9+ returns as numpy arrays. Run `fix_blank_views.py` with phy's python as above.
  **Re-run it after every `uv tool upgrade phy`**, which replaces the patched files.
- **Qt:** phy 2.1.0 ships PyQt5 5.15.11 (not Qt6), with qtpy 2.4.3 on top.
- **Petersen's phy2-plugins** are installed in `~/.phy/plugins/` with three changes needed on this
  setup: only `SplitShortISI_v2.py` is used (both files declare the same class name), `recluster.py`
  uses the standard library's `TemporaryDirectory` instead of copying `tempdir.py` into phy's package
  directory, and the matplotlib Qt backend import is binding-agnostic. The legacy KlustaKwik
  `Recluster` is commented out in `phy_config.py`: the repository only ships `klustakwik.exe`
  (Windows). `ReclusterUMAP` (alt+k) replaces it. Dependencies (pandas, scipy, scikit-learn,
  umap-learn, seaborn, six, matplotlib) are installed inside phy's tool environment, since conda
  packages are not visible to it.
- **GPU:** `kswrapper` picks the device automatically: CUDA if present, otherwise Apple Silicon
  (`mps`), otherwise CPU. The log shows which. Force one with `--device mps` or `--device cpu`.
  Confirmed working against the Apple Silicon Kilosort4 port in `../Kilosort`
  (branch `apple-silicon-mps`): on a 15-minute 136-channel session it reproduced the same
  recording's CUDA sort -- identical unit count, spike counts under 1% apart.
- **Check your external drive's throughput before blaming the sorter.** One session sorted about
  **25x slower** from a USB drive (~15.8 s vs ~0.63 s per batch) because the drive was reading at
  roughly 1 MB/s -- which turned out to be a bad cable, not the drive: with a good one the same
  drive reads at 601 MB/s and writes at 284 MB/s, fast enough to sort directly from it. A quick
  test, before copying 67 GB around:

  ```
  dd if=/Volumes/<drive>/<some>.dat of=/dev/null bs=1M count=500
  ```

  Under ~50 MB/s, stage on the internal SSD (`kswrapper --ssd <dir>`) or fix the connection.
  The GPU itself is ~3x slower than the lab PC's CUDA card.
- **Sleep:** while `kswrapper`, `autocurate` or `unitqc` runs, the Mac is kept awake with
  `caffeinate` (released when the run ends). Closing a MacBook's lid still sleeps it unless it is on
  power with an external display. Leave the lid open for long batches.
- **Paths:** external drives are under `/Volumes/<drive name>/`. Quote paths with spaces.

### Will this run on any other Apple Silicon Mac?

Yes, with four conditions. Nothing in this repo is tied to one machine, but:

1. **The Kilosort4 Apple Silicon port is the one piece not in this repo.** It exists only in the
   `ks4` env of the current Mac (and wherever its source lives). A new Mac needs *that port*
   installed, not stock Kilosort4 — stock either refuses the `mps` device or falls back to CPU.
   Until the port sits in its own git repo, it is the single point of failure for moving machines.
2. **macOS and torch versions.** The GPU path (`mps`) needs macOS 13+ in practice and a recent
   PyTorch. Any M1-M4 chip qualifies. The wrapper falls back to CPU rather than failing, so check
   the `device:` line in `kilosort_wrapper.log` on the first sort — `cpu` means something is wrong.
3. **Unified memory is the practical limit, not the chip.** The GPU shares system RAM: 8 GB
   machines struggle or OOM on multi-hour recordings; 16 GB is a workable floor, 32 GB comfortable.
   Speed scales with GPU core count (base vs Pro/Max/Ultra).
4. **Replay the environment recipe; nothing transfers by itself.** On a fresh Mac, in order:
   conda + a `ks4` env with python, torch (MPS build) and the Kilosort4 port; `pip install
   spikeinterface`; phy as a `uv` tool as above; clone this repo; edit `CONDA_SH` (and the env
   name, if different) in `setup_mac.command`; double-click it. The gotchas already solved
   (PyOpenGL patch, plugin shortcuts, scikit-learn in phy's env) are all re-applied by the script.

## Moving sorted data between computers

New sorts write `dat_path = '../<session>.dat'` (relative) into `params.py`, so a session folder
can be copied to another computer and still open in Phy. For sessions sorted with an older version,
the path is absolute (for example `D:\...`). Fix them once on the new computer:

```
conda activate kilosort
kswrapper --relink /Volumes/Data/recordings
```

This points every `Kilosort_*/params.py` under that folder to the `.dat` next to it. `autocurate`
and `unitqc` don't need it. The Klusters export (`--neurosuite-only`) also finds moved data by itself.

## Session folder

```
2026_04_09_ks/
    2026_04_09_ks.dat     int16 recording
    2026_04_09_ks.xml     NeuroScope parameters: channels, sampling rate, groups (spike groups = channels to sort)
    chanMap.mat           probe geometry (recommended)
    recording_boundaries.csv   optional: where each original recording starts (CellExplorer epochs)
```

`config_example.json` shows how to override Kilosort4 settings: `kswrapper <folder> --config file.json`.
