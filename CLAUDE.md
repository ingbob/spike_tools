# Context for Claude: Kilosort4 → Phy → CellExplorer pipeline

This file lets a new Claude session pick up this project. If you are Claude: read it fully before
changing anything, and confirm with the user which computer, paths and environments apply now.

## The setup

A spike-sorting pipeline for chronic multi-shank silicon probe recordings, from raw `.dat` to
curated units in CellExplorer. It runs on two kinds of machine:

- **Windows PC with an NVIDIA GPU.** conda envs `kilosort` (Kilosort4) and `phy2`.
- **Mac with Apple Silicon** (developed against an M4 Pro, 24 GB, macOS 26). Set up 2026-11-21:
  - Kilosort4 with Apple Silicon (MPS) support, conda env **`ks4`**. Validated against the PC's
    CUDA sort of the same recording: identical unit count, spike counts <1 % apart, about 3x
    slower than the CUDA card.
  - **Phy 2.1.0 is a `uv` tool, not a conda env** (`~/.local/bin/phy`,
    env `~/.local/share/uv/tools/phy/`). It ships PyQt5 5.15.11 and PyOpenGL 3.1.10, so
    `fix_blank_views.py` IS needed there (re-run after any `uv tool upgrade phy`). Anything that
    imports phy runs via `uv tool run --from phy python <script>`.
  - **`autocurate` is installed in `ks4`**, because `autocurate_phy.py` never imports phy.
  - Petersen's phy2-plugins go in `~/.phy/plugins/`, with the three fixes listed in README.md
    (duplicate `SplitShortISI` class, `tempdir.py` vs stdlib, matplotlib Qt backend). Legacy
    KlustaKwik `Recluster` is left commented out: that repo ships only the Windows binary.
  - A recording read at ~1 MB/s over USB once made sorting ~25x slower, but the cause was a bad
    cable, not the drive: the same drive with a good cable does 601 MB/s read / 284 MB/s write,
    and sorts fine in place. Measure the source (`dd ... bs=1M count=500`) before concluding the
    sorter is slow; `kswrapper --ssd <dir>` stages to fast disk when the source really is slow.
- Curation happens in Phy, analysis in CellExplorer (MATLAB; the pitfalls below are for a 2022
  version).

## Data layout

One folder per recording day, named `<YYYY_MM_DD>_ks`:

```
2026_04_09_ks/
    2026_04_09_ks.dat            concatenated recordings of the day, int16
    2026_04_09_ks.xml            NeuroScope XML (one per probe, copied to each day)
    chanMap.mat                  probe geometry (one per probe, copied to each day)
    recording_boundaries.csv     optional: file, start/end sample and second per original recording
    Kilosort_YYYY-MM-DD_HHMMSS/  kswrapper results (a Phy folder)
        PhyAutoClustering_<time>/   label backups from kswrapper
        AutoCuration_<time>/        backups + autocuration_report.tsv + merges.tsv from autocurate
```

The example probe this was developed against: 4 shanks x 32 channels (2 columns 27 µm apart, 20 µm
vertical pitch, shanks ~300 µm apart), plus 8 aux channels, 136 channels in the file at 20 kHz.
One shank and the aux channels are excluded through the XML spike groups, so 82 channels on 3
shanks are sorted. Kilosort ids follow the file's channel numbers.

Other notes on this style of dataset:

- When per-recording `.dat` files are deleted after concatenation, `recording_boundaries.csv` is the
  only record of where each recording sits in the day's file — keep it.
- Voltage scale: 0.195 µV/bit for Intan headstages. A NeuroScope XML's own
  amplification/range fields are often placeholders. SNR as computed here does not depend on it.

## Tools in this folder (see README.md for full usage, WORKFLOW.md for a worked example)

| File | Command / env | Notes |
|---|---|---|
| `kilosort_wrapper.py` | `kswrapper` / Kilosort env | Python port of brendonw1/KilosortWrapper for KS4. XML + chanMap.mat → settings: `n_chan_bin`, `fs`, `nt`≈2 ms, `dmin`/`dminx` from the geometry, `x_centers` = n shanks, `nblocks` 1, `whitening_range` ≤32. Dead channels = not in an XML spike group. Writes `Kilosort_<time>/`, a relative `dat_path`, `kilosort_wrapper.json`, good/mua/noise labels (PhyAutoClustering rules: noise if <100 spikes or meanR≥0.7 & maxPwRatio<2; mua if refractory ratio>0.33). Device auto: cuda → mps → cpu (`--device`). Options: `--root DIR --all`, `--format`, `--stream`, `--dry-run`, `--force`, `--config json`, `--ssd`, `--neurosuite`, `--autocluster-only`, `--neurosuite-only`, `--relink DIR`. Blocks sleep (Windows API / macOS caffeinate). |
| `session_readers.py` | imported by kswrapper | Format layer added 2026-11-26. NeuroScope stays native in kilosort_wrapper.py; everything else (SpikeGLX, Open Ephys, Intan, Plexon, Neuralynx, Blackrock, NWB) goes through SpikeInterface. `detect_format()` guesses from the files, `--format`/`--stream` override. Flat single-file recordings are handed to Kilosort as a path (no copy, phy traces work); the rest are wrapped in `RecordingArray` and passed as Kilosort's `file_object` (no copy, but no `dat_path`, so no phy traces and `--ssd` is a no-op). Geometry from SpikeInterface channel locations/groups. Needs `pip install spikeinterface`. |
| `autocurate_phy.py` | `autocurate` | Step 0: merge Kilosort duplicates (template similarity ≥0.95 **and** same peak channel **and** clean cross-correlogram ≤0.33). Step 1: Mahalanobis outlier removal (Petersen's StableMahalanobisDetection, chi² 99.99 %) → noise cluster. Step 2: label good if refractory ratio ≤ `--rog-thres` (0.33 ≈ 18 % contamination; 0.2 ≈ 11 %, Kilosort's level; 0.1 ≈ 5 %). Optional `--isi` short-ISI split runs AFTER labelling, only as a review suggestion. Backup + `--undo`. Imports only numpy and scipy — it edits the Phy folder's files directly and never imports phy. |
| `unit_yield_snr.py` | `unitqc` / Kilosort env | Per day: good/mua counts; SNR = abs peak of the mean waveform / (MAD/0.6745) on the best channel, 300–6000 Hz, 12 x 20 s windows. Writes `<root>/_qc/units.csv, days.csv, yield_snr.png`. |
| `phy_waveform_split/` | Phy plugin `WaveformLineSplit` | Waveform view: Shift+click points (line), click near the first point to close it (polygon), Shift+right-click clears, K splits. Tests ALL spikes of the cluster from the raw .dat with Phy's own preprocessing. Not yet confirmed working inside a running Phy. |
| `phy_waveform_split/fix_blank_views.py` | Phy env | Patches `phy/plot/gloo/program.py` + `shader.py` for PyOpenGL ≥3.1.9 (names returned as numpy arrays → `'numpy.ndarray' object has no attribute 'decode'` → every plot blank). Re-run after any Phy reinstall or upgrade. |
| `phy_plugins/robust_mahalanobis.py` | Phy plugin `RobustMahalanobisDetection`, alt+shift+r | MCD (MinCovDet) Mahalanobis outlier split: centre/covariance from the tightest 75 % of spikes, so artifact contamination cannot mask itself (the classic estimator in Alt+X and autocurate can be skewed by it). One prompt: chi-square percentile, default 99.99. Falls back to classic covariance below 10x n_features spikes. Needs scikit-learn in the phy env. Written in a Nov 8 2026 session during the stim-artifact work; shortcut moved from alt+shift+x on Nov 29 because it collided with the legacy Mahalanobis in recluster.py. |
| `phy_plugins/cluster_label_column.py` | Phy plugin `ClusterLabelColumn` | Adds Phy's built-in `group` field as a cluster-table column: sortable (alphabetical = good < mua < noise) and LIVE, because the table already receives `group` on every relabel. Replaces GoodLabelsPlugin's `group_order` metric, which was startup-only and went stale (GoodLabelsPlugin removed from the PC's phy_config on Nov 29; harmless to re-add). Hooks by wrapping `controller._set_supervisor` to append the column before the views are built. |
| `matlab/ce_process_ks.m` | MATLAB | Builds the CellExplorer session explicitly (see the pitfalls below) and runs ProcessCellMetrics. |
| `install_tools.py` | any env | Copies a tool + launcher into the active env (`bin/` or `Scripts\`). |
| `test_session_readers.py` | Kilosort env | 64 checks: format detection, RecordingArray vs numpy indexing, flat-binary size check, NeuroScope path through `--dry-run`. No data, GPU or SpikeInterface needed. |
| `setup_mac.command` | double-click | One-shot setup on the Apple Silicon Mac: installs all three commands into `ks4`, adds the waveform-split plugin, applies the PyOpenGL patch, verifies. |

## Decisions and lessons (keep these)

- **No ISI split before labelling.** An earlier version removed short-ISI spikes and then judged the
  refractory period, which is circular — nearly every mua→good upgrade came only from that. Fixed:
  the label is computed before any ISI split, and the split is off by default.
- **Merging needs more than template similarity.** KS4's `similar_templates` is amplitude-invariant,
  shift-tolerant (±nt samples) and computed on whitened PC templates. Hence the extra
  same-peak-channel and clean-CCG conditions, with the threshold at ≥95 %. Clusters sharing a
  dominant template, a clean CCG and the same peak channel are likely one neuron split in pieces.
- **Keep one version of `autocurate_phy.py` across a dataset.** Two versions in circulation label on
  different metrics (one on refractory contamination, an older one on ISI violations, with different
  report columns) and give materially different good/mua splits on the same sort. Good/mua counts
  are not comparable between them, so settle on one before pooling yields across days.
- **Don't compare `spike_clusters.npy` against a curated run.** Curation rewrites it in place, so a
  curated folder reports more clusters than the sorter produced. `ops['n_units_total']`,
  `templates.npy`'s shape and `cluster_KSLabel.tsv`'s row count all give the sorter's own count.
- **Phy oddities:** blank views (PyOpenGL bug above); Petersen's Alt+X needs `seaborn`; two
  SplitShortISI files declare the same class name and both bound Alt+I (keep only v2, which uses
  Alt+Shift+I). Waveform-view modes rescale independently, so mean vs individual amplitudes are not
  comparable by eye.
- **CellExplorer (2022) pitfalls:** `basenameFromBasepath` takes the FIRST .xml in the folder (a
  per-recording `..._rec01.xml` sorts before `<day>_ks.xml`) and will save a wrong
  `..._rec01.session.mat`. `sessionTemplate` uses `dir('Kilosort_*')`, which on Windows also matches
  `kilosort_wrapper.log`, and cannot cope with more than one match. Once a `<basename>.session.mat`
  has been saved without a sorting, later runs reuse it and keep failing. Always pass the basename
  and set `session.spikeSorting{1}` (format 'Phy', relativePath = `Kilosort_...`) yourself, as
  `ce_process_ks.m` does.
- **Long runs on Windows stalled** because of sleep and console QuickEdit. The tools now block both;
  on macOS they hold `caffeinate`.

## Open items / ideas offered but not done

- Confirm the waveform-split plugin inside a running Phy (both platforms).
- **The KS4 Apple Silicon port lives only on the one Mac** (its `ks4` env), not in any repo. Portability to another Mac hinges on it: push the port to its own GitHub repo and link it from WORKFLOW.md. Requirements for any other Apple Silicon Mac: macOS 13+, recent MPS torch, >=16 GB unified memory, then README's 'Will this run on any other Apple Silicon Mac?' checklist.
- **The non-NeuroScope readers have never been run on a real recording.** The logic is unit-tested
  (`test_session_readers.py`) but no SpikeGLX/Plexon/Intan/Open Ephys file has been through them,
  and SpikeInterface was not installed when they were written. First real use should start with
  `python session_readers.py <path>` (reports only), then `kswrapper <path> --dry-run`.
- `dminx` is derived as the median lateral contact distance, which suits the example probe. Kilosort
  recommends 32 µm for Neuropixels 1 and 2, where the derivation would give 16 — check `--dry-run`
  output against Kilosort's guidance before trusting a first Neuropixels sort. `x_centers` has the
  same caveat on a single dense shank.
- `batch_size` is fixed at 60000 **samples** (Kilosort's own default), so its duration varies with
  the sampling rate. `nblocks` is fixed at 1, i.e. rigid drift correction, which suits a probe
  spanning a few hundred µm but not a long shank — override via `--config`.
- Possible: an SNR ≥ 3 filter on the yield plot; yield by shank; stimulation-artifact blanking
  (needs the trigger channel identified among the aux channels).

## Working with the user

Commands are run by the user in a terminal. Give exact copy-paste commands for the active
environment, keep explanations short, and say clearly what was and wasn't tested.
