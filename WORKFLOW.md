# Worked example: sorting one day, start to finish (Apple Silicon Mac)

A complete pass over one recording day, with the commands as you would actually type them.
`README.md` has the full option lists; this is the path through them.

Example session: a 15-minute, 136-channel recording at 20 kHz in a folder named `2026_03_13`
on an external drive.

---

## 0. Once per machine

```bash
# PATH for phy (uv installs it to ~/.local/bin)
uv tool update-shell
echo 'export PATH="$HOME/.local/bin:$PATH"' >> ~/.zshrc
```

Then double-click `setup_mac.command` (installs `kswrapper`, `unitqc`, `autocurate` into `ks4`,
adds the waveform-split plugin, patches phy for PyOpenGL). Check it took:

```bash
conda activate ks4
kswrapper -h && autocurate -h && unitqc -h && phy --version
```

---

## 1. Check the session before committing to a sort

```bash
conda activate ks4
kswrapper "/Volumes/external/recordings/2026_03_13" --dry-run
```

Prints the files it found and the settings it derived from the XML and `chanMap.mat`, and changes
nothing. Confirm these look right:

- `n_chan_bin` 136, `fs` 20000, `nt` 41, `dmin`/`dminx` 20/27, `x_centers` 3, `nblocks` 1
- the device line says `mps`
- 82 channels on 3 shanks (shank 1 and the aux channels are excluded via the XML spike groups)

A session needs `<name>.dat` and `<name>.xml` named after its folder, plus `chanMap.mat`.

---

## 2. Sort

```bash
kswrapper "/Volumes/external/recordings/2026_03_13" --ssd ~/ks_temp
```

**`--ssd` copies the `.dat`** to that folder, sorts from there, and deletes the copy when done. It
needs 1.1x the recording size free -- about 5.4 GB for a 15-minute day, roughly 44 GB for a 2-hour
day, so check with `df -h ~` first.

It is only worth using if the source is genuinely slow. One drive read at ~1 MB/s and made sorting
~25x slower, but that was a bad cable: the same drive with a good cable does 601 MB/s read, where
sorting in place is fine. Measure before deciding:

```bash
dd if=/Volumes/<drive>/<session>/<session>.dat of=/dev/null bs=1M count=500
```

Expect **about 7 minutes** for a 15-minute session on an M4 Pro (the lab PC's CUDA card is ~3x
faster). The Mac is kept awake with `caffeinate` while it runs; leave the lid open.

It writes `Kilosort_<timestamp>/` inside the session folder:

```
Kilosort_2026-11-21_170802/
    params.py                     dat_path is relative, so the folder can be moved
    spike_times.npy, spike_clusters.npy, templates.npy, ...
    cluster_group.tsv             good / mua / noise labels
    kilosort_wrapper.json         every setting used, for the record
    kilosort4.log                 device, timings, per-step resource use
    PhyAutoClustering_<time>/     label backup
```

Useful variants:

```bash
kswrapper .                                      # the current folder
kswrapper "$S" --device cpu                      # force CPU (to compare, or if mps misbehaves)
kswrapper "$S" --config my_settings.json         # override Kilosort4 settings
kswrapper "$S" --neurosuite                      # also export .res/.clu/.fet/.spk for Klusters
kswrapper --root /Volumes/external/recordings --all --dry-run   # what would be sorted
```

---

## 3. Auto-curate

Merges Kilosort duplicates, moves outlier spikes to noise clusters, then relabels. Look first:

```bash
autocurate ~/Desktop/2026_03_13/Kilosort_2026-11-21_170802 --dry-run
```

The dry run reports per cluster and writes nothing. Then for real:

```bash
autocurate ~/Desktop/2026_03_13/Kilosort_2026-11-21_170802
```

It writes `AutoCuration_<time>/` containing the previous `spike_clusters.npy`, `cluster_group.tsv`,
phy's cache, plus two files worth reading:

- `autocuration_report.tsv` — per cluster: spikes, old label, what it merged from, how many
  Mahalanobis outliers were removed, `fractRogue`, new label.
- `merges.tsv` — every candidate pair, its template similarity and cross-correlogram
  contamination, and whether it merged. Rejections say why ("CCG not clean").

Reverse the whole thing with:

```bash
autocurate ~/Desktop/2026_03_13/Kilosort_2026-11-21_170802 --undo
```

The three steps, and the knobs:

| Step | What it does | Default | Knob |
|---|---|---|---|
| merge | template similarity ≥ 0.95 **and** same peak channel **and** clean CCG | on | `--merge-sim`, `--no-merge` |
| Mahalanobis | spikes outside the χ² 99.99 % ellipsoid → a noise cluster | on | `--mahal-p`, `--no-mahal` |
| label | good if refractory contamination ≤ 0.33, else mua; < 100 spikes → noise | on | `--rog-thres`, `--min-spikes` |

`--rog-thres` is the one you are most likely to change: 0.33 ≈ 18 % contamination, 0.2 ≈ 11 %
(Kilosort's own level), 0.1 ≈ 5 %.

**Leave `--isi` off.** The label is computed before any ISI split on purpose: splitting short-ISI
spikes and *then* judging the refractory period is circular, and it was responsible for nearly all
the mua→good upgrades on 04_09 in the old version. With `--isi` the split runs after labelling, as a
review suggestion only.

---

## 4. Curate by hand in phy

```bash
cd ~/Desktop/2026_03_13/Kilosort_2026-11-21_170802
phy template-gui params.py
```

No conda environment needed — phy has its own. Plugin shortcuts:

| Key | Plugin |
|---|---|
| `alt+i` | ISI conflict analysis (several metrics) |
| `alt+x` | Mahalanobis outlier detection, interactive |
| `alt+k` | recluster with UMAP |
| `alt+r` | toggle the 150 Hz high-pass in the views |
| `alt+shift+i` | split short-ISI spikes |
| draw, then `K` | waveform-view line/polygon split |

If the views are blank, the PyOpenGL patch hasn't been applied (or a `uv tool upgrade phy` undid it):

```bash
uv tool run --from phy python ~/Documents/KS4/spike_tools/phy_waveform_split/fix_blank_views.py
```

Add `--debug` to the `phy` command for a full traceback when something errors.

---

## 5. CellExplorer (MATLAB), after curating

In MATLAB, pointing at the **session** folder, not the Kilosort folder:

```matlab
addpath('/Users/roberto/Documents/KS4/spike_tools/matlab')
cell_metrics = ce_process_ks('/Users/roberto/Desktop/2026_03_13')
```

It picks the newest `Kilosort_*` folder holding `spike_times.npy`, writes it into
`session.spikeSorting` itself (CellExplorer's own guesses get this wrong — see `CLAUDE.md`), and
reloads the spikes from phy's current labels. Options: `'labels', {'good','mua'}`,
`'openCellExplorer', false` for batch, `'npyPath', '/path/to/npy-matlab'` if npy-matlab isn't at
`~/Documents/Github/npy-matlab`.

---

## 6. QC across days

```bash
conda activate ks4
unitqc --root /Volumes/external/recordings
```

Writes `<root>/_qc/units.csv`, `days.csv` and `yield_snr.png`: good/mua counts per day, and SNR as
the mean waveform's peak over the noise MAD on the best channel (300–6000 Hz, 12 × 20 s windows).

---

## 7. Many days at once

```bash
# sort everything not yet sorted, staging each recording on the SSD in turn
kswrapper --root /Volumes/external/recordings --all --ssd ~/ks_temp

# then curate them all
autocurate --root /Volumes/external/recordings --dry-run
autocurate --root /Volumes/external/recordings

unitqc --root /Volumes/external/recordings
```

`--all` skips sessions that already have results (`--force` re-sorts them); `autocurate --root`
likewise skips folders already curated (`--force` redoes them). With `--ssd` only one recording is
on the SSD at a time, so 28 days need ~5.4 GB of scratch rather than 137 GB.

---

## Other recording formats

Everything above assumes this pipeline's own `.dat` + `.xml`. For SpikeGLX, Open Ephys, Intan or
Plexon, install the reader layer once:

```bash
conda activate ks4
pip install spikeinterface
```

Then look before sorting — this reports and changes nothing:

```bash
python ~/Documents/KS4/spike_tools/session_readers.py /path/to/run_g0
```

Check the channel count, sample rate, shank count and the x/y ranges, then:

```bash
kswrapper /path/to/run_g0 --dry-run            # settings it derived
kswrapper /path/to/run_g0 --ssd ~/ks_temp      # sort
kswrapper --root /path/to/data --all --format spikeglx
```

`--format` forces the format if detection gets it wrong; `--stream imec0.ap` picks a band when a
recording has several.

Two things to know. SpikeGLX and Open Ephys are read straight from their binary file, so phy's trace
view works and `--ssd` helps. Plexon and Intan are streamed through SpikeInterface: no copy is made,
but `params.py` gets no `dat_path`, so phy cannot show raw traces and `--ssd` does nothing. The log
line says which happened.

**These readers have not yet been run on a real file of any of these formats** — only unit-tested.
Start with `session_readers.py` and `--dry-run`, and expect to report something back.

## Gotchas met on this machine

| Symptom | Cause / fix |
|---|---|
| `zsh: command not found: kswrapper` | `conda activate ks4` first, and `setup_mac.command` must have been run |
| `zsh: command not found: phy` | `~/.local/bin` not on PATH — see step 0. phy needs no conda env |
| `zsh: command not found: activate` | There is no `phy2` env on this Mac; phy is a `uv` tool |
| `permission denied: ce_process_ks.m` | It's MATLAB code; run it inside MATLAB, not the shell |
| Clustering hangs at 0 %, Ctrl+C does nothing | faiss/OpenMP deadlock — fixed in the `apple-silicon-mps` Kilosort; `OMP_NUM_THREADS=1` is a stopgap |
| Sorting crawls (~16 s/batch) | Slow reads from the source. Test with `dd` (above) -- a bad cable did this once; if the drive really is slow, use `--ssd` |
| phy opens but every plot is blank | PyOpenGL patch — step 4 |
| Old sort won't open in phy (Windows path in `params.py`) | `kswrapper --relink /Volumes/external/recordings` |

## One caution on comparing days

Days curated with an older version of `autocurate_phy.py` are not comparable with days curated by
this one. The older report has `mahal_method` and `isi_violations` columns this version doesn't, and
it labelled on a different metric, so the same sort gets a materially different good/mua split (the
Mahalanobis step agrees closely; the labels don't). Settle on one version and re-run the rest before
pooling yields across a dataset.
