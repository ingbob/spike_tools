# Waveform line / polygon split for Phy 2

A Phy 2 plugin that splits clusters from the **waveform view**: draw a line or a polygon across the
waveforms, press **K**, and every spike whose waveform crosses the line (or enters the polygon) moves
into a new cluster.

## Contents

| File | Purpose |
|---|---|
| `waveform_line_split.py` | The plugin itself |
| `install.py` | Installs (or removes) the plugin for the current user |
| `install.bat` | Double-click / command shortcut for `install.py` on Windows |
| `fix_blank_views.py` | Optional fix if Phy's plots are blank (PyOpenGL 3.1.9 bug) |

## Install

1. Open **Anaconda Prompt** (Windows) or **Terminal** (macOS) and activate the environment where Phy 2 is installed:
   ```
   conda activate phy2
   ```
2. Go to this folder (`cd <path to phy_waveform_split>`) and run the installer:
   ```
   python install.py
   ```
   On Windows you can also run `install.bat` from the same prompt.
3. Restart Phy.

The installer copies the plugin into `.phy/plugins` in your home folder (`%USERPROFILE%\.phy` on Windows,
`~/.phy` on macOS) and adds `'WaveformLineSplit'` to `c.TemplateGUI.plugins` in `.phy/phy_config.py`. If there is no config file it creates
one. An existing config is kept as `phy_config.py.bak`. Running it again updates the plugin.
Other plugins in the config are left as they are.

For a Phy settings folder somewhere else: `python install.py --phy-dir "C:\path\to\.phy"`.

**To uninstall:** `python install.py --uninstall`, then restart Phy.

## Use (in the waveform view)

| Action | Result |
|---|---|
| **Shift + left click** | Add a point. Two or more points make a **line**: selects spikes whose waveform crosses it |
| **Shift + left click near the first point** | Closes the shape into a **polygon**: selects spikes whose waveform enters it |
| **Shift + right click** | Clear the drawing (also in the view menu: "Clear split line") |
| **K** | Split: the selected spikes go into a new cluster (Ctrl+Z undoes) |

- Draw inside one channel box. All points belong to the box of the first click.
- Every spike of the selected cluster(s) is tested, not only the traces on screen. Waveforms are read
  from the raw `.dat` and processed as Phy shows them (median removed, same high-pass filter), so big
  clusters take a few seconds. Progress is printed in the prompt window.
- Draw with the individual waveforms shown (press W to switch from mean waveforms or templates).
- Works with several clusters selected and with zoom or box scaling. The drawing clears when the
  cluster selection changes. Starting a drawing clears a feature-view lasso, and the other way round.

## If Phy's plots are blank

If the cluster list works but waveforms, features and correlograms stay empty, and `phy.log` in the
results folder repeats `Exception in paintGL: 'numpy.ndarray' object has no attribute 'decode'`,
the environment has PyOpenGL 3.1.9. In the Phy environment run:

```
python fix_blank_views.py
```

This patches two files in Phy's drawing code and keeps the originals as `*.orig`.
`--undo` restores them. Re-run it after reinstalling or upgrading Phy.

## Requirements

Phy 2 (written for 2.2.0.dev0 with phylib 2.7; other Phy 2 versions with the same waveform view should work), numpy. Raw data must be reachable (the `dat_path`
in `params.py`), as for Phy's own waveform view.
