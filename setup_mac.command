#!/bin/bash
# Double-click to set up the spike_tools on THIS Mac.
#
# How this Mac differs from the lab PC (see README.md, macOS section):
#   * The Kilosort4 conda env is called `ks4`, not `kilosort`.
#   * There is NO `phy2` conda env. phy 2.1.0 is installed as an isolated
#     `uv` tool (~/.local/share/uv/tools/phy), so anything that must import
#     phy runs through `uv tool run --from phy python`.
#   * autocurate_phy.py does not import phy at all (only numpy + scipy), so
#     all three commands live in `ks4`.
#
# Safe to re-run.
set -u
cd "$(dirname "$0")"
export PATH="$HOME/.local/bin:$PATH"

KS_ENV="ks4"
CONDA_SH="/opt/anaconda3/etc/profile.d/conda.sh"

echo "=== spike_tools setup for Apple Silicon ==="
echo

# ---------------------------------------------------------------- 1. ks4 tools
if [ ! -f "$CONDA_SH" ]; then
    echo "Could not find conda at $CONDA_SH -- edit CONDA_SH in this script."
    exit 1
fi
source "$CONDA_SH"
conda activate "$KS_ENV" || { echo "Could not activate env '$KS_ENV'."; exit 1; }

echo "--- installing kswrapper, unitqc, autocurate into '$KS_ENV' ---"
python install_tools.py kswrapper unitqc autocurate || {
    echo; echo "FAILED. Output above."; exit 1; }

# --------------------------------------------------- 2. phy plugin + GL fix
if ! command -v uv >/dev/null 2>&1; then
    echo; echo "uv not found, skipping the phy steps. Install phy first."
    exit 1
fi

echo
echo "--- installing the WaveformLineSplit plugin into ~/.phy ---"
# Run with phy's own python so the installer's `import phy` check passes and
# it sees the real phy version.
uv tool run --from phy python phy_waveform_split/install.py || {
    echo "FAILED installing the plugin."; }

echo
echo "--- installing the RobustMahalanobisDetection plugin into ~/.phy ---"
uv tool run --from phy python phy_plugins/install_robust_mahalanobis.py || {
    echo "FAILED installing the robust Mahalanobis plugin."; }

echo
echo "--- patching phy for PyOpenGL (blank views) ---"
# phy 2.1.0 ships PyOpenGL 3.1.10 and phy/plot/gloo still calls .decode() on
# shader variable names, which 3.1.9+ returns as numpy arrays -> every plot
# draws blank. This patches the installed phy; re-run after `uv tool upgrade phy`.
uv tool run --from phy python phy_waveform_split/fix_blank_views.py || {
    echo "Patch step reported a problem -- see above."; }

# ---------------------------------------------------------------- 3. verify
echo
echo "--- verifying ---"
for c in kswrapper unitqc autocurate; do
    if command -v "$c" >/dev/null 2>&1; then
        printf "  ok      %s  (%s)\n" "$c" "$(command -v $c)"
    else
        printf "  MISSING %s\n" "$c"
    fi
done
printf "  phy     %s\n" "$(phy --version 2>&1 | head -1)"
echo
echo "  ~/.phy/plugins:"
ls "$HOME/.phy/plugins"/*.py 2>/dev/null | while read -r f; do
    printf "    %s\n" "$(basename "$f")"
done

cat <<'TXT'

--- a typical day on this Mac ---

  conda activate ks4
  kswrapper /path/to/2026_09_11_ks              # sort one session
  kswrapper --root /path/to/G3_data --all       # sort everything unsorted
  autocurate --root /path/to/G3_data --dry-run  # report only
  autocurate --root /path/to/G3_data
  unitqc --root /path/to/G3_data                # -> <root>/_qc/

  cd /path/to/2026_09_11_ks/Kilosort_<time>
  phy template-gui params.py                    # phy needs no conda env

Copy sessions to the internal SSD before sorting: reading from the USB drive
was measured ~25x slower end to end.

=== finished. Leave this window open to read the output. ===
TXT
