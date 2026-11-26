"""Install the spike-sorting command-line tools into the ACTIVE conda environment.

    python install_tools.py kswrapper      (in the Kilosort4 environment)  -> command: kswrapper
    python install_tools.py unitqc         (in the Kilosort4 environment)  -> command: unitqc
    python install_tools.py autocurate     (in the Phy 2 environment)      -> command: autocurate
    python install_tools.py --uninstall kswrapper

Works on Windows, macOS (Apple Silicon or Intel) and Linux. The script is copied into the
environment's own folder for programs (Scripts on Windows, bin on macOS/Linux) together with
a small launcher, so the command works from any folder once that environment is activated.
Re-run it to install a newer version.
"""
import argparse
import os
import shutil
import stat
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
# tool -> (main script, companion files installed next to it, modules it needs)
TOOLS = {
    "kswrapper": ("kilosort_wrapper.py", ["session_readers.py"], ["numpy", "scipy", "torch", "kilosort"]),
    "unitqc": ("unit_yield_snr.py", [], ["numpy", "scipy", "matplotlib"]),
    "autocurate": ("autocurate_phy.py", [], ["numpy", "scipy"]),
}


def bin_dir():
    prefix = Path(sys.prefix)
    return prefix / ("Scripts" if os.name == "nt" else "bin")


def check_modules(mods):
    missing = []
    for m in mods:
        try:
            __import__(m)
        except Exception:
            missing.append(m)
    return missing


def install(tool):
    script, extras, mods = TOOLS[tool]
    missing = check_modules(mods)
    if missing:
        print(f"WARNING: this environment ({sys.prefix}) is missing: {', '.join(missing)}.\n"
              f"         Is the right environment active? ({tool} needs {', '.join(mods)})")
    d = bin_dir()
    d.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HERE / script, d / script)
    for extra in extras:
        shutil.copy2(HERE / extra, d / extra)   # modules the script imports (same folder = importable)
    if os.name == "nt":
        launcher = d / f"{tool}.bat"
        launcher.write_text(f'@python "%~dp0{script}" %*\r\n')
    else:
        launcher = d / tool
        launcher.write_text('#!/bin/sh\n'
                            f'exec "$(dirname "$0")/python" "$(dirname "$0")/{script}" "$@"\n')
        launcher.chmod(launcher.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    print(f"Installed '{tool}' -> {launcher}")
    print(f"Check it with:  {tool} -h")


def uninstall(tool):
    script, extras, _ = TOOLS[tool]
    d = bin_dir()
    for f in [d / script, d / f"{tool}.bat", d / tool] + [d / e for e in extras]:
        if f.exists():
            f.unlink()
            print(f"Deleted {f}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("tools", nargs="+", choices=sorted(TOOLS))
    ap.add_argument("--uninstall", action="store_true")
    a = ap.parse_args()
    print(f"Environment: {sys.prefix}")
    for t in a.tools:
        uninstall(t) if a.uninstall else install(t)


if __name__ == "__main__":
    main()
