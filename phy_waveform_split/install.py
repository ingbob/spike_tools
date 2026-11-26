"""Install the WaveformLineSplit plugin into the Phy 2 setup of the current user.

    python install.py                 install (or update) the plugin
    python install.py --uninstall     remove it again
    python install.py --phy-dir DIR   use another Phy settings folder (default: ~/.phy)

What it does:
  1. copies waveform_line_split.py into <phy-dir>/plugins/
  2. adds 'WaveformLineSplit' to c.TemplateGUI.plugins in <phy-dir>/phy_config.py
     (creates the file if there is none; the previous file is kept as phy_config.py.bak)
Run it with the Python of the environment where Phy is installed (conda activate <env>).
"""
import argparse
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PLUGIN_FILE = "waveform_line_split.py"
PLUGIN_NAME = "WaveformLineSplit"

NEW_CONFIG = """# Phy configuration file (created by the WaveformLineSplit installer)
from phy import IPlugin

c = get_config()
c.Plugins.dirs = [r'~/.phy/plugins/']
c.TemplateGUI.plugins = ['{name}']
"""


def check_phy():
    try:
        import phy
        print(f"Phy found: version {getattr(phy, '__version__', '?')} in {Path(phy.__file__).parent}")
        return True
    except Exception:
        print("WARNING: Phy is not importable from this Python. Activate the environment where Phy is "
              "installed (e.g. 'conda activate phy2') and run this again.")
        return False


def add_to_config(cfg: Path):
    if not cfg.exists():
        cfg.write_text(NEW_CONFIG.format(name=PLUGIN_NAME))
        print(f"Created {cfg}")
        return
    text = cfg.read_text()
    if re.search(rf"['\"]{PLUGIN_NAME}['\"]", text):
        print(f"{cfg.name} already lists {PLUGIN_NAME}")
        return
    shutil.copy2(cfg, cfg.with_name(cfg.name + ".bak"))
    m = re.search(r"c\.TemplateGUI\.plugins\s*=\s*\[", text)
    if m:
        text = text[:m.end()] + f"\n    '{PLUGIN_NAME}'," + text[m.end():]
    else:
        if "get_config()" not in text:
            text += "\nc = get_config()\n"
        text += f"\nc.TemplateGUI.plugins = ['{PLUGIN_NAME}']\n"
    if "c.Plugins.dirs" not in text:
        text += "\nc.Plugins.dirs = [r'~/.phy/plugins/']\n"
    cfg.write_text(text)
    print(f"Added {PLUGIN_NAME} to {cfg} (previous version: {cfg.name}.bak)")


def remove_from_config(cfg: Path):
    if not cfg.exists():
        return
    text = cfg.read_text()
    new = re.sub(rf"\n?[ \t]*['\"]{PLUGIN_NAME}['\"][ \t]*,?", "", text)
    if new != text:
        shutil.copy2(cfg, cfg.with_name(cfg.name + ".bak"))
        cfg.write_text(new)
        print(f"Removed {PLUGIN_NAME} from {cfg} (previous version: {cfg.name}.bak)")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--phy-dir", default=str(Path.home() / ".phy"))
    ap.add_argument("--uninstall", action="store_true")
    a = ap.parse_args()

    phy_dir = Path(a.phy_dir).expanduser()
    plugins = phy_dir / "plugins"
    cfg = phy_dir / "phy_config.py"

    if a.uninstall:
        target = plugins / PLUGIN_FILE
        if target.exists():
            target.unlink()
            print(f"Deleted {target}")
        remove_from_config(cfg)
        print("Uninstalled. Restart Phy.")
        return

    check_phy()
    plugins.mkdir(parents=True, exist_ok=True)
    shutil.copy2(HERE / PLUGIN_FILE, plugins / PLUGIN_FILE)
    print(f"Copied {PLUGIN_FILE} to {plugins}")
    add_to_config(cfg)
    print("Done. Restart Phy; in the waveform view use Shift+click to draw, K to split.")


if __name__ == "__main__":
    sys.exit(main())
