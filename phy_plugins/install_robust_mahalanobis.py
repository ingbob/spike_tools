r"""
install_robust_mahalanobis.py - install the RobustMahalanobisDetection Phy plugin (alt+shift+r).

  1. copies robust_mahalanobis.py (same folder as this script) to  %USERPROFILE%\.phy\plugins\
  2. adds 'RobustMahalanobisDetection' to c.TemplateGUI.plugins in %USERPROFILE%\.phy\phy_config.py
     (backup saved as phy_config.py.bak_<time>; StableMahalanobisDetection and other plugins are kept)
  3. checks that scikit-learn imports in this environment

Usage, from this folder:
  Windows:  conda activate phy2  &&  python phy_plugins\install_robust_mahalanobis.py
  macOS:    uv tool run --from phy python phy_plugins/install_robust_mahalanobis.py
Undo: delete %USERPROFILE%\.phy\plugins\robust_mahalanobis.py and restore the .bak config.
"""
import re
import shutil
import time
from pathlib import Path

NAME = "RobustMahalanobisDetection"


def main():
    src = Path(__file__).resolve().parent / "robust_mahalanobis.py"
    if not src.exists():
        raise SystemExit(f"Not found: {src}")
    phy = Path.home() / ".phy"
    plugins = phy / "plugins"
    plugins.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, plugins / src.name)
    print(f"Copied plugin -> {plugins / src.name}")

    cfg = phy / "phy_config.py"
    if cfg.exists():
        text = cfg.read_text(encoding="utf-8")
        bak = cfg.with_name(f"phy_config.py.bak_{time.strftime('%Y%m%d_%H%M%S')}")
        shutil.copy2(cfg, bak)
        print(f"Backup of config -> {bak}")
    else:
        text = "from phy import IPlugin\n\nc = get_config()\n"
        print(f"No config found, creating {cfg}")

    changed = False
    if "c.Plugins.dirs" not in text:
        text += "\n# Plugin directories\nc.Plugins.dirs = [r'~/.phy/plugins/']\n"
        changed = True
    if re.search(r"['\"]" + NAME + r"['\"]", text):
        print(f"{NAME} is already listed in {cfg.name}")
    else:
        m = re.search(r"c\.TemplateGUI\.plugins\s*=\s*\[", text)
        if m:                                             # insert as first entry of the existing list
            text = text[:m.end()] + f"\n    '{NAME}'," + text[m.end():]
        else:
            text += f"\n# Configure GUI plugins\nc.TemplateGUI.plugins = [\n    '{NAME}',\n]\n"
        changed = True
        print(f"Added '{NAME}' to c.TemplateGUI.plugins")
    if changed:
        cfg.write_text(text, encoding="utf-8")
        print(f"Saved {cfg}")

    try:
        import sklearn
        print(f"scikit-learn {sklearn.__version__} OK")
    except ImportError:
        print("scikit-learn is missing in this environment: run  pip install scikit-learn")

    print("\nDone. Restart Phy, select one cluster and press alt+shift+r.")


if __name__ == "__main__":
    main()
