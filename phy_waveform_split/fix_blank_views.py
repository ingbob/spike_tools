"""Optional fix: Phy 2 shows empty waveform / feature / correlogram views with PyOpenGL >= 3.1.9.

Symptom: the cluster list works but every plot stays blank, and phy.log in the results
folder repeats  "Exception in paintGL: 'numpy.ndarray' object has no attribute 'decode'".
Cause: PyOpenGL 3.1.9 returns shader variable names as numpy arrays instead of bytes, and
phy/plot/gloo still calls .decode() on them.

    python fix_blank_views.py           patch the Phy installed in the active environment
    python fix_blank_views.py --undo    restore the original files (*.orig)

Safe to run more than once. Re-run after reinstalling or upgrading Phy.
"""
import argparse
import shutil
import sys
from pathlib import Path

HELPER = '''

def _gl_str(value):
    """PyOpenGL >= 3.1.9 returns some names as numpy arrays instead of bytes."""
    if isinstance(value, str):
        return value
    if isinstance(value, (bytes, bytearray)):
        return bytes(value).split(b'\\x00', 1)[0].decode()
    import numpy as _np
    return _np.asarray(value).tobytes().split(b'\\x00', 1)[0].decode()
'''

PATCHES = {
    "program.py": [("name = name.decode()", "name = _gl_str(name)")],
    "shader.py": [("gl.glGetShaderInfoLog(self._handle).decode()",
                   "_gl_str(gl.glGetShaderInfoLog(self._handle))")],
}


def gloo_dir():
    import phy
    return Path(phy.__file__).parent / "plot" / "gloo"


def insert_helper(text):
    lines = text.split("\n")
    last = 0
    for i, line in enumerate(lines[:120]):
        if line.startswith(("import ", "from ")):
            last = i
    lines.insert(last + 1, HELPER)
    return "\n".join(lines)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--undo", action="store_true")
    a = ap.parse_args()
    try:
        d = gloo_dir()
    except Exception:
        print("Phy is not importable here: activate the Phy environment first.")
        return 1

    for name, reps in PATCHES.items():
        f = d / name
        orig = f.with_name(name + ".orig")
        if a.undo:
            if orig.exists():
                shutil.copy2(orig, f)
                print(f"Restored {f}")
            continue
        text = f.read_text()
        if "_gl_str(" in text:
            print(f"{name}: already patched")
            continue
        if not any(old in text for old, _ in reps):
            print(f"{name}: expected code not found (different Phy version?) - left unchanged")
            continue
        shutil.copy2(f, orig)
        for old, new in reps:
            text = text.replace(old, new)
        f.write_text(insert_helper(text))
        print(f"{name}: patched (original saved as {orig.name})")
    print("Done. Restart Phy.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
