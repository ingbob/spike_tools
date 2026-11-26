"""Read a recording session in any supported format and describe it for Kilosort4.

The wrapper's original path (a NeuroScope `<basename>.xml` next to a flat
`<basename>.dat`) is untouched and still handled in kilosort_wrapper.py. This
module adds everything else, through SpikeInterface:

    SpikeGLX / Neuropixels   <run>_tN.imec0.ap.bin + .ap.meta
    Open Ephys               structure.oebin + continuous.dat
    Intan                    .rhd / .rhs
    Plexon                   .plx / .pl2
    NWB, Blackrock, MEArec, Neuralynx, ...   anything SpikeInterface reads

Two ways the data reaches Kilosort:

* **Direct** -- when the recording is one plain binary file whose size matches
  samples x channels x itemsize exactly (SpikeGLX, Open Ephys binary), the file
  path is handed to Kilosort. Nothing is copied, and `params.py` keeps a usable
  `dat_path`, so phy can still draw raw traces.
* **Streamed** -- otherwise (Plexon, Intan, anything compressed or multi-file)
  the recording is wrapped in an array-like object and passed as Kilosort's
  `file_object`. Still no copy, but phy cannot show raw traces, because there is
  no flat file for it to read.

Channel geometry comes from SpikeInterface's probe handling, which reads the
real positions from the SpikeGLX meta, the Open Ephys settings, or an attached
probe file.

Install the dependency with:  pip install spikeinterface
"""
from dataclasses import dataclass, field
from pathlib import Path
import numpy as np

SUPPORTED = ("neuroscope", "spikeglx", "openephys", "intan", "plexon",
             "neuralynx", "blackrock", "nwb", "mearec", "binary")


# =============================================================================
# What a reader returns
# =============================================================================
@dataclass
class Session:
    """Everything the wrapper needs to sort one recording, format-independent."""
    basename: str
    fmt: str
    n_channels: int                 # channels in the file = Kilosort's n_chan_bin
    fs: float
    dtype: str
    n_samples: int
    probe: dict                     # chanMap, xc, yc, kcoords, n_chan
    full: dict                      # xc, yc, kcoords, connected, source
    dat_path: Path = None           # set when Kilosort can read the file directly
    file_object: object = None      # set otherwise; array-like (samples, channels)
    source_path: Path = None        # what the user pointed at
    xml_path: Path = None           # NeuroScope only, copied next to the results
    stream: str = None
    notes: list = field(default_factory=list)

    @property
    def duration_s(self):
        return self.n_samples / self.fs

    @property
    def streamed(self):
        return self.dat_path is None

    def describe(self):
        how = "streamed through SpikeInterface" if self.streamed else f"direct from {self.dat_path.name}"
        return (f"{self.fmt}: {self.n_channels} channels @ {self.fs:.0f} Hz, "
                f"{self.duration_s/3600:.2f} h, {self.dtype}, {how}")


# =============================================================================
# Format detection
# =============================================================================
def detect_format(path):
    """Guess the format of a session folder or file. Returns a name from SUPPORTED."""
    p = Path(path)

    if p.is_file():
        suf = p.suffix.lower()
        if suf in (".plx", ".pl2"):
            return "plexon"
        if suf in (".rhd", ".rhs"):
            return "intan"
        if suf in (".nwb",):
            return "nwb"
        if suf in (".ncs", ".nse"):
            return "neuralynx"
        if suf in (".ns1", ".ns2", ".ns3", ".ns4", ".ns5", ".ns6", ".nev"):
            return "blackrock"
        if p.name.endswith(".ap.bin") or p.name.endswith(".lf.bin"):
            return "spikeglx"
        if suf == ".dat" and (p.with_suffix(".xml")).exists():
            return "neuroscope"
        raise ValueError(f"Cannot tell the format of {p} from its name.")

    if not p.is_dir():
        raise FileNotFoundError(p)

    # NeuroScope first: it is this pipeline's own convention, and a folder can
    # hold both a .dat/.xml pair and leftovers from other systems.
    if (p / f"{p.name}.dat").exists() and (p / f"{p.name}.xml").exists():
        return "neuroscope"
    if any(p.glob("*.ap.meta")) or any(p.glob("*/*.ap.meta")):
        return "spikeglx"
    if (p / "structure.oebin").exists() or any(p.rglob("structure.oebin")):
        return "openephys"
    if any(p.glob("*.xml")) and any(p.glob("Record Node*")):
        return "openephys"            # legacy Open Ephys
    for pat, fmt in ((("*.plx", "*.pl2"), "plexon"),
                     (("*.rhd", "*.rhs"), "intan"),
                     (("*.nwb",), "nwb"),
                     (("*.ncs",), "neuralynx"),
                     (("*.nev", "*.ns5", "*.ns6"), "blackrock")):
        for g in pat:
            if any(p.glob(g)):
                return fmt
    # A lone .dat + .xml not named after the folder
    dats, xmls = list(p.glob("*.dat")), list(p.glob("*.xml"))
    if dats and xmls:
        return "neuroscope"
    raise ValueError(
        f"Cannot tell the format of {p}. Pass --format explicitly "
        f"(one of: {', '.join(SUPPORTED)})."
        )


# =============================================================================
# SpikeInterface adapter: makes a recording look like a numpy memmap
# =============================================================================
class RecordingArray:
    """Array-like view on a SpikeInterface recording, shaped (samples, channels).

    Kilosort's `file_object` contract: `.shape`, `.dtype`, and array-like
    indexing. Kilosort reads whole batches (`[a:b]` or `[a:b, :]`), which maps
    straight onto `get_traces`.
    """

    def __init__(self, recording, segment_index=0):
        self._rec = recording
        self._seg = segment_index
        self._n = int(recording.get_num_frames(segment_index=segment_index))
        self._c = int(recording.get_num_channels())
        self.dtype = np.dtype(recording.get_dtype())
        self.shape = (self._n, self._c)

    def __len__(self):
        return self._n

    def _traces(self, start, stop, channels=None):
        start = max(0, min(int(start), self._n))
        stop = max(start, min(int(stop), self._n))
        tr = self._rec.get_traces(segment_index=self._seg, start_frame=start,
                                  end_frame=stop, return_scaled=False)
        tr = np.asarray(tr)
        if tr.dtype != self.dtype:
            tr = tr.astype(self.dtype, copy=False)
        return tr if channels is None else tr[:, channels]

    def __getitem__(self, item):
        if isinstance(item, tuple):
            rows, cols = (item + (slice(None),))[:2]
        else:
            rows, cols = item, slice(None)

        if isinstance(rows, slice):
            start, stop, step = rows.indices(self._n)
            out = self._traces(start, stop)
            if step != 1:
                out = out[::step]
        elif isinstance(rows, (int, np.integer)):
            r = int(rows) % self._n
            out = self._traces(r, r + 1)[0]
        else:                                     # fancy index: read the span once
            idx = np.asarray(rows)
            if idx.size == 0:
                return np.empty((0, self._c), dtype=self.dtype)
            lo, hi = int(idx.min()), int(idx.max()) + 1
            out = self._traces(lo, hi)[idx - lo]

        if isinstance(cols, slice) and cols == slice(None):
            return out
        return out[..., cols]


# =============================================================================
# SpikeInterface-backed readers
# =============================================================================
def _import_si():
    try:
        import spikeinterface.extractors as se
        return se
    except ImportError as e:
        raise ImportError(
            "This format needs SpikeInterface.\n"
            "    conda activate ks4 && pip install spikeinterface\n"
            f"(import failed: {e})"
            ) from e


def _list_streams(reader, path):
    """Stream ids for readers that have them; empty list if not applicable."""
    try:
        from spikeinterface.extractors import get_neo_streams
        names, ids = get_neo_streams(reader, path)
        return list(ids)
    except Exception:
        return []


def _pick_stream(streams, fmt, wanted=None):
    """Choose the wideband/spiking stream."""
    if not streams:
        return None
    if wanted:
        exact = [s for s in streams if s == wanted]
        if exact:
            return exact[0]
        part = [s for s in streams if wanted in s]
        if part:
            return part[0]
        raise ValueError(f"stream '{wanted}' not found. Available: {streams}")
    if fmt == "spikeglx":
        ap = [s for s in streams if s.endswith(".ap")]
        if ap:
            return sorted(ap)[0]
    # Open Ephys / Intan: the amplifier stream, not AUX / ADC / sync
    for key in ("amplifier", "RHD2000 amplifier", "AP", "continuous"):
        hit = [s for s in streams if key.lower() in s.lower()]
        if hit:
            return sorted(hit)[0]
    return sorted(streams)[0]


def _open_recording(fmt, path, stream=None):
    """Return (recording, stream_id) for a SpikeInterface-supported format."""
    se = _import_si()
    p = Path(path)
    readers = {
        "spikeglx": ("spikeglx", se.read_spikeglx),
        "openephys": ("openephys", se.read_openephys),
        "intan": ("intan", se.read_intan),
        "plexon": ("plexon", getattr(se, "read_plexon2", None) if p.suffix.lower() == ".pl2"
                   else se.read_plexon),
        "neuralynx": ("neuralynx", se.read_neuralynx),
        "blackrock": ("blackrock", se.read_blackrock),
        "nwb": (None, se.read_nwb),
        "mearec": (None, se.read_mearec),
    }
    if fmt not in readers:
        raise ValueError(f"No SpikeInterface reader wired up for '{fmt}'.")
    neo_name, fn = readers[fmt]
    if fn is None:                       # .pl2 on an SI without read_plexon2
        fn = se.read_plexon
    streams = _list_streams(neo_name, str(p)) if neo_name else []
    sid = _pick_stream(streams, fmt, stream)
    try:
        rec = fn(str(p), stream_id=sid) if sid else fn(str(p))
    except TypeError:                    # reader without stream_id
        rec = fn(str(p))
    return rec, sid


def _probe_from_recording(rec, fmt):
    """Build Kilosort's probe dict from the recording's channel positions."""
    n = int(rec.get_num_channels())
    try:
        loc = np.asarray(rec.get_channel_locations(), dtype=np.float64)
    except Exception as e:
        raise ValueError(
            f"{fmt}: SpikeInterface has no channel positions for this recording "
            f"({e}). Attach a probe (probeinterface) or supply chanMap.mat."
            ) from e
    if loc.ndim != 2 or loc.shape[0] != n:
        raise ValueError(f"{fmt}: got {loc.shape} channel positions for {n} channels.")
    xc = loc[:, 0].astype(np.float32)
    # 3D probes: use the long axis as depth.
    yc = loc[:, 1].astype(np.float32) if loc.shape[1] > 1 else np.zeros(n, np.float32)

    groups = None
    for getter in ("get_channel_groups",):
        try:
            groups = np.asarray(getattr(rec, getter)())
            break
        except Exception:
            pass
    if groups is None or groups.shape[0] != n:
        try:
            groups = np.asarray(rec.get_property("group"))
        except Exception:
            groups = None
    if groups is None or groups.size != n:
        groups = np.zeros(n, np.float32)
    kc = np.asarray(groups, dtype=np.float32)

    probe = {"chanMap": np.arange(n, dtype=np.int32), "xc": xc, "yc": yc,
             "kcoords": kc, "n_chan": n}
    full = {"xc": xc, "yc": yc, "kcoords": kc,
            "connected": np.ones(n, bool),
            "source": f"SpikeInterface ({fmt})"}
    return probe, full


def _flat_binary(rec, n_samples, n_channels, dtype):
    """The single plain binary file behind this recording, or None.

    Only returns a path when the file's size is exactly
    samples x channels x itemsize, which rules out headers, compression and
    multi-file recordings -- anything where a byte offset would be wrong.
    """
    cands = []
    for attr in ("file_paths", "file_path"):
        v = getattr(rec, attr, None)
        if v is None:
            continue
        cands += [v] if isinstance(v, (str, Path)) else list(v)
    try:                                   # SpikeGLX / binary extractors
        kw = rec._kwargs
        for key in ("file_paths", "file_path"):
            if key in kw and kw[key]:
                v = kw[key]
                cands += [v] if isinstance(v, (str, Path)) else list(v)
    except Exception:
        pass

    expect = int(n_samples) * int(n_channels) * np.dtype(dtype).itemsize
    seen = set()
    for c in cands:
        p = Path(c)
        if p in seen or not p.is_file():
            continue
        seen.add(p)
        if p.stat().st_size == expect:
            return p
    return None


def read_with_spikeinterface(path, fmt=None, stream=None, basename=None):
    """Open any SpikeInterface-supported recording as a Session."""
    p = Path(path).resolve()
    fmt = fmt or detect_format(p)
    rec, sid = _open_recording(fmt, p, stream)

    if rec.get_num_segments() > 1:
        rec_note = (f"{rec.get_num_segments()} segments found; sorting segment 0 only. "
                    f"Concatenate them first if you want them sorted together.")
    else:
        rec_note = None

    n_channels = int(rec.get_num_channels())
    fs = float(rec.get_sampling_frequency())
    n_samples = int(rec.get_num_frames(segment_index=0))
    dtype = str(np.dtype(rec.get_dtype()))
    probe, full = _probe_from_recording(rec, fmt)

    notes = [] if rec_note is None else [rec_note]
    dat = _flat_binary(rec, n_samples, n_channels, dtype)
    file_object = None
    if dat is None:
        file_object = RecordingArray(rec)
        notes.append("Read through SpikeInterface (no flat file), so params.py has no "
                     "dat_path and phy cannot show raw traces.")

    return Session(
        basename=basename or (p.stem if p.is_file() else p.name),
        fmt=fmt, n_channels=n_channels, fs=fs, dtype=dtype, n_samples=n_samples,
        probe=probe, full=full, dat_path=dat, file_object=file_object,
        source_path=p, stream=sid, notes=notes,
        )


# =============================================================================
# Self-check
# =============================================================================
def main():
    import argparse
    ap = argparse.ArgumentParser(
        description="Report what the readers make of a session, and change nothing.")
    ap.add_argument("path")
    ap.add_argument("--format", default=None, choices=SUPPORTED)
    ap.add_argument("--stream", default=None)
    a = ap.parse_args()

    fmt = a.format or detect_format(a.path)
    print(f"detected format : {fmt}")
    if fmt == "neuroscope":
        print("This is the wrapper's native path; kilosort_wrapper.py handles it directly.")
        return 0
    s = read_with_spikeinterface(a.path, fmt, a.stream)
    print(f"stream          : {s.stream}")
    print(f"describe        : {s.describe()}")
    print(f"probe           : {s.probe['n_chan']} channels, "
          f"{len(np.unique(s.probe['kcoords']))} group(s), source {s.full['source']}")
    print(f"x range         : {s.probe['xc'].min():.1f} .. {s.probe['xc'].max():.1f} um")
    print(f"y range         : {s.probe['yc'].min():.1f} .. {s.probe['yc'].max():.1f} um")
    print(f"dat_path        : {s.dat_path}")
    for n in s.notes:
        print(f"NOTE            : {n}")
    if s.file_object is not None:
        fo = s.file_object
        print(f"file_object     : shape {fo.shape}, dtype {fo.dtype}")
        chunk = fo[0:min(1000, fo.shape[0])]
        print(f"read test       : first {chunk.shape[0]} samples ok, "
              f"shape {chunk.shape}, dtype {chunk.dtype}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
