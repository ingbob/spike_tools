"""Self-test for the format readers and the wrapper's NeuroScope path.

    conda activate ks4
    python test_session_readers.py

Checks, with no recordings and no GPU needed:
  * format detection for NeuroScope, SpikeGLX, Open Ephys, Plexon, Intan
  * RecordingArray (the SpikeInterface -> Kilosort adapter) against the numpy
    array it wraps: every indexing form Kilosort uses must agree exactly
  * the flat-binary check that decides direct reading vs streaming
  * the NeuroScope path end to end as far as --dry-run, on a synthetic session

It does NOT test reading a real SpikeGLX/Plexon/Intan/Open Ephys file; that
needs SpikeInterface and an actual recording. Use
`python session_readers.py <path>` for that.
"""
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import session_readers as sr
import kilosort_wrapper as kw

FAILS = []


def ck(name, cond, extra=''):
    print(('  ok   ' if cond else '  FAIL ') + name + (f'  {extra}' if extra else ''))
    if not cond:
        FAILS.append(name)


def section(t):
    print(f'\n{t}')


def test_detection_and_adapter():


    # ---------- detection ----------
    root = Path(tempfile.mkdtemp())
    def mk(sub, files):
        d = root / sub; d.mkdir(parents=True, exist_ok=True)
        for f in files:
            p = d / f; p.parent.mkdir(parents=True, exist_ok=True); p.write_bytes(b'')
        return d

    print('detect_format:')
    ck('neuroscope', sr.detect_format(mk('2026_03_06', ['2026_03_06.dat','2026_03_06.xml','chanMap.mat'])) == 'neuroscope')
    ck('spikeglx',   sr.detect_format(mk('run_g0', ['run_g0_t0.imec0.ap.bin','run_g0_t0.imec0.ap.meta'])) == 'spikeglx')
    ck('spikeglx nested', sr.detect_format(mk('run2_g0', ['run2_g0_imec0/run2_g0_t0.imec0.ap.meta'])) == 'spikeglx')
    ck('openephys',  sr.detect_format(mk('oe', ['structure.oebin','continuous.dat'])) == 'openephys')
    ck('oe nested',  sr.detect_format(mk('oe2', ['Record Node 101/experiment1/recording1/structure.oebin'])) == 'openephys')
    ck('plexon dir', sr.detect_format(mk('plx', ['session.plx'])) == 'plexon')
    ck('intan dir',  sr.detect_format(mk('rhd', ['rec.rhd'])) == 'intan')
    f = root/'plx'/'session.plx'
    ck('plexon file', sr.detect_format(f) == 'plexon')
    ck('pl2 file',    sr.detect_format(mk('pl2',['x.pl2'])/'x.pl2') == 'plexon')
    ck('apbin file',  sr.detect_format(root/'run_g0'/'run_g0_t0.imec0.ap.bin') == 'spikeglx')
    # neuroscope wins when both present
    ck('neuroscope priority', sr.detect_format(mk('both', ['both.dat','both.xml','extra.plx'])) == 'neuroscope')
    try:
        sr.detect_format(mk('empty', [])); ck('empty raises', False)
    except ValueError: ck('empty raises', True)

    # ---------- RecordingArray ----------
    print('\nRecordingArray (vs the numpy array it wraps):')
    N, C = 5000, 7
    data = (np.random.randn(N, C) * 100).astype(np.int16)

    class FakeRec:
        def get_num_frames(self, segment_index=0): return N
        def get_num_channels(self): return C
        def get_dtype(self): return np.int16
        def get_traces(self, segment_index=0, start_frame=0, end_frame=None, return_scaled=False):
            return data[start_frame:end_frame]

    a = sr.RecordingArray(FakeRec())
    ck('shape', a.shape == (N, C), str(a.shape))
    ck('dtype', a.dtype == np.int16)
    ck('len', len(a) == N)
    ck('full slice', np.array_equal(a[:], data))
    ck('batch slice', np.array_equal(a[100:1000], data[100:1000]))
    ck('slice + colon', np.array_equal(a[100:1000, :], data[100:1000, :]))
    ck('slice + col idx', np.array_equal(a[100:1000, 3], data[100:1000, 3]))
    ck('slice + col slice', np.array_equal(a[0:50, 2:5], data[0:50, 2:5]))
    ck('int row', np.array_equal(a[42], data[42]))
    ck('int row + col', np.array_equal(a[42, 3], data[42, 3]))
    ck('neg int row', np.array_equal(a[-1], data[-1]))
    ck('open end', np.array_equal(a[4900:], data[4900:]))
    ck('open start', np.array_equal(a[:50], data[:50]))
    ck('past end clipped', np.array_equal(a[4990:999999], data[4990:]))
    ck('step slice', np.array_equal(a[0:100:2], data[0:100:2]))
    idx = np.array([5, 9, 1000, 4999])
    ck('fancy rows', np.array_equal(a[idx], data[idx]))
    ck('fancy rows + cols', np.array_equal(a[idx, 1:4], data[idx, 1:4]))
    ck('empty fancy', a[np.array([], dtype=int)].shape == (0, C))
    ck('dtype preserved', a[0:10].dtype == np.int16)

    # ---------- _flat_binary ----------
    print('\n_flat_binary:')
    good = root/'flat.bin'; good.write_bytes(data.tobytes())
    bad  = root/'withheader.bin'; bad.write_bytes(b'HEADER' + data.tobytes())
    class R:
        def __init__(self, p): self.file_paths = [str(p)]
    ck('exact size accepted', sr._flat_binary(R(good), N, C, 'int16') == good)
    ck('header rejected', sr._flat_binary(R(bad), N, C, 'int16') is None)
    ck('wrong chan count rejected', sr._flat_binary(R(good), N, C+1, 'int16') is None)
    ck('no candidates', sr._flat_binary(object(), N, C, 'int16') is None)




def test_neuroscope_path():


    N_CH, FS = 136, 20000.0
    XML = """<?xml version='1.0'?><parameters>
    <acquisitionSystem><nChannels>{n}</nChannels><samplingRate>{fs}</samplingRate><nBits>16</nBits></acquisitionSystem>
    <generalInfo><notes>staggered</notes></generalInfo>
    <anatomicalDescription><channelGroups>{ag}</channelGroups></anatomicalDescription>
    <spikeDetection><channelGroups>{sg}</channelGroups></spikeDetection>
    <neuroscope><spikes><nSamples>41</nSamples><peakSampleIndex>13</peakSampleIndex></spikes></neuroscope>
    </parameters>"""
    def grp(chs): return "<group>" + "".join(f"<channel>{c}</channel>" for c in chs) + "</group>"

    # .resolve(): on macOS tempfile returns /var/... while /var is a symlink to
    # /private/var, and open_session() resolves its argument. Without this the
    # dat_path/xml_path checks compare two spellings of the same file.
    root = Path(tempfile.mkdtemp()).resolve()
    sess = root/'2026_03_06'; sess.mkdir()
    # 3 shanks x 32 channels sorted (shank1 0-31 and aux 128-135 excluded), like the real probe
    shanks = [list(range(32,64)), list(range(64,96)), list(range(96,128))]
    groups = "".join(grp(s) for s in shanks)
    (sess/'2026_03_06.xml').write_text(XML.format(n=N_CH, fs=FS, ag=groups, sg=groups))
    n_samples = 20000*60   # 60 s
    (sess/'2026_03_06.dat').write_bytes(np.zeros((n_samples, N_CH), np.int16).tobytes())

    print('open_session (NeuroScope):')
    S = kw.open_session(sess)
    ck('format', S.fmt=='neuroscope', S.fmt)
    ck('n_channels', S.n_channels==N_CH, str(S.n_channels))
    ck('fs', S.fs==FS)
    ck('dtype', S.dtype=='int16')
    ck('n_samples', S.n_samples==n_samples, str(S.n_samples))
    ck('duration 60s', abs(S.duration_s-60)<1e-6)
    ck('dat_path', S.dat_path==sess/'2026_03_06.dat')
    ck('xml_path', S.xml_path==sess/'2026_03_06.xml')
    ck('not streamed', S.streamed is False)
    ck('probe n_chan 96', S.probe['n_chan']==96, str(S.probe['n_chan']))
    ck('chanMap = sorted channels', S.probe['chanMap'].tolist()==sum(shanks,[]))
    ck('3 shanks', len(np.unique(S.probe['kcoords']))==3)
    ck('describe', 'neuroscope' in S.describe() and '136 channels' in S.describe(), S.describe())

    print('\nsettings (unchanged derivation):')
    st = kw.kilosort_configuration({'fs':S.fs,'n_channels':S.n_channels}, S.probe, None)
    ck('n_chan_bin', st['n_chan_bin']==136)
    ck('nt 41', st['nt']==41, str(st['nt']))
    ck('x_centers 3', st['x_centers']==3)
    ck('nblocks 1', st['nblocks']==1)
    ck('dmin 20', st['dmin']==20.0, str(st['dmin']))
    ck('dminx 40', st['dminx']==40.0, str(st['dminx']))   # staggered layout: +/-20 -> 40 apart
    ck('whitening_range 32', st['whitening_range']==32)

    print('\nkilosort_wrapper dry-run (full path, no torch):')
    try:
        r = kw.kilosort_wrapper(sess, dry_run=True)
        ck('dry run returns None', r is None)
        ck('log written', (sess/'kilosort_wrapper.log').exists())
        txt=(sess/'kilosort_wrapper.log').read_text()
        ck('log mentions format', 'neuroscope' in txt)
        ck('log has settings', 'settings:' in txt)
        ck('no results folder created', not list(sess.glob('Kilosort_*')))
    except Exception as e:
        import traceback; traceback.print_exc(); ck('dry run', False, str(e))

    print('\nerror handling:')
    bad = root/'bad'; bad.mkdir()
    (bad/'bad.xml').write_text(XML.format(n=N_CH,fs=FS,ag=groups,sg=groups))
    (bad/'bad.dat').write_bytes(b'\x00'*(2*N_CH*10+3))     # not a multiple
    try: kw.open_session(bad); ck('bad size raises', False)
    except ValueError as e: ck('bad size raises', 'multiple' in str(e))
    missing = root/'missing'; missing.mkdir()
    try: kw.open_session(missing); ck('missing files raise', False)
    except (FileNotFoundError, ValueError): ck('missing files raise', True)

    print('\nfind_sessions:')
    (root/'2026_03_13').mkdir(); 
    for e in ('dat','xml'): (root/'2026_03_13'/f'2026_03_13.{e}').write_bytes(b'')
    fs_found = kw.find_sessions(root)
    ck('finds both neuroscope sessions', len(fs_found)==3, str([p.name for p in fs_found]))
    ck('excludes Kilosort_ dirs', all(not p.name.startswith('Kilosort_') for p in fs_found))




def main():
    test_detection_and_adapter()
    test_neuroscope_path()
    print()
    if FAILS:
        print(f'{len(FAILS)} FAILED: {FAILS}')
        return 1
    print('ALL PASS')
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
