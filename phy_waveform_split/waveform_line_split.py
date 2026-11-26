"""Phy2 plugin: split a cluster by drawing a line or a polygon in the Waveform View.

How to use (Waveform View, cluster(s) selected, waveforms shown as individual traces):
  * Shift + left click   add a point. Two or more points make a LINE: every spike whose
                         waveform crosses the line is selected.
  * Click again on the first point (Shift + left click near it) to close the shape into a
    POLYGON: every spike whose waveform enters the polygon is selected.
  * Shift + right click  clear the drawing.
  * K (Phy's normal split)   splits the selected spikes into a new cluster.

All points must be in the same channel box (the box of the first click). The test uses ALL
spikes of the displayed cluster(s), not only the ~100 drawn traces: their waveforms on that
channel are read from the .dat and filtered exactly as Phy displays them (median removed,
same high-pass filter), so large clusters can take some seconds; progress shows in the console.

Installation: put this file in ~/.phy/plugins and add 'WaveformLineSplit' to
c.TemplateGUI.plugins in ~/.phy/phy_config.py.
"""

import logging

import numpy as np
from phy import IPlugin, connect

logger = logging.getLogger('phy')

CLOSE_DIST = 0.08      # in box units (box spans -1..1): click this close to the first point closes it
CHUNK = 5000           # spikes read from the raw data at a time


# --------------------------------------------------------------------------------------------
# Geometry (pure numpy)
# --------------------------------------------------------------------------------------------

def _cross2(ax, ay, bx, by):
    return ax * by - ay * bx


def segments_cross(X, Y, P):
    """Which traces cross a polyline.

    X : (n_samples,) or (n, n_samples) x coordinates of the traces
    Y : (n, n_samples) y coordinates
    P : (m, 2) polyline vertices (m >= 2)
    Returns a boolean array (n,).
    """
    X = np.broadcast_to(X, Y.shape)
    ax, ay = X[:, :-1], Y[:, :-1]
    bx, by = X[:, 1:], Y[:, 1:]
    out = np.zeros(Y.shape[0], dtype=bool)
    for (px, py), (qx, qy) in zip(P[:-1], P[1:]):
        d1 = _cross2(qx - px, qy - py, ax - px, ay - py)
        d2 = _cross2(qx - px, qy - py, bx - px, by - py)
        d3 = _cross2(bx - ax, by - ay, px - ax, py - ay)
        d4 = _cross2(bx - ax, by - ay, qx - ax, qy - ay)
        hit = (d1 * d2 <= 0) & (d3 * d4 <= 0)
        # ignore degenerate collinear zero-length cases
        hit &= ~((d1 == 0) & (d2 == 0) & (d3 == 0) & (d4 == 0))
        out |= hit.any(axis=1)
    return out


def points_in_polygon(x, y, poly):
    """Even-odd rule. x, y: arrays of the same shape; poly: (m, 2) open vertex list."""
    inside = np.zeros(np.shape(x), dtype=bool)
    n = len(poly)
    for i in range(n):
        x1, y1 = poly[i]
        x2, y2 = poly[(i + 1) % n]
        cond = (y1 > y) != (y2 > y)
        with np.errstate(divide='ignore', invalid='ignore'):
            xi = (x2 - x1) * (y - y1) / (y2 - y1) + x1
        inside ^= cond & (x < xi)
    return inside


def traces_selected(X, Y, P, closed):
    """Traces crossing the polyline P, or (closed=True) entering the polygon P."""
    if not closed:
        return segments_cross(X, Y, P)
    Xb = np.broadcast_to(X, Y.shape)
    inside = points_in_polygon(Xb, Y, P).any(axis=1)
    edges = np.vstack([P, P[:1]])
    return inside | segments_cross(X, Y, edges)


# --------------------------------------------------------------------------------------------
# Drawing tool attached to one WaveformView
# --------------------------------------------------------------------------------------------

class _WaveformSplitTool:
    def __init__(self, view, controller):
        self.view = view
        self.controller = controller
        self.points = []
        self.box = None
        self.closed = False
        self.visual = None

    # ---- coordinates -------------------------------------------------------------------
    def _box_geometry(self):
        boxed = self.view.canvas.boxed
        ls = np.asarray(boxed._layout_scaling, dtype=float)
        centers = np.asarray(boxed.box_pos, dtype=float) * ls
        half = np.asarray(boxed.box_size, dtype=float) * np.asarray(boxed._box_scaling, dtype=float)
        return centers, half

    def _to_box(self, mouse_pos, box=None):
        """Mouse position -> (box index, position inside the box in -1..1 units)."""
        ndc = np.asarray(self.view.canvas.window_to_ndc(mouse_pos), dtype=float).ravel()[:2]
        centers, half = self._box_geometry()
        if box is None:
            d = np.abs((ndc - centers) / half).max(axis=1)     # 1 = on the box border
            box = int(np.argmin(d))
        local = (ndc - centers[box]) / half
        return box, local

    # ---- feedback visual ----------------------------------------------------------------
    def _ensure_visual(self):
        if self.visual is None:
            from phy.plot.visuals import LineVisual
            self.visual = LineVisual()
            self.view.canvas.add_visual(self.visual, clearable=False)

    def _redraw(self):
        self._ensure_visual()
        P = np.array(self.points, dtype=float)
        if len(P) == 0:
            seg = np.zeros((1, 4))
            box = 0
            color = (0, 0, 0, 0)
        else:
            if len(P) == 1:
                d = 0.03
                seg = np.array([[P[0, 0] - d, P[0, 1], P[0, 0] + d, P[0, 1]],
                                [P[0, 0], P[0, 1] - d, P[0, 0], P[0, 1] + d]])
            else:
                Q = np.vstack([P, P[:1]]) if self.closed else P
                seg = np.c_[Q[:-1], Q[1:]]
            box = self.box
            color = (1.0, 0.15, 0.15, 1.0)
        self.visual.set_data(pos=seg, color=color, data_bounds=[-1, -1, 1, 1])
        self.visual.set_box_index(np.full(self.visual.n_vertices, box, dtype=np.float32))
        self.view.canvas.update()

    def clear(self):
        self.points, self.box, self.closed = [], None, False
        if self.visual is not None:
            self._redraw()

    # ---- mouse --------------------------------------------------------------------------
    def on_mouse_click(self, e):
        if tuple(e.modifiers) != ('Shift',):
            return
        if e.button == 'Right':
            self.clear()
            return
        if e.button != 'Left' or not self.view.cluster_ids:
            return
        if self.closed:                       # a new shape after a closed one
            self.clear()
        box, local = self._to_box(e.pos, self.box)
        if self.box is None:
            self.box = box
            # make this the active split selection (clears the feature-view lasso)
            if getattr(self.view, 'gui', None) is not None:
                from phylib.utils import emit
                emit('split_selection_activated', self.view)
        if len(self.points) >= 3 and np.hypot(*(local - self.points[0])) < CLOSE_DIST:
            self.closed = True
        else:
            self.points.append(tuple(local))
        self._redraw()
        ch = self.view.channel_ids[self.box] if self.box < len(self.view.channel_ids) else '?'
        shape = 'polygon' if self.closed else ('line' if len(self.points) >= 2 else 'point')
        logger.info('Waveform split: %s with %d points on channel %s (press K to split).',
                    shape, len(self.points), ch)

    # ---- selection ----------------------------------------------------------------------
    def selected_spikes(self):
        P = np.array(self.points, dtype=float)
        if len(P) < 2 or (self.closed and len(P) < 3) or self.box is None:
            return np.array([], dtype=np.int64)
        view, c = self.view, self.controller
        channel_id = view.channel_ids[self.box]
        bunchs = list(getattr(view, '_displayed_bunchs', ()) or ())
        if not bunchs:
            return np.array([], dtype=np.int64)
        db = view.data_bounds
        M = float(db[3]) if db is not None else 1.0
        from phy.cluster.views.waveform import _overlap_transform
        n_s = int(c.model.n_samples_waveforms)
        t = np.linspace(-1.0, 1.0, n_s)
        spc = c.supervisor.clustering.spikes_per_cluster
        out = []
        for i, (cid, b) in enumerate(zip(view.cluster_ids, bunchs)):
            if channel_id not in list(b.channel_ids):
                continue
            X = _overlap_transform(t, offset=b.offset, n=b.n_clu, overlap=view.overlap)
            spikes = np.asarray(spc.get(cid, []), dtype=np.int64)
            logger.info('Waveform split: testing %d spikes of cluster %d on channel %d ...',
                        len(spikes), cid, channel_id)
            for j in range(0, len(spikes), CHUNK):
                s = spikes[j:j + CHUNK]
                w = c.model.get_waveforms(s, [channel_id])
                if w is None:
                    logger.warning('Waveform split: no raw data available.')
                    return np.array([], dtype=np.int64)
                w = w - np.median(w, axis=1)[:, np.newaxis, :]
                w = c.raw_data_filter.apply(w, axis=1)[:, :, 0]
                sel = traces_selected(X, w / M, P, self.closed)
                out.append(s[sel])
                if len(spikes) > CHUNK:
                    logger.info('  %d / %d spikes', min(j + CHUNK, len(spikes)), len(spikes))
        sel = np.unique(np.concatenate(out)) if out else np.array([], dtype=np.int64)
        logger.info('Waveform split: %d spikes selected.', len(sel))
        return sel.astype(np.int64)


# --------------------------------------------------------------------------------------------
# Plugin
# --------------------------------------------------------------------------------------------

class WaveformLineSplit(IPlugin):
    def attach_to_controller(self, controller):
        tools = {}

        def setup(view):
            if view in tools:
                return
            tool = _WaveformSplitTool(view, controller)
            tools[view] = tool
            view.canvas.attach_events(tool)
            try:
                view.actions.separator()
                view.actions.add(tool.clear, name='Clear split line', show_shortcut=False)
            except Exception:  # pragma: no cover
                pass

            @connect
            def on_request_split(sender):
                if not tool.points:
                    return np.array([], dtype=np.int64)
                spikes = tool.selected_spikes()
                tool.clear()
                return spikes

            @connect
            def on_split_selection_activated(sender):
                if sender is not view and getattr(sender, 'gui', None) is getattr(view, 'gui', None):
                    tool.clear()

            @connect
            def on_select(sender, cluster_ids=None, **kwargs):
                tool.clear()

            @connect(event='close_view')
            def on_close_view(view_, gui):
                if view_ is view:
                    tools.pop(view, None)

        @connect
        def on_view_attached(view, gui):
            if view.__class__.__name__ == 'WaveformView':
                setup(view)

        @connect
        def on_gui_ready(sender, gui):
            for v in gui.list_views('WaveformView'):
                setup(v)
