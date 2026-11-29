"""Phy2 plugin: a live, sortable label column ('group') in the cluster and similarity views.

Phy colors each row by the cluster's label (good / mua / noise) but does not list the label as a
column, so the cluster list cannot be sorted by it. Petersen's GoodLabelsPlugin adds a numeric
'group_order' metric, but it reads the labels loaded at startup and goes stale as soon as a
cluster is relabeled.

This plugin instead appends Phy's built-in 'group' field to the table columns. The table already
receives the new value on every relabel (the same message that recolors the row), so the column
stays current through the whole session. Click the 'group' header to sort; alphabetical order
conveniently gives good < mua < noise, with unlabeled clusters last as empty cells.

Install: copy to ~/.phy/plugins and add 'ClusterLabelColumn' to c.TemplateGUI.plugins in
~/.phy/phy_config.py.
"""
import logging

from phy import IPlugin

logger = logging.getLogger('phy')


class ClusterLabelColumn(IPlugin):
    def attach_to_controller(self, controller):
        def add_column():
            sup = getattr(controller, 'supervisor', None)
            if sup is None:
                return False
            cols = getattr(sup, 'columns', None)
            if isinstance(cols, list) and 'group' not in cols:
                cols.append('group')
                logger.debug("ClusterLabelColumn: 'group' added to the cluster table columns.")
            return True

        # Plugins attach before the Supervisor exists; the column must be in place before the
        # views are built. Wrap the controller's supervisor setup and add it right after.
        if not add_column():
            orig = controller._set_supervisor

            def _set_supervisor(*args, **kwargs):
                out = orig(*args, **kwargs)
                add_column()
                return out

            controller._set_supervisor = _set_supervisor
