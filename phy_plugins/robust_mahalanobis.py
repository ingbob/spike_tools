"""
RobustMahalanobisDetection - Phy 2 plugin (companion to Petersen's MahalanobisDetection, which it does not replace).

Shortcut alt+shift+r (one selected cluster). Same idea as the Mahalanobis plugin, but the cluster centre and
covariance come from the Minimum Covariance Determinant (FastMCD + reweighting, scikit-learn MinCovDet) fitted on
the tightest `support` fraction of the spikes, so outliers cannot inflate the covariance (no masking) and one
pass is enough. Spikes whose robust distance exceeds the chi-square quantile you enter (default 99.99 %) are
split off into a new cluster; label it noise yourself.

Steps:
  1. PC features of the cluster's spikes (all PCs x feature channels), flattened; all-zero columns dropped
  2. median / MAD standardisation
  3. MinCovDet(support_fraction=0.75) fitted on up to 1500 random spikes, distances computed for all spikes
  4. clusters with < 10 x n_features spikes fall back to the classic covariance (MCD unstable there)

Install:
  - copy this file to  C:\\Users\\<you>\\.phy\\plugins\\
  - in C:\\Users\\<you>\\.phy\\phy_config.py add 'RobustMahalanobisDetection' to c.TemplateGUI.plugins
  - the phy2 environment needs scikit-learn:  conda activate phy2  &&  pip install scikit-learn
"""
import logging

import numpy as np
from phy import IPlugin, connect

logger = logging.getLogger("phy")

SUPPORT = 0.75
MAX_FIT = 1500
SEED = 0


def robust_distances(X):
    """Robust Mahalanobis distance of every row of X and the number of dimensions used."""
    X = np.asarray(X, np.float64)
    X = X[:, X.std(0) > 0]
    d = X.shape[1]
    med = np.median(X, 0)
    mad = np.median(np.abs(X - med), 0) * 1.4826
    mad[mad == 0] = 1
    Xs = (X - med) / mad
    if len(Xs) < 10 * d:                                     # too few spikes for a stable MCD
        diff = Xs - Xs.mean(0)
        cov = np.cov(Xs, rowvar=False) + np.eye(d) * 1e-6
        inv = np.linalg.pinv(cov)
        return np.sqrt(np.einsum("ij,jk,ik->i", diff, inv, diff)), d, "classic"
    from sklearn.covariance import MinCovDet
    rng = np.random.default_rng(SEED)
    fit = Xs if len(Xs) <= MAX_FIT else Xs[rng.choice(len(Xs), MAX_FIT, replace=False)]
    mcd = MinCovDet(support_fraction=SUPPORT, random_state=SEED).fit(fit)
    return np.sqrt(mcd.mahalanobis(Xs)), d, "MCD"


class RobustMahalanobisDetection(IPlugin):
    def attach_to_controller(self, controller):
        @connect
        def on_gui_ready(sender, gui):
            @controller.supervisor.actions.add(shortcut="alt+shift+r", prompt=True,
                                               prompt_default=lambda: 99.99)
            def RobustMahalanobisDetection(percentile):
                """Robust (MCD) Mahalanobis outlier detection: split spikes above the chi-square percentile."""
                from scipy.stats import chi2
                cluster_ids = controller.supervisor.selected
                if len(cluster_ids) != 1:
                    logger.warning("RobustMahalanobisDetection: select exactly one cluster")
                    return
                spike_ids = np.asarray(controller.supervisor.clustering.spikes_in_clusters(cluster_ids))
                if len(spike_ids) < 20:
                    logger.warning("RobustMahalanobisDetection: too few spikes")
                    return
                feats = controller.model.features[spike_ids]
                feats = np.reshape(feats, (feats.shape[0], -1))
                try:
                    dist, d, how = robust_distances(feats)
                except ImportError:
                    logger.error("RobustMahalanobisDetection needs scikit-learn: pip install scikit-learn")
                    return
                thr = np.sqrt(chi2.ppf(float(percentile) / 100.0, d))
                out = spike_ids[dist > thr]
                logger.info("RobustMahalanobisDetection (%s, %d dims, cut %.2f): %d of %d spikes are outliers",
                            how, d, thr, len(out), len(spike_ids))
                if len(out):
                    controller.supervisor.actions.split(out)
