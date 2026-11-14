"""Small, explicitly constrained split-panel estimator. No event labels from blast gates."""
from __future__ import annotations
import numpy as np
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

EPS = 1e-6

def frechet(a: np.ndarray, b: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    a, b = np.broadcast_arrays(np.asarray(a, dtype=float), np.asarray(b, dtype=float))
    if not np.all(np.isfinite(a)) or not np.all(np.isfinite(b)) or np.any((a < 0) | (a > 1) | (b < 0) | (b > 1)):
        raise ValueError('Margins must be finite probabilities.')
    return np.maximum(0., a + b - 1.), np.minimum(a, b)

def joint_from_log_odds(a: np.ndarray, b: np.ndarray, log_odds: np.ndarray) -> np.ndarray:
    """Solve a 2x2 table from two margins and an association parameter by bisection.

    Log odds is in natural units. Infinite values select endpoints; NaN is rejected.
    Zero margins and deterministic probabilities are supported. No original data change.
    """
    a, b, r = np.broadcast_arrays(np.asarray(a, float), np.asarray(b, float), np.asarray(log_odds, float))
    if np.any(np.isnan(r)):
        raise ValueError('NaN log odds.')
    lo, hi = frechet(a, b)
    lower, upper = lo.copy(), hi.copy()
    tiny = np.finfo(float).tiny
    for _ in range(58):
        t = (lo + hi) / 2.
        lr = (np.log(np.maximum(t, tiny)) + np.log(np.maximum(1-a-b+t, tiny))
              - np.log(np.maximum(a-t, tiny)) - np.log(np.maximum(b-t, tiny)))
        less = lr < r
        lo = np.where(less, t, lo)
        hi = np.where(less, hi, t)
    out = (lo+hi)/2.
    out = np.where(r == 0, a*b, out)
    out = np.where(np.isposinf(r), upper, out)
    out = np.where(np.isneginf(r), lower, out)
    return np.minimum(upper, np.maximum(lower, out))

class ProbModel:
    def __init__(self, family: str, n_classes: int, seed: int):
        self.family, self.n_classes, self.seed = family, n_classes, seed
        self.estimator = None
        self.constant = None

    def fit(self, x: np.ndarray, y: np.ndarray) -> 'ProbModel':
        x, y = np.asarray(x, float), np.asarray(y, int)
        if x.ndim != 2 or len(x) != len(y) or not len(y) or not np.isfinite(x).all():
            raise ValueError('Invalid model arrays.')
        if np.any((y < 0) | (y >= self.n_classes)):
            raise ValueError('Invalid categorical labels.')
        if len(np.unique(y)) == 1:
            counts = np.bincount(y, minlength=self.n_classes).astype(float) + .5
            self.constant = counts/counts.sum()
            return self
        if self.family == 'logistic':
            self.estimator = make_pipeline(StandardScaler(), LogisticRegression(C=1.,max_iter=600,random_state=self.seed))
        elif self.family == 'hgb':
            self.estimator = HistGradientBoostingClassifier(max_iter=100,max_leaf_nodes=15,
                 min_samples_leaf=100,learning_rate=.08,l2_regularization=1.,max_bins=128,
                 early_stopping=False,random_state=self.seed)
        else:
            raise ValueError('Unknown family.')
        self.estimator.fit(x,y)
        return self

    def predict(self, x: np.ndarray) -> np.ndarray:
        if self.constant is not None:
            return np.tile(self.constant, (len(x),1))
        if self.estimator is None:
            raise RuntimeError('Model not fitted.')
        p = np.zeros((len(x), self.n_classes))
        p[:,self.estimator.classes_.astype(int)] = self.estimator.predict_proba(x)
        # Fixed numerical floor for source odds/proper-score evaluation, not input clipping.
        p = np.maximum(p, EPS)
        return p/p.sum(axis=1,keepdims=True)

class MarginalModel:
    def __init__(self, family: str, seed: int):
        self.model = ProbModel(family,2,seed)
        self.calibrator = None
        self.fallback = None
    def fit(self, x_fit, y_fit, x_cal, y_cal):
        self.model.fit(x_fit, y_fit)
        if len(np.unique(y_cal)) < 2:
            self.fallback = (np.sum(y_cal)+.5)/(len(y_cal)+1)
        else:
            p = np.clip(self.model.predict(x_cal)[:,1], EPS, 1-EPS)
            self.calibrator = LogisticRegression(C=1., max_iter=400).fit(np.log(p/(1-p))[:,None],y_cal)
        return self
    def predict(self, x):
        if self.fallback is not None:
            return np.full(len(x),self.fallback)
        p = np.clip(self.model.predict(x)[:,1],EPS,1-EPS)
        return self.calibrator.predict_proba(np.log(p/(1-p))[:,None])[:,1]


def transformed(data, names):
    # Explicit allowlist excludes event IDs, gate membership, acquisition order and all scatter.
    permitted = {'CD34','CD117','CD45','CD13','CD33','HLA-DR'}
    if any(n not in permitted for n in names):
        raise ValueError('Unapproved predictor.')
    return np.arcsinh(data.loc[:,names].to_numpy(dtype=float)/1000.)


def prediction_metrics(y, p):
    y = np.asarray(y, dtype=float)
    p = np.asarray(p, dtype=float)
    if not np.isfinite(p).all() or np.any((p<0)|(p>1)):
        raise ValueError('Invalid predictions.')
    clipped=np.clip(p,EPS,1-EPS)
    return {'estimate':float(p.mean()),'observed':float(y.mean()),
            'abs_error_pp':float(100*abs(p.mean()-y.mean())),
            'signed_error_pp':float(100*(p.mean()-y.mean())),
            'brier':float(np.mean((p-y)**2)),
            'logloss_bits':float(np.mean(-y*np.log2(clipped)-(1-y)*np.log2(1-clipped)))}
