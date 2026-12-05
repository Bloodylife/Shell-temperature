"""Geometry-spanning Gaussian-process comparator for nominal structural response."""
import numpy as np
from sklearn.base import BaseEstimator, RegressorMixin
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
from sklearn.preprocessing import StandardScaler


class DesignGaussianProcess(RegressorMixin, BaseEstimator):
    """Use a deterministic farthest-point design when the FE library is large."""
    def __init__(self, max_points=512):
        self.max_points = max_points

    def fit(self, X, y):
        self.scale_ = StandardScaler().fit(X)
        x = self.scale_.transform(X)
        ids = np.arange(len(x))
        if len(x) > self.max_points:
            chosen = [np.argmin((x*x).sum(axis=1))]
            distance = np.full(len(x), np.inf)
            for _ in range(self.max_points-1):
                distance = np.minimum(distance, ((x-x[chosen[-1]])**2).sum(axis=1))
                chosen.append(np.argmax(distance))
            ids = np.asarray(chosen)
        self.n_used_ = len(ids)
        kernel = ConstantKernel() * Matern(length_scale=np.ones(x.shape[1]), nu=2.5) + WhiteKernel(1e-5)
        self.model_ = GaussianProcessRegressor(kernel=kernel, normalize_y=True,
                                                random_state=120326).fit(x[ids], np.asarray(y)[ids])
        return self

    def predict(self, X):
        return self.model_.predict(self.scale_.transform(X))

