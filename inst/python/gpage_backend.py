"""Optional GP-age backend used only when GPy is installed."""

from __future__ import annotations

import numpy as np

_MODEL_CACHE = {}


def predict_gpage(model_path, values):
    import GPy

    model = _MODEL_CACHE.get(model_path)
    if model is None:
        model = GPy.models.GPRegression.load_model(model_path)
        _MODEL_CACHE[model_path] = model
    x = np.asarray(values, dtype=float)
    training_means = np.mean(model.X, axis=0)
    missing = np.isnan(x)
    if missing.any():
        x[missing] = np.take(training_means, np.where(missing)[1])
    return np.asarray(model.predict(x)[0], dtype=float).reshape(-1)
