import math
import numpy as np
SEED=1
BOUNDS=[(25,115),(10,50),(10,50)]
NAMES=["t_ifb","t_board","t_micro"]
SF_LIMIT=1.5
SHELL_LIMIT=80.
INTERFACE_LIMIT=1000.
TOTAL_MM=200.

def models(n_features=3):
    from sklearn.compose import TransformedTargetRegressor
    from sklearn.ensemble import RandomForestRegressor
    from sklearn.gaussian_process import GaussianProcessRegressor
    from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
    from sklearn.neural_network import MLPRegressor
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler
    kernel = ConstantKernel() * Matern(length_scale=[1.]*n_features, nu=2.5) + WhiteKernel(1e-5)
    result = {
        "GaussianProcess": make_pipeline(StandardScaler(), GaussianProcessRegressor(
            kernel=kernel, normalize_y=True, random_state=SEED)),
        "RandomForest": RandomForestRegressor(n_estimators=200, random_state=SEED),
        "NeuralNet": TransformedTargetRegressor(regressor=make_pipeline(StandardScaler(),
            MLPRegressor(hidden_layer_sizes=(64, 64), max_iter=2000, random_state=SEED)),
            transformer=StandardScaler())}
    try:
        from xgboost import XGBRegressor
    except ImportError:
        print("XGBoost unavailable; recorded comparison will include three model families.")
    else:
        result["XGBoost"] = XGBRegressor(n_estimators=400, max_depth=4, learning_rate=.05,
                                          subsample=.9, random_state=SEED, n_jobs=1)
    return result


def nsga_candidates(fitted, evaluate):
    """Discrete NSGA-II with feasibility-first sorting, crowding and elitist survival."""
    import numpy as np
    rng = np.random.default_rng(SEED)
    lo = np.array([a for a, _ in BOUNDS])
    hi = np.array([b for _, b in BOUNDS])
    size = min(100, math.prod(hi-lo+1))
    span = np.maximum((hi-lo)//8, 1)

    def ranking(X):
        y, cost, _, constraints = evaluate(X, fitted)
        F = np.column_stack([y["q_hold"], cost])
        scale = [SF_LIMIT, SHELL_LIMIT, INTERFACE_LIMIT, TOTAL_MM]
        violation = np.maximum(constraints/scale, 0).sum(axis=1)
        dominates = violation[:, None] < violation[None, :]
        feasible = violation == 0
        at_most = (F[:, None] <= F[None, :]).all(axis=2)
        improves = (F[:, None] < F[None, :]).any(axis=2)
        dominates |= feasible[:, None] & feasible[None, :] & at_most & improves
        counts = dominates.sum(axis=0)
        ranks = np.full(len(X), len(X))
        crowd = np.zeros(len(X))
        front = np.flatnonzero(counts == 0)
        level = 0
        while len(front):
            ranks[front] = level
            for f in F.T:
                ordered = front[np.argsort(f[front], kind="stable")]
                extent = f[ordered[-1]] - f[ordered[0]]
                if extent > 0:
                    crowd[ordered[[0, -1]]] = np.inf
                    crowd[ordered[1:-1]] += (f[ordered[2:]]-f[ordered[:-2]])/extent
            counts[front] = -1
            counts -= dominates[front].sum(axis=0)
            front = np.flatnonzero(counts == 0)
            level += 1
        return ranks, crowd

    initial = np.unique(rng.integers(lo, hi+1, size=(size*3, len(lo))), axis=0)
    pop = initial[rng.permutation(len(initial))[:size]]
    for _ in range(200):
        rank, crowd = ranking(pop)
        a, b = rng.integers(0, len(pop), size=(2, 2*len(pop)))
        better = (rank[a] < rank[b]) | ((rank[a] == rank[b]) & (crowd[a] >= crowd[b]))
        parents = pop[np.where(better, a, b)]
        child = np.where(rng.random(pop.shape)<.5, parents[::2], parents[1::2])
        mutate = rng.random(pop.shape) < 1/len(lo)
        local = np.clip(child + rng.integers(-span, span+1, size=pop.shape), lo, hi)
        change = np.where(rng.random(pop.shape)<.2, rng.integers(lo, hi+1, size=pop.shape), local)
        child = np.where(mutate, change, child)
        union = np.unique(np.vstack([pop, child]), axis=0)
        rank, crowd = ranking(union)
        order = np.lexsort((rng.random(len(union)), -crowd, rank))
        pop = union[order[:size]]
    return pop


