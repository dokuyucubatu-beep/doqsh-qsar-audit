"""RDKit features, explicit JSON model specifications and their local replay.

No model file is deserialized as code. A specification lists the features, an
optional standardization step and one estimator stored as plain numbers.
"""
import json
import math
from pathlib import Path

import numpy as np
from rdkit import rdBase
from rdkit.Chem import Descriptors, rdFingerprintGenerator

FORMAT_V2 = "doqsh-model-v2"
LEGACY_LINEAR = "doqsh-linear-v1"
LEGACY_ESOL = "doqsh-walters-esol-v1"
LEGACY_SVR = "doqsh-scaled-rbf-svr-v1"
LEGACY_FEATURES = ("MolWt", "MolLogP", "TPSA", "NumRotatableBonds")
ESOL_FEATURES = ("MolWt", "MolLogP", "NumRotatableBonds", "AromaticAtomFraction")


def _aromatic_fraction(mol):
    return sum(a.GetIsAromatic() for a in mol.GetAtoms()) / mol.GetNumAtoms()


DESCRIPTORS = dict(Descriptors.descList)
DESCRIPTORS["AromaticAtomFraction"] = _aromatic_fraction


def available_descriptors():
    """Names accepted in features["descriptors"] with the installed RDKit."""
    return sorted(DESCRIPTORS)


def _fail(message):
    raise ValueError(message)


def _scalar(value, what):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        _fail(f"{what} must be a finite number.")
    try:
        finite = math.isfinite(value)
    except OverflowError:
        # json.loads reads an unbounded integer literal as a Python int, which
        # passes the isinstance test and then cannot be converted to a float.
        # Neither _legacy, which catches ValueError, nor the CLI catches
        # OverflowError, so this surfaced as a raw traceback.
        _fail(f"{what} must be a finite number.")
    if not finite:
        _fail(f"{what} must be a finite number.")
    return float(value)


def _array(value, shape, what, kind="f"):
    """Numeric array of the given shape. None in shape means any length."""
    try:
        a = np.asarray(value)
    except ValueError:
        _fail(f"{what} must be a regular numeric array.")
    if a.dtype.kind not in ("iu" if kind == "i" else "iuf") or a.ndim != len(shape) or any(
            s is not None and s != n for s, n in zip(shape, a.shape, strict=True)) or (a.size and not np.isfinite(a).all()):
        _fail(f"{what} is invalid: expected shape {shape}, found {a.shape}.")
    return a.astype(np.intp if kind == "i" else float)


def normalize_features(spec):
    """Validate a feature specification and fill the Morgan defaults explicitly."""
    if not isinstance(spec, dict) or set(spec) - {"descriptors", "morgan"}:
        _fail("features must be an object containing only the descriptors and morgan fields.")
    names = spec.get("descriptors", [])
    if (not isinstance(names, list) or not all(isinstance(n, str) for n in names)
            or len(set(names)) != len(names)):
        _fail("descriptors must be a list of unique descriptor names.")
    unknown = [n for n in names if n not in DESCRIPTORS]
    if unknown:
        _fail(f"Descriptor not available in this RDKit version ({rdBase.rdkitVersion}): {', '.join(unknown)}.")
    morgan = spec.get("morgan")
    if morgan is not None:
        if not isinstance(morgan, dict) or not {"radius", "n_bits"} <= set(morgan) <= {
                "radius", "n_bits", "counts", "chirality"}:
            _fail("The morgan field must contain radius, n_bits and optionally counts, chirality.")
        morgan = {"counts": False, "chirality": False, **morgan}
        r, n = morgan["radius"], morgan["n_bits"]
        if (type(r) is not int or not 0 <= r <= 10 or type(n) is not int or not 1 <= n <= 65536
                or type(morgan["counts"]) is not bool or type(morgan["chirality"]) is not bool):
            _fail("Invalid Morgan parameters (radius 0–10, n_bits 1–65536, counts/chirality true/false).")
        morgan = {k: morgan[k] for k in ("radius", "n_bits", "counts", "chirality")}
    if not names and morgan is None:
        _fail("At least one descriptor or a Morgan fingerprint is required.")
    return {"descriptors": names, "morgan": morgan}


class Featurizer:
    """Turn an RDKit molecule into the declared feature vector (descriptors, then bits)."""

    def __init__(self, spec):
        self.spec = normalize_features(spec)
        self.names = self.spec["descriptors"]
        m = self.spec["morgan"]
        self.generator = None if m is None else rdFingerprintGenerator.GetMorganGenerator(
            radius=m["radius"], fpSize=m["n_bits"], includeChirality=m["chirality"])
        self.size = len(self.names) + (m["n_bits"] if m else 0)

    def __call__(self, mol):
        """Return (vector, None) or (None, reason)."""
        values = []
        for name in self.names:
            try:
                v = float(DESCRIPTORS[name](mol))
            except Exception as exc:  # RDKit raises assorted types for unusual structures.
                return None, f"{name} could not be computed: {type(exc).__name__}"
            if not math.isfinite(v):
                return None, f"{name} is not finite"
            values.append(v)
        parts = [np.array(values, dtype=float)]
        if self.generator is not None:
            fp = (self.generator.GetCountFingerprintAsNumPy(mol) if self.spec["morgan"]["counts"]
                  else self.generator.GetFingerprintAsNumPy(mol))
            parts.append(np.asarray(fp, dtype=float))
        return np.concatenate(parts), None


def featurize(smiles, features):
    """Feature matrix for training with exactly the features DoQSh will replay.

    Returns (X, valid). Rows whose structure or features could not be computed are NaN
    and marked False in valid; train only on X[valid].
    """
    from rdkit import Chem
    f = Featurizer(features)
    X = np.full((len(smiles), f.size), np.nan)
    valid = np.zeros(len(smiles), dtype=bool)
    for i, s in enumerate(smiles):
        mol = Chem.MolFromSmiles((s or "").strip()) if isinstance(s, str) else None
        if mol is None or not mol.GetNumAtoms():
            continue
        x, err = f(mol)
        if err is None:
            X[i], valid[i] = x, True
    return X, valid


_TREE_KEYS = {"left", "right", "feature", "threshold", "value"}


def _tree(t, n_features, where):
    if not isinstance(t, dict) or set(t) not in (_TREE_KEYS, _TREE_KEYS | {"default_left"}):
        _fail(f"{where}: the left, right, feature, threshold, value fields (and optionally default_left) are required.")
    left = _array(t["left"], (None,), f"{where}.left", "i")
    n = len(left)
    if n == 0:
        _fail(f"{where}: empty tree.")
    right = _array(t["right"], (n,), f"{where}.right", "i")
    feature = _array(t["feature"], (n,), f"{where}.feature", "i")
    threshold = _array(t["threshold"], (n,), f"{where}.threshold")
    value = _array(t["value"], (n,), f"{where}.value")
    leaf = left == -1
    idx = np.arange(n)
    inner = ~leaf
    # Children after their parent guarantee termination; sklearn trees satisfy this.
    if (np.any(right[leaf] != -1) or np.any(left[inner] <= idx[inner]) or np.any(right[inner] <= idx[inner])
            or np.any(left[inner] >= n) or np.any(right[inner] >= n)
            or np.any(feature[inner] < 0) or np.any(feature[inner] >= n_features)):
        _fail(f"{where}: invalid node structure.")
    default_left = None
    if "default_left" in t:
        # Direction taken by a missing (NaN) input at each node, as in XGBoost trees.
        default_left = _array(t["default_left"], (n,), f"{where}.default_left", "i")
        if np.any((default_left != 0) & (default_left != 1)):
            _fail(f"{where}.default_left must contain only 0 and 1.")
        default_left = default_left.astype(bool)
    return dict(left=left, right=right, feature=feature, threshold=threshold, value=value, default_left=default_left)


def _tree_predict(tree, X32):
    node = np.zeros(len(X32), dtype=np.intp)
    while True:
        active = np.flatnonzero(tree["left"][node] != -1)
        if not len(active):
            return tree["value"][node]
        at = node[active]
        x = X32[active, tree["feature"][at]]
        go_left = x <= tree["threshold"][at]
        if tree["default_left"] is not None:
            go_left = np.where(np.isnan(x), tree["default_left"][at], go_left)
        node[active] = np.where(go_left, tree["left"][at], tree["right"][at])


class Model:
    """A validated specification that predicts from feature matrices."""

    def __init__(self, spec):
        if not isinstance(spec, dict):
            _fail("The model file must be a JSON object.")
        fmt = spec.get("format")
        self.format = fmt
        version = spec.get("rdkit_version")
        if version is not None and (not isinstance(version, str) or not version.strip()):
            _fail("rdkit_version must be a string.")
        self.rdkit_version = version
        if fmt in (LEGACY_LINEAR, LEGACY_ESOL, LEGACY_SVR):
            self._legacy(spec, fmt)
        elif fmt == FORMAT_V2:
            self._v2(spec)
        else:
            _fail("Unsupported model format or wrong feature order.")

    def _legacy(self, spec, fmt):
        expected = ESOL_FEATURES if fmt == LEGACY_ESOL else LEGACY_FEATURES
        if spec.get("features") != list(expected):
            _fail("Unsupported model format or wrong feature order.")
        self.featurizer = Featurizer({"descriptors": list(expected)})
        self.preprocess = None
        if fmt == LEGACY_SVR:
            try:
                self.preprocess = (_array(spec.get("mean"), (4,), "mean"), _array(spec.get("scale"), (4,), "scale"))
                self._svr(spec, 4)
            except ValueError:
                _fail("Invalid SVR scaling or kernel parameters.")
            if np.any(self.preprocess[1] <= 0):
                _fail("Invalid SVR scaling or kernel parameters.")
        else:
            try:
                self._linear(spec, 4)
            except ValueError:
                _fail("Invalid model coefficients.")

    def _v2(self, spec):
        allowed = {"format", "rdkit_version", "features", "preprocess", "estimator", "description", "training_recipe"}
        if set(spec) - allowed:
            _fail("Unknown model field: " + ", ".join(sorted(set(spec) - allowed)))
        self.featurizer = Featurizer(spec.get("features"))
        n = self.featurizer.size
        pre = spec.get("preprocess")
        self.preprocess = None
        if pre is not None:
            if not isinstance(pre, dict) or set(pre) != {"mean", "scale"}:
                _fail("preprocess must contain only mean and scale.")
            self.preprocess = (_array(pre["mean"], (n,), "preprocess.mean"), _array(pre["scale"], (n,), "preprocess.scale"))
            if np.any(self.preprocess[1] <= 0):
                _fail("preprocess.scale must be positive.")
        est = spec.get("estimator")
        if not isinstance(est, dict):
            _fail("An estimator object is required.")
        kind = est.get("type")
        if not isinstance(kind, str):
            # kind comes straight from JSON. A list or dict makes the lookup
            # below raise `TypeError: unhashable type`, which the CLI does not
            # catch, so a malformed model file produced a raw traceback instead
            # of the one-line error every other malformed field produces.
            _fail("estimator.type must be linear, rbf_svr or tree_ensemble, with only its own fields.")
        keys = {"linear": {"type", "coefficients", "intercept"},
                "rbf_svr": {"type", "support_vectors", "dual_coef", "gamma", "intercept"},
                "tree_ensemble": {"type", "combine", "base", "learning_rate", "trees"}}
        optional = {"tree_ensemble": {"accumulate"}}.get(kind, set())
        if kind not in keys or not keys[kind] <= set(est) <= keys[kind] | optional:
            _fail("estimator.type must be linear, rbf_svr or tree_ensemble, with only its own fields.")
        if kind == "linear":
            self._linear(est, n)
        elif kind == "rbf_svr":
            self._svr(est, n)
        else:
            if est["combine"] not in ("mean", "sum") or not isinstance(est["trees"], list) or not est["trees"]:
                _fail("tree_ensemble requires combine mean/sum and non-empty trees.")
            self.kind, self.combine = "tree_ensemble", est["combine"]
            self.base = _scalar(est["base"], "base")
            self.learning_rate = _scalar(est["learning_rate"], "learning_rate")
            self.trees = [_tree(t, n, f"trees[{i}]") for i, t in enumerate(est["trees"])]
            # "float32": add the base and the tree outputs one by one in float32, as XGBoost does.
            self.accumulate = est.get("accumulate", "float64")
            if self.accumulate not in ("float64", "float32") or (
                    self.accumulate == "float32" and (self.combine != "sum" or self.learning_rate != 1.0)):
                _fail("accumulate must be float64, or float32 with combine sum and learning_rate 1.")

    def _linear(self, est, n):
        self.kind = "linear"
        self.coefficients = _array(est.get("coefficients"), (n,), "coefficients")
        self.intercept = _scalar(est.get("intercept"), "intercept")

    def _svr(self, est, n):
        self.kind = "rbf_svr"
        self.support = _array(est.get("support_vectors"), (None, n), "support_vectors")
        if not len(self.support):
            _fail("support_vectors is empty.")
        self.dual = _array(est.get("dual_coef"), (len(self.support),), "dual_coef")
        self.gamma = _scalar(est.get("gamma"), "gamma")
        if self.gamma <= 0:
            _fail("gamma must be positive.")
        self.intercept = _scalar(est.get("intercept"), "intercept")

    @property
    def n_features(self):
        return self.featurizer.size

    def predict(self, X):
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[1] != self.n_features:
            _fail("The feature matrix shape does not match the model.")
        if self.preprocess is not None:
            X = (X - self.preprocess[0]) / self.preprocess[1]
        if self.kind == "linear":
            return np.array([float(np.dot(x, self.coefficients) + self.intercept) for x in X])
        if self.kind == "rbf_svr":
            return np.array([float(np.exp(-self.gamma * np.sum((self.support - z) ** 2, axis=1)) @ self.dual
                                   + self.intercept) for z in X])
        X32 = X.astype(np.float32)  # sklearn trees compare float32 inputs with float64 thresholds.
        if self.accumulate == "float32":
            total32 = np.full(len(X), self.base, dtype=np.float32)
            for tree in self.trees:
                total32 += _tree_predict(tree, X32).astype(np.float32)
            return total32.astype(float)
        total = np.zeros(len(X))
        for tree in self.trees:
            total += _tree_predict(tree, X32)
        if self.combine == "mean":
            total /= len(self.trees)
        return self.base + self.learning_rate * total


def load_model(spec):
    return Model(spec)


def rdkit_check(model_version):
    """Compare the model's recorded RDKit version with the installed one."""
    current = rdBase.rdkitVersion
    if model_version is None:
        status = "missing"
    else:
        status = "same" if model_version.strip() == current else "different"
    return dict(model=model_version, installed=current, status=status)


# ---------------------------------------------------------------- export

_LINEAR = {"LinearRegression", "Ridge", "RidgeCV", "Lasso", "LassoCV", "ElasticNet", "ElasticNetCV",
           "Lars", "LarsCV", "LassoLars", "LassoLarsCV", "LassoLarsIC", "BayesianRidge", "ARDRegression",
           "HuberRegressor", "SGDRegressor", "LinearSVR", "TheilSenRegressor", "QuantileRegressor",
           "OrthogonalMatchingPursuit", "OrthogonalMatchingPursuitCV"}


def _sk_tree(est):
    t = est.tree_
    if t.n_outputs != 1:
        _fail("Only single-output regression trees are supported.")
    # Replayed features are always finite, so sklearn's missing-value routing is never used.
    return dict(left=t.children_left.tolist(), right=t.children_right.tolist(), feature=t.feature.tolist(),
                threshold=t.threshold.tolist(), value=t.value[:, 0, 0].tolist())


def _f32(value):
    """Exact float64 value of an XGBoost float32 number (JSON text or number)."""
    return float(np.float32(value))


def _xgb_base_score(text):
    # XGBoost >= 3 writes a vector such as "[5E-1]"; 2.x writes a scalar "5E-1".
    parts = str(text).strip().strip("[]").split(",")
    if len(parts) != 1:
        _fail("XGBRegressor: only a single base_score is supported.")
    return _f32(parts[0])


def _xgb_tree(t):
    if any(int(s) != 0 for s in t.get("split_type", [])):
        _fail("XGBRegressor: categorical splits are not supported.")
    if int(t["tree_param"].get("size_leaf_vector", "1")) > 1:
        _fail("XGBRegressor: multi-output (vector leaf) trees are not supported.")
    lc, rc, cond = t["left_children"], t["right_children"], t["split_conditions"]
    # Renumber breadth-first from the root so children always follow their parent
    # (XGBoost may reuse ids of pruned nodes).
    order = [0]
    for node in order:
        if lc[node] != -1:
            order += [lc[node], rc[node]]
    new = {old: i for i, old in enumerate(order)}
    out = dict(left=[], right=[], feature=[], threshold=[], value=[], default_left=[])
    for node in order:
        leaf = lc[node] == -1
        out["left"].append(-1 if leaf else new[lc[node]])
        out["right"].append(-1 if leaf else new[rc[node]])
        out["feature"].append(-2 if leaf else int(t["split_indices"][node]))
        # XGBoost sends x < c left with float32 x and c; for float32 x that is x <= nextafter(c, -inf).
        out["threshold"].append(-2.0 if leaf else float(np.nextafter(np.float32(cond[node]), np.float32(-np.inf))))
        out["value"].append(_f32(cond[node]) if leaf else 0.0)
        out["default_left"].append(0 if leaf else int(bool(int(t["default_left"][node]))))
    return out


def _xgboost(est):
    """XGBRegressor -> tree_ensemble, read from the booster's JSON model; xgboost is not needed to replay it."""
    booster = est.get_booster()
    config = json.loads(booster.save_config())["learner"]
    objective = config["objective"]["name"]
    if objective != "reg:squarederror":
        _fail(f"XGBRegressor is supported only with objective='reg:squarederror' (found '{objective}').")
    if config["gradient_booster"]["name"] != "gbtree" or getattr(est, "booster", None) not in (None, "gbtree"):
        _fail("XGBRegressor is supported only with booster='gbtree' (gblinear and dart are not supported).")
    missing = est.missing
    if missing is not None and not (isinstance(missing, float) and math.isnan(missing)):
        _fail("XGBRegressor is supported only with missing=numpy.nan.")
    learner = json.loads(booster.save_raw("json"))["learner"]
    param = learner["learner_model_param"]
    if int(param.get("num_target", "1")) != 1 or int(param.get("num_class", "0")) != 0:
        _fail("Only single-output XGBRegressor models are supported.")
    gbtree = learner["gradient_booster"]["model"]
    if "weight_drop" in gbtree:
        # Newer xgboost releases run booster='dart' (and rate_drop/skip_drop/one_drop) inside
        # gbtree and store per-tree dropout weights; the plain sum used here would ignore them.
        _fail("XGBRegressor is supported only with booster='gbtree' without dropout "
              "(dart, rate_drop, skip_drop and one_drop are not supported).")
    trees = gbtree["trees"]
    if any(int(g) != 0 for g in gbtree.get("tree_info", [])):
        _fail("Only single-output XGBRegressor models are supported.")
    try:
        best = est.best_iteration  # set by early stopping; XGBRegressor.predict then stops there
    except AttributeError:
        best = None
    if best is not None:
        trees = trees[:(int(best) + 1) * int(gbtree["gbtree_model_param"]["num_parallel_tree"])]
    if not trees:
        _fail("XGBRegressor has no trees.")
    return dict(type="tree_ensemble", combine="sum", base=_xgb_base_score(param["base_score"]), learning_rate=1.0,
                accumulate="float32", trees=[_xgb_tree(t) for t in trees])


def _estimator(est):
    name = type(est).__name__
    if name == "XGBRegressor":
        return _xgboost(est)
    if name in ("SVR", "NuSVR"):
        if est.kernel != "rbf":
            _fail("Only SVR with an RBF kernel is supported.")
        return dict(type="rbf_svr", support_vectors=est.support_vectors_.tolist(),
                    dual_coef=est.dual_coef_[0].tolist(), gamma=float(est._gamma),
                    intercept=float(np.ravel(est.intercept_)[0]))
    if name == "DecisionTreeRegressor":
        return dict(type="tree_ensemble", combine="mean", base=0.0, learning_rate=1.0, trees=[_sk_tree(est)])
    if name in ("RandomForestRegressor", "ExtraTreesRegressor"):
        return dict(type="tree_ensemble", combine="mean", base=0.0, learning_rate=1.0,
                    trees=[_sk_tree(t) for t in est.estimators_])
    if name == "GradientBoostingRegressor":
        init = est.init_
        if isinstance(init, str) and init == "zero":
            base = 0.0
        elif type(init).__name__ == "DummyRegressor":
            base = float(np.ravel(init.constant_)[0])
        else:
            _fail("GradientBoostingRegressor supports only the default or 'zero' init.")
        return dict(type="tree_ensemble", combine="sum", base=base, learning_rate=float(est.learning_rate),
                    trees=[_sk_tree(t) for t in est.estimators_[:, 0]])
    if name in _LINEAR:
        coef = np.asarray(est.coef_, dtype=float)
        if coef.ndim == 2 and coef.shape[0] == 1:
            coef = coef[0]
        if coef.ndim != 1:
            _fail("Only single-output linear models are supported.")
        return dict(type="linear", coefficients=coef.tolist(), intercept=float(np.ravel(est.intercept_)[0]))
    _fail(f"Unsupported estimator: {name}.")


def export_model(model, features, path, *, check_smiles=None, atol=1e-6):
    """Write a fitted sklearn regressor (optionally StandardScaler + regressor) as doqsh-model-v2.

    xgboost.XGBRegressor (objective reg:squarederror) is also accepted; the written file
    is replayed with numpy only.

    features must be the specification used to build the training matrix, e.g. with
    doqsh.featurize. check_smiles, if given, compares sklearn's predictions with the
    DoQSh replay before writing; a difference above atol stops the export.
    An existing file is never overwritten.
    """
    feats = normalize_features(features)
    n = Featurizer(feats).size
    steps = [s for _, s in model.steps if s not in (None, "passthrough")] if hasattr(model, "steps") else [model]
    pre = None
    if len(steps) == 2 and type(steps[0]).__name__ == "StandardScaler":
        scaler = steps[0]
        mean = np.zeros(n) if not scaler.with_mean else np.asarray(scaler.mean_, dtype=float)
        scale = np.ones(n) if scaler.scale_ is None else np.asarray(scaler.scale_, dtype=float)
        pre = dict(mean=mean.tolist(), scale=scale.tolist())
    elif len(steps) != 1:
        _fail("Only a single regressor or a StandardScaler + regressor pipeline is supported.")
    est = steps[-1]
    if getattr(est, "n_features_in_", None) != n:
        _fail(f"The model was trained on {getattr(est, 'n_features_in_', '?')} features; the feature specification produces {n} features.")
    spec = dict(format=FORMAT_V2, rdkit_version=rdBase.rdkitVersion, features=feats, preprocess=pre,
                estimator=_estimator(est))
    from .science import make_recipe
    recipe = make_recipe(est, steps[0] if pre is not None else None)
    if recipe is not None:
        spec["training_recipe"] = recipe
    replay = Model(json.loads(json.dumps(spec)))
    if check_smiles is not None:
        X, valid = featurize(list(check_smiles), feats)
        if not valid.any():
            _fail("The check SMILES list contains no computable structure.")
        ref = np.asarray(model.predict(X[valid]), dtype=float)
        if ref.shape == (int(valid.sum()), 1):
            ref = ref[:, 0]
        if ref.shape != (int(valid.sum()),):
            _fail("The export check requires single-output regression.")
        diff = np.abs(ref - replay.predict(X[valid]))
        if not np.all(diff <= atol):
            _fail(f"The exported model did not reproduce the original predictions (largest difference {diff.max():.3g}).")
    path = Path(path)
    with path.open("x", encoding="utf-8") as handle:
        json.dump(spec, handle, ensure_ascii=False, allow_nan=False)
    return path
