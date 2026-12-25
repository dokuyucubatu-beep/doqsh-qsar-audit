"""Generated cases for the core arithmetic: metrics and the applicability threshold.

Skipped when the optional property-tests extra is not installed
(pip install .[property-tests]), the pattern tests/test_xgboost.py already uses
for xgboost. The declared dependencies alone must keep `unittest discover`
green, so hypothesis is imported behind that guard and never at module scope
without one.

Hand-written cases check the examples their author thought of. These check
statements that have to hold for every input, which is the part a reviewer
cannot take on trust.
"""
import importlib.util
import unittest

import numpy as np

from doqsh import applicability
from doqsh.validation import metrics

HAS_HYPOTHESIS = importlib.util.find_spec("hypothesis") is not None

if HAS_HYPOTHESIS:
    from hypothesis import assume, given, settings, strategies as st
    from hypothesis.extra.numpy import arrays

    # Finite values in a range a measured endpoint plausibly covers. Without the
    # bound the properties would test floating point overflow, not the metrics.
    REAL = st.floats(min_value=-1e4, max_value=1e4, allow_nan=False, allow_infinity=False, width=32)

    def pairs(min_size=2, max_size=60):
        n = st.integers(min_value=min_size, max_value=max_size)
        return n.flatmap(lambda k: st.tuples(arrays(np.float64, k, elements=REAL),
                                             arrays(np.float64, k, elements=REAL)))
else:  # pragma: no cover - exercised only without the extra
    class _Absent:
        """Stands in for hypothesis so the decorators can still be evaluated.

        A @given argument is built when the class body runs, before unittest
        reaches the skip, so the names have to resolve even with the extra
        absent. The tests themselves never run in that case.
        """

        def __getattr__(self, name):
            return lambda *a, **k: self

    st = _Absent()

    def pairs(*a, **k):
        return st

    def given(*a, **k):
        return lambda f: f

    def settings(*a, **k):
        return lambda f: f

    def assume(condition):
        return None


@unittest.skipUnless(HAS_HYPOTHESIS, "hypothesis is not installed (optional extra: pip install .[property-tests])")
class MetricProperties(unittest.TestCase):
    """Statements that must hold for every finite observation/prediction pair."""

    @settings(max_examples=200, deadline=None)
    @given(pairs())
    def test_mae_never_exceeds_rmse(self, yp):
        y, p = yp
        m = metrics(y, p)
        self.assertLessEqual(m["mae"], m["rmsep"] + 1e-9,
                             "the mean of |e| cannot exceed its quadratic mean")

    @settings(max_examples=200, deadline=None)
    @given(pairs())
    def test_a_common_permutation_changes_nothing(self, yp):
        y, p = yp
        order = np.random.default_rng(len(y)).permutation(len(y))
        a, b = metrics(y, p), metrics(y[order], p[order])
        for key in ("rmsep", "mae", "sse", "pearson_r2", "ccc"):
            with self.subTest(metric=key):
                if a[key] is None or b[key] is None:
                    self.assertIs(a[key], b[key])
                else:
                    # Relative, not absolute: reordering a sum moves its last
                    # bits, so an sse of 4.5e9 differs by about 1e-6 between two
                    # orders. That is the summation order itself, which is also
                    # why the report records the BLAS build; the property being
                    # checked is that nothing beyond those bits depends on order.
                    scale = max(abs(a[key]), abs(b[key]), 1.0)
                    self.assertAlmostEqual(a[key]/scale, b[key]/scale, places=12,
                                           msg="the metrics must not depend on the row order")

    @settings(max_examples=200, deadline=None)
    @given(pairs())
    def test_errors_vanish_exactly_when_the_prediction_is_the_observation(self, yp):
        y, _ = yp
        m = metrics(y, y.copy())
        self.assertAlmostEqual(m["rmsep"], 0.0, places=9)
        self.assertAlmostEqual(m["mae"], 0.0, places=9)

    @settings(max_examples=200, deadline=None)
    @given(pairs(), st.floats(min_value=.01, max_value=100, allow_nan=False, allow_infinity=False))
    def test_scaling_both_sides_scales_the_error(self, yp, c):
        y, p = yp
        base, scaled = metrics(y, p), metrics(y*c, p*c)
        self.assertAlmostEqual(scaled["rmsep"], base["rmsep"]*c, delta=1e-6*max(1.0, base["rmsep"]*c),
                               msg="RMSE is in the unit of the endpoint, so it must scale with it")
        if base["pearson_r2"] is not None:
            self.assertAlmostEqual(scaled["pearson_r2"], base["pearson_r2"], places=5,
                                   msg="a correlation is dimensionless, so scaling must not move it")

    @settings(max_examples=200, deadline=None)
    @given(pairs())
    def test_shifting_both_sides_leaves_the_error_alone(self, yp):
        y, p = yp
        base, moved = metrics(y, p), metrics(y+50.0, p+50.0)
        self.assertAlmostEqual(moved["rmsep"], base["rmsep"], delta=1e-6*max(1.0, base["rmsep"]),
                               msg="the error is a difference, so a common offset cancels")

    @settings(max_examples=100, deadline=None)
    @given(pairs())
    def test_a_squared_correlation_stays_in_its_range(self, yp):
        y, p = yp
        m = metrics(y, p)
        for key in ("pearson_r2", "q2_f2"):
            value = m.get(key)
            if value is not None:
                with self.subTest(metric=key):
                    self.assertLessEqual(value, 1.0 + 1e-9)


@unittest.skipUnless(HAS_HYPOTHESIS, "hypothesis is not installed (optional extra: pip install .[property-tests])")
class DomainThresholdProperties(unittest.TestCase):
    """The kNN threshold is a property of the structures, not of how often they were measured.

    A single case showed the threshold collapsing to zero when every training
    structure appeared twice. These cases check the statement over generated
    training sets instead of that one.
    """

    SMILES = ["C", "CC", "CCC", "CCCC", "CCO", "CCN", "c1ccccc1", "c1ccncc1",
              "CC(=O)O", "CCOC", "CC(C)C", "CCCCO", "ClCCl", "CC#N", "CCBr"]

    def _threshold(self, smiles, repeats):
        rows, records = [], []
        for s in smiles:
            for _ in range(repeats):
                records.append(dict(smiles=s, split="train"))
                rows.append(len(records)+1)
        records.append(dict(smiles="CCCCCC", split="test"))
        results = [dict(row=len(records)+1, split="test", key="CCCCCC",
                        replayed=None, observed=None)]
        out = applicability.knn_domain(records, rows, results, 1, 95.0)
        return out.get("threshold"), out.get("n_distinct_training_structures")

    @settings(max_examples=25, deadline=None)
    @given(st.integers(min_value=5, max_value=15), st.integers(min_value=2, max_value=4))
    def test_repeating_every_structure_leaves_the_threshold_alone(self, k, repeats):
        once, distinct_once = self._threshold(self.SMILES[:k], 1)
        many, distinct_many = self._threshold(self.SMILES[:k], repeats)
        assume(once is not None)
        self.assertEqual(distinct_once, distinct_many,
                         "replicates must not change the count of distinct structures")
        self.assertAlmostEqual(once, many, places=9,
                               msg="replicate measurements must not move the domain threshold")

    @settings(max_examples=25, deadline=None)
    @given(st.integers(min_value=5, max_value=15))
    def test_the_threshold_is_a_tanimoto_distance(self, k):
        value, _ = self._threshold(self.SMILES[:k], 1)
        if value is not None:
            self.assertGreaterEqual(value, 0.0)
            self.assertLessEqual(value, 1.0)


if __name__ == "__main__":
    unittest.main()
