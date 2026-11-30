"""Analytic, identity, and failure fixtures for the independent M0 oracle."""
import unittest
import numpy as np
from numpy.testing import assert_allclose, assert_array_equal
from oracle import behavior, cells, contrasts, decompose, subject_rows, task


class OracleTests(unittest.TestCase):
    def test_behavior_analytic(self):
        y = np.array([[-1.], [0.], [1.]])
        x = np.column_stack((y[:, 0], -2*y[:, 0], np.ones(3)))
        fit = behavior(x, y, ["a", "b", "c"], ["g"]*3, ["one"]*3)
        assert_array_equal(fit["valid"], [True, True, False])
        assert_allclose(fit["r"], [[1, -1]], atol=1e-14)
        assert_allclose(fit["s"], [np.sqrt(2)], atol=1e-14)
        assert_allclose((fit["u"]*fit["s"]) @ fit["v"].T, fit["r"], atol=1e-14)
        assert_allclose(fit["x_scores"].T @ fit["y_scores"] / 2, [[np.sqrt(2)]])
        cov = behavior(x, y, ["a", "b", "c"], ["g"]*3, ["one"]*3, "covariance")
        assert_allclose(cov["r"], [[1, -2]], atol=1e-14)
        assert_allclose(cov["x_scores"], [[np.sqrt(5)], [0], [-np.sqrt(5)]], atol=1e-14)
        assert_allclose(cov["y_scores"], [[1], [0], [-1]], atol=1e-14)

    def test_unequal_groups_equal_cells(self):
        y = [[-1], [1], [-1], [0], [1]]
        fit = behavior(y, y, list("abcde"), ["small"]*2+["large"]*3, ["one"]*5)
        assert_allclose(fit["r"], [[1], [1]], atol=1e-14)
        assert_allclose(fit["s"], [np.sqrt(2)], atol=1e-14)

    def test_repeated_conditions_and_explicit_indices(self):
        subjects = ["s2", "s1", "s2", "s1"]
        conditions = ["a", "b", "b", "a"]
        group = ["g"]*4
        x = [[2, 4], [3, -6], [4, -8], [1, 2]]
        y = [[2], [1], [2], [1]]
        fit = behavior(x, y, subjects, group, conditions)
        assert_allclose(fit["r"], [[1, 1], [1, -1]], atol=1e-14)
        assert_allclose(fit["s"], [np.sqrt(2)]*2, atol=1e-14)
        perm = subject_rows(subjects, group, conditions, {"s1":"s2", "s2":"s1"})
        assert_array_equal(perm, [3, 2, 1, 0])
        boot = subject_rows(subjects, group, conditions, {"s1":"s1", "s2":"s1"}, True)
        assert_array_equal(boot, [3, 1, 1, 3])
        with self.assertRaisesRegex(ValueError, "repeats"):
            subject_rows(subjects, group, conditions, {"s1":"s1", "s2":"s1"})

    def test_task_and_fixed_contrast(self):
        # No within-cell variance, but a real condition difference: retain it.
        fit = task([[1, 2], [1, 2], [3, 6], [3, 6]],
                   ["a", "b", "a", "b"], ["g"]*4, ["a", "a", "b", "b"])
        assert_allclose(fit["r"], [[-1, -2], [1, 2]])
        assert_allclose(fit["s"], [np.sqrt(10), 0], atol=1e-14)
        fixed = contrasts(fit, [[-1], [1]])
        assert_allclose(fixed["pattern"], [[np.sqrt(2)], [2*np.sqrt(2)]])
        with self.assertRaisesRegex(ValueError, "sum to zero"):
            contrasts(fit, [[1], [1]])
        with self.assertRaisesRegex(ValueError, "dependent"):
            contrasts(fit, [[-1, -2], [1, 2]])

    def test_exact_null_and_degenerate(self):
        fit = behavior([[-1], [0], [1]], [[1], [-2], [1]], list("abc"), ["g"]*3, ["c"]*3)
        assert_allclose(fit["r"], 0, atol=1e-14)
        zero = decompose(np.zeros((2, 3)))
        self.assertEqual(zero["rank"], 0)
        self.assertTrue(np.isnan(zero["fraction"]).all())
        near = decompose(np.diag([1, 1-1e-12, 1e-12]))
        self.assertEqual(near["rank"], 2)
        assert_allclose(near["v"][:, :2] @ near["v"][:, :2].T, np.diag([1, 1, 0]))

    def test_invalid_data_and_layouts(self):
        args = (list("abc"), ["g"]*3, ["c"]*3)
        with self.assertRaisesRegex(ValueError, "row 2, column 1"):
            behavior([[1], [2], [3]], [[1], [np.nan], [3]], *args)
        with self.assertRaisesRegex(ValueError, "constant column"):
            behavior([[1], [2], [3]], [[1], [1], [1]], *args)
        with self.assertRaisesRegex(ValueError, "no nonconstant"):
            behavior([[1], [1], [1]], [[1], [2], [3]], *args)
        with self.assertRaisesRegex(ValueError, "subject a: duplicate"):
            cells(["a", "a"], ["g", "g"], ["c", "c"])
        with self.assertRaisesRegex(ValueError, "subject b: missing"):
            cells(["a", "a", "b"], ["g"]*3, ["one", "two", "one"])
        with self.assertRaisesRegex(ValueError, "inconsistent group"):
            cells(["a", "a"], ["g", "h"], ["one", "two"])
        with self.assertRaisesRegex(ValueError, "at least two conditions"):
            task([[1], [2], [3]], *args)

    def test_row_order_and_group_boundaries(self):
        subjects = ["a", "b", "c", "a", "b", "c"]
        group = ["g"]*6
        condition = ["one"]*3+["two"]*3
        x = np.array([[1, 3], [2, 1], [4, 2], [3, 6], [5, 3], [8, 4]])
        y = np.array([[1], [3], [2], [2], [4], [3]])
        fit = behavior(x, y, subjects, group, condition)
        order = np.array([1, 3, 0, 4, 5, 2])
        shuffled = behavior(x[order], y[order], [subjects[i] for i in order],
                            group, [condition[i] for i in order])
        assert_allclose(shuffled["r"], fit["r"], atol=1e-14)
        assert_allclose(shuffled["x_scores"], fit["x_scores"][order], atol=1e-14)
        assert_allclose(shuffled["y_scores"], fit["y_scores"][order], atol=1e-14)
        with self.assertRaisesRegex(ValueError, "invalid source"):
            subject_rows(list("abcd"), ["g", "g", "h", "h"], ["one"]*4,
                         dict(zip("abcd", "cbad")))


if __name__ == "__main__":
    unittest.main()
