"""Scientific checks for the chapter table exporter. Run with NumPy and NiBabel."""

import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import nibabel as nib
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples" / "isc"))
import plot_isc


class WindowTableTest(unittest.TestCase):
    def test_inclusive_bounds_nonunit_tr_named_bricks_and_run_tail(self):
        with tempfile.TemporaryDirectory() as tmp:
            data = Path(tmp)
            bundle = data / "window_models.isc"
            bundle.mkdir()
            (bundle / "jobs.tsv").write_text("SelectionID\tFitPrefix\ns1\tfit.nii\n")
            (data / "windows.selection_summary.txt").write_text(
                "Requested intervals (before window expansion; nominal coordinates)\n"
                "Run\tStartTR\tStopTR\n1\t0\t6\n\n")
            (data / "windows.selections.tsv").write_text(
                "SelectionID\tRole\tRun\tStartTR\tStopTR\tTRSeconds\n"
                "s1\twindow\t1\t1\t4\t2\ns1\twindow\t1\t1\t4\t2\n")
            (data / "windows.bricks.tsv").write_text(
                "SelectionID\tKind\tFile\tBrick\tLabel\n"
                "s1\tresult\twin.nii\t1\tISC_high\ns1\tresult\twin.nii\t0\tISC_low\n")
            values = np.array([[[[0.0, -0.25]]]], dtype="float32")
            nib.save(nib.Nifti1Image(values, np.eye(4)), data / "win.nii")
            with patch.object(plot_isc, "coefficients", return_value=[-0.1]) as fit:
                runs, trs = plot_isc.window_data(data, [0, 0, 0])
            fit.assert_called_once_with(bundle / "fit.nii", [0, 0, 0], ["HHminusLL"])
            self.assertEqual(trs, {1: 2})
            duration, rows = runs[1]
            self.assertEqual(duration, 14)
            np.testing.assert_allclose(rows, [[2, 10, 5, -0.25, 0, -0.1]])

    def test_voxel_uses_affine_and_rejects_outside_or_off_grid_points(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "sample.nii"
            data = np.arange(8, dtype="float32").reshape((2, 2, 2))
            affine = np.diag([-2., 2., 2., 1.])
            nib.save(nib.Nifti1Image(data, affine), path)
            self.assertEqual(plot_isc.voxel(path, [-2, 0, 2]).tolist(), [5])
            for coordinate in [[2, 0, 0], [-1, 0, 0]]:
                with self.assertRaises(ValueError):
                    plot_isc.voxel(path, coordinate)


if __name__ == "__main__":
    unittest.main()
