"""The two quantities added in 1.6.1: the area under the curve and the local exponent."""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from run_review import auc, local_alpha                                   # noqa: E402


def test_auc_orientation_and_ties():
    assert auc([0.1, 0.2, 0.8, 0.9], [1, 1, 0, 0]) == 1.0
    assert auc([0.9, 0.8, 0.2, 0.1], [1, 1, 0, 0]) == 0.0
    assert auc([0.5, 0.5, 0.5, 0.5], [1, 0, 1, 0]) == 0.5
    assert np.isnan(auc([0.1, 0.2], [1, 1]))


def test_local_exponent():
    a = local_alpha([2.0, 5.0, 10.0, 30.0])
    assert a[0] == 0.5                                # below the cutoff the viscosity is constant
    assert 0.40 < a[1] < 0.42 and 0.40 < a[2] < 0.42  # limit near 0.29 in capillaries
    assert abs(a[3] - 0.5) < 0.01                     # and back to 1/4 at 30 micron
