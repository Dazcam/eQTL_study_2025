# --------------------------------------------------------------------------------------
#
#    test-scanpy_all_integer_values.py
#    - Used in scanpy_qc.ipynb
#
# --------------------------------------------------------------------------------------

import numpy as np
import scipy.sparse as sp

from scanpy_utils import all_integer_values


def test_integer_counts():
    assert all_integer_values(sp.csr_matrix(np.array([[0, 2, 0], [5, 0, 1]], dtype=np.float32))) is True


def test_normalised_values():
    assert all_integer_values(sp.csr_matrix(np.array([[0, 2.5, 0], [5, 0, 1]]))) is False


def test_only_top_left_block_checked():
    x = np.zeros((4, 4))
    x[0, 0] = 3
    x[3, 3] = 0.5
    assert all_integer_values(sp.csr_matrix(x), n=2) is True
    assert all_integer_values(sp.csr_matrix(x), n=4) is False


def test_empty_block():
    assert all_integer_values(sp.csr_matrix((3, 3))) is True
