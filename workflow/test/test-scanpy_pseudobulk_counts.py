# --------------------------------------------------------------------------------------
#
#    test-scanpy_pseudobulk_counts.py
#    - Used in scanpy_pseudobulk.ipynb and scanpy_subclustering.ipynb
#
# --------------------------------------------------------------------------------------

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from scanpy_utils import pseudobulk_counts


def toy():
    x = sp.csr_matrix(np.array([[1, 0, 2],
                                [3, 1, 0],
                                [0, 5, 1],
                                [2, 2, 2]], dtype=np.float32))
    obs = pd.DataFrame({"sample": ["b", "a", "b", "c"]}, index=[f"cell{i}" for i in range(4)])
    var = pd.DataFrame(index=["g1", "g2", "g3"])
    return ad.AnnData(X=x, obs=obs, var=var)


def test_sums_per_sample_in_first_appearance_order():
    out = pseudobulk_counts(toy(), {"a", "b", "c"})
    assert out.index.tolist() == ["b", "a", "c"]
    assert out.columns.tolist() == ["g1", "g2", "g3"]
    assert out.loc["b"].tolist() == [1, 5, 3]
    assert out.loc["a"].tolist() == [3, 1, 0]
    assert out.loc["c"].tolist() == [2, 2, 2]


def test_samples_without_genotypes_dropped():
    out = pseudobulk_counts(toy(), {"a", "c", "z"})
    assert out.index.tolist() == ["a", "c"]


def test_no_sample_with_genotypes():
    assert pseudobulk_counts(toy(), {"z"}) is None


def test_counts_keep_float32():
    out = pseudobulk_counts(toy(), {"a"})
    assert out.dtypes.unique().tolist() == [np.dtype("float32")]
