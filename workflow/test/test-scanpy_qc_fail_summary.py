# --------------------------------------------------------------------------------------
#
#    test-scanpy_qc_fail_summary.py
#    - Used in scanpy_clustering.ipynb
#
# --------------------------------------------------------------------------------------

from scanpy_utils import qc_fail_summary


def test_one_row_per_sample_with_all_reasons():
    out = qc_fail_summary({"low_counts": ["1", "2"], "kinship_dup": ["2"], "fail_het": ["3"]})
    assert out["sample"].tolist() == ["1", "2", "3"]
    assert out["reason"].tolist() == ["low_counts", "low_counts, kinship_dup", "fail_het"]


def test_reasons_follow_category_order():
    out = qc_fail_summary({"b": ["x"], "a": ["x"]})
    assert out.loc[0, "reason"] == "b, a"


def test_sample_listed_twice_in_one_category():
    out = qc_fail_summary({"a": ["x", "x"]})
    assert out.loc[0, "reason"] == "a, a"
