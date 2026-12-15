# --------------------------------------------------------------------------------------
#
#    test-scanpy_build_sex_table.py
#    - Used in scanpy_clustering.ipynb
#
# --------------------------------------------------------------------------------------

import numpy as np
import pandas as pd
import pytest

from scanpy_utils import build_sex_table


@pytest.fixture
def inputs(tmp_path):
    meta = pd.DataFrame({
        "Sample ID": ["1", "2", "3", "4", "5", "6 (A)", "7"],
        "Other":     ["x"] * 7,
        "PCW":       [12, 13, "1st tri ? ", np.nan, 15, 16, 17],
        "Sex":       ["F", "M", "F", "M", "F", "M", "F"],
    })
    xlsx = tmp_path / "meta.xlsx"
    with pd.ExcelWriter(xlsx, engine="openpyxl") as w:
        pd.DataFrame({"a": [1]}).to_excel(w, sheet_name="Sheet1", index=False)
        meta.to_excel(w, sheet_name="Sheet2", index=False)
    exp = pd.DataFrame({
        "Sample_ID":     ["1", "2", "3", "4", "5", "6_A", "7_FC"],
        "Predicted_Sex": ["Female", "Male", "Male", "Ambiguous", "Male", "Male", "Female"],
        "Sex_Numeric":   [2, 1, 1, 0, 1, 1, 2],
    })
    csv = tmp_path / "sex.csv"
    exp.to_csv(csv, index=False)
    sexcheck = tmp_path / "x.sexcheck"
    sexcheck.write_text("FID IID PEDSEX SNPSEX STATUS F\n"
                        "1 1 0 0 OK 0.05\n2 2 0 0 OK 0.95\n3 3 0 0 OK 0.9\n"
                        "4 4 0 0 OK 0.5\n5 5 0 0 OK 0.1\n6_A 6_A 0 0 OK 0.85\n")
    return xlsx, csv, sexcheck


def run(inputs):
    xlsx, csv, sexcheck = inputs
    meta_tbl, final = build_sex_table(str(xlsx), str(csv), str(sexcheck))
    return meta_tbl, final.set_index("sample")


def test_sample_ids_and_columns(inputs):
    meta_tbl, final = run(inputs)
    assert meta_tbl.columns.tolist() == ["sample", "PCW", "Sex"]
    assert "6_A" in final.index


def test_final_calls(inputs):
    _, final = run(inputs)
    assert final.loc["1", "sex_final"] == "F"   # three F
    assert final.loc["2", "sex_final"] == "M"   # three M
    assert final.loc["3", "sex_final"] == "M"   # meta F, exp M, geno M
    assert final.loc["4", "sex_final"] == "A"   # meta M, exp A, geno missing (F = 0.5)
    assert final.loc["5", "sex_final"] == "F"   # meta F, exp M, geno F
    assert final.loc["6_A", "sex_final"] == "M"
    assert final.loc["7", "sex_final"] == "A"   # only the metadata call (no exp or geno match)


def test_codes_and_counts(inputs):
    _, final = run(inputs)
    assert final["sex_code"].to_dict() == {"1": 2, "2": 1, "3": 1, "4": 0, "5": 2, "6_A": 1, "7": 0}
    assert final.loc["3", "f_count"] == 1 and final.loc["3", "m_count"] == 2
    assert pd.isna(final.loc["4", "sex_geno"])
