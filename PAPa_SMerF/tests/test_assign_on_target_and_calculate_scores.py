import pandas as pd
from pandas.testing import assert_frame_equal
from PAPa_SMerF import (
    assign_on_target_and_calculate_scores,
)
import os


def test_assign_on_target_and_calculate_scores():
    test_guide_seq_dict = {
        "D12_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 30, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 8, 7],
            }
        ),
        "D14_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 40, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 3, 7],
            }
        ),
    }
    expected_output_dict = {
        "D12_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 30, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 8, 7],
                "on_target": [True, False, False, False, False],
                "GUIDE-seq score": [1, 0.3, 0.4, 0.5, 0.1],
            }
        ),
        "D14_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 40, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 3, 7],
                "on_target": [True, False, False, False, False],
                "GUIDE-seq score": [1, 0.4, 0.4, 0.5, 0.1],
            }
        ),
    }
    actual_output_dict = (
        assign_on_target_and_calculate_scores.assign_on_target_and_calculate_scores(
            test_guide_seq_dict
        )
    )
    for key in expected_output_dict:
        assert_frame_equal(actual_output_dict[key], expected_output_dict[key])


def test_assign_on_target_and_get_counts():
    test_df = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40, 50, 10],
            "total_mm_plus_indel_bases": [0, 1, 2, 3, 4],
        }
    )
    sample = "D12_S1"
    expected_output = 1
    output = assign_on_target_and_calculate_scores.assign_on_target_and_get_counts(
        test_df, sample
    )
    assert output == expected_output


def test_assign_on_target_and_get_counts_no_on_target_sites():
    test_df = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40, 50, 10],
            "total_mm_plus_indel_bases": [1, 1, 2, 3, 4],
        }
    )
    sample = "D12_S1"
    expected_output = 0
    output = assign_on_target_and_calculate_scores.assign_on_target_and_get_counts(
        test_df, sample
    )
    assert output == expected_output


def test_calculate_guide_seq_scores():
    test_df = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40, 50, 10],
            "total_mm_plus_indel_bases": [0, 1, 2, 3, 4],
            "on_target": [True, False, False, False, False],
        }
    )
    expected_output = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40, 50, 10],
            "total_mm_plus_indel_bases": [0, 1, 2, 3, 4],
            "on_target": [True, False, False, False, False],
            "GUIDE-seq score": [1, 0.3, 0.4, 0.5, 0.1],
        }
    )
    output = assign_on_target_and_calculate_scores.calculate_guide_seq_scores(test_df)
    assert_frame_equal(output, expected_output)
