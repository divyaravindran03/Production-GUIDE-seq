import pandas as pd
from pandas.testing import assert_frame_equal
from PAPa_SMerF import (
    filter_by_number_of_differences,
)
import os


def test_filter_by_number_of_differences():
    test_guide_seq_dict = {
        "D12_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 30, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 8, 7],
                "on_target": [True, False, False, False, False],
            }
        ),
        "D14_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 40, 40, 50, 10],
                "total_mm_plus_indel_bases": [0, 1, 2, 3, 7],
                "on_target": [True, False, False, False, False],
            }
        ),
    }
    test_difference_cutoff = 6
    expected_output_dict = {
        "D12_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 30, 40],
                "total_mm_plus_indel_bases": [0, 1, 2],
                "on_target": [True, False, False],
            }
        ),
        "D14_S1": pd.DataFrame(
            data={
                "bi.sum.mi": [100, 40, 40, 50],
                "total_mm_plus_indel_bases": [0, 1, 2, 3],
                "on_target": [True, False, False, False],
            }
        ),
    }
    actual_output_dict = (
        filter_by_number_of_differences.filter_by_number_of_differences(
            test_guide_seq_dict, test_difference_cutoff, "test_outputs"
        )
    )
    for key in expected_output_dict:
        assert_frame_equal(actual_output_dict[key], expected_output_dict[key])


def test_get_counts_df():
    test_sites_df = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40, 50, 10],
            "total_mm_plus_indel_bases": [0, 1, 2, 3, 4],
            "on_target": [True, False, False, False, False],
        }
    )
    test_filtered_df = pd.DataFrame(
        {
            "bi.sum.mi": [100, 30, 40],
            "total_mm_plus_indel_bases": [0, 1, 2],
            "on_target": [True, False, False],
        }
    )
    expected_output = pd.DataFrame(
        {
            "D12_S1": [5, 3, 1],
        },
        index=["# Loci", "# Loci < 2 Differences", "# On-Target Loci"],
    )
    output = filter_by_number_of_differences.get_counts_df(
        test_sites_df, test_filtered_df, "D12_S1", 2
    )
    assert_frame_equal(output, expected_output)
