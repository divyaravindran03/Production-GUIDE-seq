import pandas as pd
from pandas.testing import assert_frame_equal
from PAPa_SMerF import (
    merge_donor_replicates_guide_seq,
)
import os
import logging

def test_write_logging_statements_for_donor_sample_set(caplog):
    with caplog.at_level(logging.INFO):
        merge_donor_replicates_guide_seq.write_logging_statements_for_donor_sample_set(
            "D10", ["D10_S1", "D10_S2"], "D10_S1"
        )
    assert any(
        "Merging replicates for donor-set D10" in message for message in caplog.messages
    )
    assert any(
        "Samples: ['D10_S1', 'D10_S2']" in message for message in caplog.messages
    )
    assert any(
        "Sample with the most sites (used as backbone for merging): D10_S1" in message for message in caplog.messages
    )


def test_write_sample_bedfiles():
    df1 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.1, 0.2, 0.3],
            "bi.sum.mi": [1000,2000,3000],
        }
    )
    df2 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.4, 0.5, 0.6],
            "bi.sum.mi": [4000,5000,6000],
        }
    )
    test_samples_dict = {"D10_S1": df1, "D10_S2": df2}
    output_dir = "test_outputs/merging_donor_replicates/D10"
    os.mkdir(output_dir)
    expected_output = {
        "D10_S1":f"{output_dir}/D10_S1.bed",
        "D10_S2": f"{output_dir}/D10_S2.bed",
    }
    actual_output = merge_donor_replicates_guide_seq.write_sample_bedfiles(
        test_samples_dict, output_dir
    )
    assert actual_output.keys() == expected_output.keys()
    for sample in expected_output:
        assert actual_output[sample] == expected_output[sample]
        # Check if the file exists
        assert os.path.exists(actual_output[sample])

def test_add_sample_names_to_columns():
    df1 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.1, 0.2, 0.3],
        }
    )
    df2 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.4, 0.5, 0.6],
        }
    )
    test_samples_dict = {"D10_S1": df1, "D10_S2": df2}
    expected_output = {
        "D10_S1": pd.DataFrame(
            {
                "chromosome": ["chr1", "chr1", "chr1"],
                "coordinate_start": [100, 200, 300],
                "coordinate_end": [150, 250, 350],
                "guide_id_D10_S1": ["site1", "site2", "site3"],
                "strand": ["+", "-", "+"],
                "GUIDE-seq score_D10_S1": [0.1, 0.2, 0.3],
            }
        ),
        "D10_S2": pd.DataFrame(
            {
                "chromosome": ["chr1", "chr1", "chr3"],
                "coordinate_start": [100, 200, 300],
                "coordinate_end": [150, 250, 350],
                "guide_id_D10_S2": ["site1", "site2", "site3"],
                "strand": ["+", "-", "+"],
                "GUIDE-seq score_D10_S2": [0.4, 0.5, 0.6],
            }
        ),
    }
    actual_output = merge_donor_replicates_guide_seq.add_sample_names_to_columns(test_samples_dict) 
    assert actual_output.keys() == expected_output.keys()
    for sample in expected_output:
        assert_frame_equal(actual_output[sample], expected_output[sample])
        # Check if the column names are modified correctly
        assert f"guide_id_{sample}" in actual_output[sample].columns
        assert f"GUIDE-seq score_{sample}" in actual_output[sample].columns


def test_get_intersect_df():
    df1 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.1, 0.2, 0.3],
            "bi.sum.mi": [1000, 2000, 3000],
        }
    )
    df2 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": ["site1", "site2", "site3"],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.4, 0.5, 0.6],
            "bi.sum.mi": [4000, 5000, 6000],
        }
    )
    test_intersect_df = pd.DataFrame(
        {
            "guide_id_D10_S1": [
                "site1",
                "site2",
            ],
            "guide_id_D10_S2": [
                "site1",
                "site2",
            ],
            "umi_read_counts_D10_S1": [1000, 2000],
            "umi_read_counts_D10_S2": [4000, 5000],
            "GUIDE-seq score_D10_S1": [
                0.1,
                0.2,
            ],
            "GUIDE-seq score_D10_S2": [0.4, 0.5],
        }
    )
    output_dir = "test_outputs"
    test_bedfile_path_list = [
        f"{output_dir}/merging_donor_replicates/D10/D10_S1.bed",
        f"{output_dir}/merging_donor_replicates/D10/D10_S2.bed",
    ]
    expected_output = test_intersect_df
    actual_output = merge_donor_replicates_guide_seq.get_intersect_df(
        output_dir, test_bedfile_path_list, ["D10_S1", "D10_S2"], "D10"
    )
    assert_frame_equal(actual_output, expected_output)


def test_assembled_merged_df():
    df1 = pd.DataFrame(
        {
            "guide_id_D10_S1": [1, 2, 3],
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "GUIDE-seq score_D10_S1": [0.1, 0.2, 0.3],
            "umi_read_counts_D10_S1": [100, 200, 300],
        }
    )
    df2 = pd.DataFrame(
        {
            "guide_id_D10_S2": [1, 2, 3],
            "chromosome": ["chr1", "chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "GUIDE-seq score_D10_S2": [0.4, 0.5, 0.6],
            "umi_read_counts_D10_S2": [400, 500, 600],
        }
    )
    test_intersect_df = pd.DataFrame(
        {
            "guide_id_D10_S1": [1, 2],
            "guide_id_D10_S2": [1, 2],
            "GUIDE-seq score_D10_S1": [0.1, 0.2],
            "GUIDE-seq score_D10_S2": [0.4, 0.5],
            "umi_read_counts_D10_S1": [100, 200],
            "umi_read_counts_D10_S2": [400, 500],
        }
    )
    test_samples_dict = {"D10_S1": df1, "D10_S2": df2}
    expected_output = pd.DataFrame(
        {
            "guide_id_D10_S1": [1, 2, None, 3],
            "chromosome": ["chr1", "chr1", "chr3", "chr1"],
            "coordinate_start": [100, 200, 300, 300],
            "coordinate_end": [150, 250, 350, 350],
            "GUIDE-seq score_D10_S1": [0.1, 0.2, None, 0.3],
            "umi_read_counts_D10_S1": [100, 200, None, 300],
            "guide_id_D10_S2": [1, 2, 3, None],
            "GUIDE-seq score_D10_S2": [0.4, 0.5, 0.6, None],
            "umi_read_counts_D10_S2": [400, 500, 600, None],
            "GUIDE-seq score": [0.4, 0.5, 0.6, 0.3],
        }
    )
    actual_output = merge_donor_replicates_guide_seq.assembled_merged_df(
        test_intersect_df, test_samples_dict, "D10_S1"
    )
    # Sort dataframes before comparing
    actual_output = actual_output.sort_values(
        by=["guide_id_D10_S1", "guide_id_D10_S2"]
    ).reset_index(drop=True)
    expected_output = expected_output.sort_values(
        by=["guide_id_D10_S1", "guide_id_D10_S2"]
    ).reset_index(drop=True)
    print(actual_output)
    print(expected_output)
    assert_frame_equal(actual_output, expected_output)


def test_perform_secondary_merges():
    output_dir = "test_outputs"
    df1 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": [1,2,3],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.1, 0.2, 0.3],
            "bi.sum.mi": [1000, 2000, 3000],
        }
    )
    df2 = pd.DataFrame(
        {
            "chromosome": ["chr1","chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": [1,2,4],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.4, 0.5, 0.6],
            "bi.sum.mi": [4000, 5000, 6000],
        }
    )
    df3 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr3"],
            "coordinate_start": [100,300],
            "coordinate_end": [150, 350],
            "guide_id": [1,3],
            "strand": ["+", "+"],
            "GUIDE-seq score": [0.7, 0.9],
            "bi.sum.mi": [7000, 9000],
        }
    )
    other_samples_to_write = {"D10_S2": df2, "D10_S3": df3}
    output_dir = "test_outputs/merging_donor_replicates/D10"
    merge_donor_replicates_guide_seq.write_sample_bedfiles(other_samples_to_write, output_dir)
    
    test_intersect_df = pd.DataFrame(
        {
            "guide_id_D10_S1": [1,2],
            "guide_id_D10_S2": [1,2],
            "guide_id_D10_S3": [1, None],
            "umi_read_counts_D10_S1": [1000, 2000],
            "umi_read_counts_D10_S2": [4000, 5000],
            "umi_read_counts_D10_S3": [7000, None],

            "GUIDE-seq score_D10_S1": [0.1, 0.2],
            "GUIDE-seq score_D10_S2": [0.4, 0.5],
            "GUIDE-seq score_D10_S3": [0.7, None],
        }
    )
    other_samples_dict = {
        "D10_S3": f"{output_dir}/D10_S3.bed",
        "D10_S2": f"{output_dir}/D10_S2.bed",
    }
    
    expected_output = pd.DataFrame(
        {
            "guide_id_D10_S1": [1,2, None],
            "guide_id_D10_S2": [1,2, 4],
            "guide_id_D10_S3": [1, None, 3],
            "umi_read_counts_D10_S1": [1000, 2000, None],
            "umi_read_counts_D10_S2": [4000, 5000, 6000],
            "umi_read_counts_D10_S3": [7000, None, 9000],
            "GUIDE-seq score_D10_S1": [0.1, 0.2, None],
            "GUIDE-seq score_D10_S2": [0.4, 0.5, 0.6],
            "GUIDE-seq score_D10_S3": [0.7, None, 0.9],
        }
    )
    
    actual_output = merge_donor_replicates_guide_seq.perform_secondary_merges(output_dir, other_samples_dict, "D10", test_intersect_df)
    print(actual_output)
    print(expected_output)
    assert_frame_equal(actual_output, expected_output)

def test_get_three_guide_intersect_df():
    df1 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr1", "chr1"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": [1,2,3],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.1, 0.2, 0.3],
            "bi.sum.mi": [1000, 2000, 3000],
        }
    )
    df2 = pd.DataFrame(
        {
            "chromosome": ["chr1","chr1", "chr3"],
            "coordinate_start": [100, 200, 300],
            "coordinate_end": [150, 250, 350],
            "guide_id": [1,2,4],
            "strand": ["+", "-", "+"],
            "GUIDE-seq score": [0.4, 0.5, 0.6],
            "bi.sum.mi": [4000, 5000, 6000],
        }
    )
    df3 = pd.DataFrame(
        {
            "chromosome": ["chr1", "chr3"],
            "coordinate_start": [100,300],
            "coordinate_end": [150, 350],
            "guide_id": [1,3],
            "strand": ["+", "+"],
            "GUIDE-seq score": [0.7, 0.9],
            "bi.sum.mi": [7000, 9000],
        }
    )
    other_samples_to_write = {"D10_S1": df1}
    output_dir = "test_outputs/merging_donor_replicates/D10"
    merge_donor_replicates_guide_seq.write_sample_bedfiles(other_samples_to_write, output_dir)
    bedfile_path_dict = {
        "D10_S1": f"{output_dir}/D10_S1.bed",
        "D10_S3": f"{output_dir}/D10_S3.bed",
        "D10_S2": f"{output_dir}/D10_S2.bed",
    }
    expected_output = pd.DataFrame(
        {
            "guide_id_D10_S1": [1,2, None],
            "guide_id_D10_S2": [1,2, 4],
            "guide_id_D10_S3": [1, None, 3],
            "umi_read_counts_D10_S1": [1000, 2000, None],
            "umi_read_counts_D10_S2": [4000, 5000, 6000],
            "umi_read_counts_D10_S3": [7000, None, 9000],
            "GUIDE-seq score_D10_S1": [0.1, 0.2, None],
            "GUIDE-seq score_D10_S2": [0.4, 0.5, 0.6],
            "GUIDE-seq score_D10_S3": [0.7, None, 0.9],
        }
    )
    actual_output = merge_donor_replicates_guide_seq.get_three_guide_intersect_df(f"{output_dir}", bedfile_path_dict, "D10", "D10_S1")
    # Sort columns before comparing
    actual_output = actual_output[sorted(actual_output.columns)]
    expected_output = expected_output[sorted(expected_output.columns)]
    print(actual_output)
    print(expected_output)
    assert_frame_equal(actual_output, expected_output)
