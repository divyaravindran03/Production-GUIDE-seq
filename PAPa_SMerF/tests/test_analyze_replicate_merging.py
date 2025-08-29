import pandas as pd
from pandas.testing import assert_frame_equal
from PAPa_SMerF import (
    analyze_replicate_merging
)
import os

def test_add_number_replicates_for_loci():
    os.mkdir('test_outputs')
    os.mkdir('test_outputs/analyze_replicate_merging')
    # Sample data
    data = {
        'GUIDE-seq score_1': [0.5, 0.7, None],
        'GUIDE-seq score_2': [0.6, None, None],
        'GUIDE-seq score_3': [None, 0.8, 0.9]
    }
    df = pd.DataFrame(data)

    # Expected output
    expected_data = {
        'GUIDE-seq score_1': [0.5, 0.7, None],
        'GUIDE-seq score_2': [0.6, None, None],
        'GUIDE-seq score_3': [None, 0.8, 0.9],
        'Number of Replicates': [2, 2, 1]
    }
    expected_df = pd.DataFrame(expected_data)

    # Run the function
    result_df = analyze_replicate_merging.add_number_replicates_for_loci(df)

    # Assert the result matches the expected output
    assert_frame_equal(result_df, expected_df)

def test_generate_replicate_summary_tables():
    # Sample data
    test_df1 = pd.DataFrame(data={'Number of Replicates':[1,2,2,3,3,1,1,1,3,2]})
    test_df2 = pd.DataFrame(data={'Number of Replicates':[2,2,3,3,3,3,3,2,3,3]})
    new_top_tier_sites_dict = {
        'Donor1': test_df1,
        'Donor2': test_df2
    }
    output_dir = 'test_outputs'
    os.mkdir(f"{output_dir}/merging_donor_replicates")
    # Run the function
    summary_table = analyze_replicate_merging.generate_replicate_summary_tables(new_top_tier_sites_dict, output_dir)
    # Expected output
    expected_data = {
        'Donor': ['Donor1', 'Donor2'],
        'Total Sites': [10, 10],
        '1 Replicates': ['4 (40.00%)', '0 (0.00%)'],
        '2 Replicates': ['3 (30.00%)', '3 (30.00%)'],
        '3 Replicates': ['3 (30.00%)', '7 (70.00%)']
    }
    expected_df = pd.DataFrame(expected_data)
    print(expected_df.columns)
    print(summary_table.columns)
    # Assert the result matches the expected output
    assert_frame_equal(summary_table, expected_df)