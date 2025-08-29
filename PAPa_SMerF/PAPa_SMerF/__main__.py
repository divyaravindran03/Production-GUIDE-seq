from assign_on_target_and_calculate_scores import assign_on_target_and_calculate_scores
from filter_by_number_of_differences import filter_by_number_of_differences
from merge_donor_replicates_guide_seq import merge_donor_replicates_guide_seq
from read_guide_seq_files import get_input_dict
import logging
import argparse
import os

help_string = """PAPa_SMerF: Post  Alignment Processing Scoring Merging and Filtering for GUIDE-seq"""

if __name__ == "__main__":
    parser = argparse.ArgumentParser(help_string)
    parser.add_argument(
        "--input_dir",
        type=str,
        help="folder with guide-seq input files",
    )
    parser.add_argument(
        "--difference_cutoff",
        type=int,
        help="Max Total Mismatches/Gaps to Filter Based On, Default: 6",
        default=6,
    )
    parser.add_argument(
        "--output_dir",
        type=str,
        help="folder to create without output files",
    )
    parser.add_argument(
        "--sample_info_sheet",
        type=str,
        help="tsv of sample info sheet",
    )
    args = parser.parse_args()
    os.mkdir(args.output_dir)
    logging.basicConfig(
        filename=(f"{args.output_dir}/PAPa_SMerF.log"),
        encoding="utf-8",
        level=logging.INFO,
        format="%(asctime)s %(levelname)-8s %(message)s",
    )
    guide_seq_dict = get_input_dict(args.input_dir)
    guide_seq_dict = assign_on_target_and_calculate_scores(guide_seq_dict)
    # Filter and Calculate GUIDE-seq Scores
    guide_seq_dict = filter_by_number_of_differences(
        guide_seq_dict, args.difference_cutoff, args.output_dir
    )
    guide_seq_dict = merge_donor_replicates_guide_seq(guide_seq_dict, args.output_dir)
