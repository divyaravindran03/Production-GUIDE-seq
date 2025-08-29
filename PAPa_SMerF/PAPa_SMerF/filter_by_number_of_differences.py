import pandas as pd
import logging
import os


def filter_by_number_of_differences(
    guide_seq_dict: dict, difference_cutoff: int, output_dir: str
) -> pd.DataFrame:
    """Filter sites by number of differences
    Args:
        guide_seq_dict (dict): Dictionary of guide-seq sites dataframes
        difference_cutoff (int): number of differences to filter by
        output_dir (str): output directory
    Returns:
        scored_guide_seq_dict (dict): Dictionary of guide-seq sites dataframes with scores
    """
    os.mkdir(f"{output_dir}/filter_by_mismatch_number")
    counts_df_list = []
    filtered_guide_seq_dict = {}
    for sample, sites_df in guide_seq_dict.items():
        filtered_df = sites_df[
            sites_df["total_mm_plus_indel_bases"] <= difference_cutoff
        ]
        counts_df = get_counts_df(sites_df, filtered_df, sample, difference_cutoff)
        counts_df_list.append(counts_df)
        filtered_guide_seq_dict[sample] = filtered_df
    final_counts_df = pd.concat(counts_df_list, axis=1)
    final_counts_df.to_csv(
        f"{output_dir}/filter_by_mismatch_number/filtering_counts.tsv", sep="\t"
    )
    return filtered_guide_seq_dict


def get_counts_df(
    sites_df: pd.DataFrame,
    filtered_df: pd.DataFrame,
    sample: str,
    difference_cutoff: int,
) -> pd.DataFrame:
    """Get counts of sites in a dataframe to show how many sites were filtered
    Args:
        sites_df (pd.DataFrame): DataFrame of sites file
        filtered_df (pd.DataFrame): DataFrame of sites file with sites with differences above a certain cutoff removed
        sample (str): sample name
        difference_cutoff (int): score to use to seperate tier 1 and 2a from 2b and 3
    Returns:
        counts_df (pd.DataFrame): DataFrame with counts of sites
    """
    sites_df = sites_df.shape[0]
    total_sites_with_fewer_mismatches = filtered_df.shape[0]
    total_on_target_sites = filtered_df[filtered_df["on_target"]].shape[0]
    index_list = [
        f"# Loci",
        f"# Loci < {difference_cutoff} Differences",
        f"# On-Target Loci",
    ]
    data = {
        sample: [sites_df, total_sites_with_fewer_mismatches, total_on_target_sites]
    }
    counts_df = pd.DataFrame(data, index=index_list)
    return counts_df
