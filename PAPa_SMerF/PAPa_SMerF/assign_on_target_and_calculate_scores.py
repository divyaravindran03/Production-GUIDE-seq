import pandas as pd
import logging
import os


def assign_on_target_and_calculate_scores(guide_seq_dict: dict) -> pd.DataFrame:
    """Assign on-target status to sites and calculate GUIDE-seq scores
    Args:
        guide_seq_dict (dict): dictionary of sites DataFrames
    Returns:
        scored_guide_seq_dict (dict): dictionary of sites DataFrames with GUIDE-seq scores
    """
    scored_guide_seq_dict = {}
    for sample, sites_df in guide_seq_dict.items():
        total_on_target_sites = assign_on_target_and_get_counts(sites_df, sample)
        sites_df_with_scores = calculate_guide_seq_scores(sites_df)
        scored_guide_seq_dict[sample] = sites_df_with_scores
    return scored_guide_seq_dict


def assign_on_target_and_get_counts(sites_df: pd.DataFrame, sample: str) -> None:
    """Assign on-target status to sites and get counts of on-target sites
    Args:
        sites_df (pd.DataFrame): DataFrame of sites file
        sample (str): sample name
    Returns:
        total_on_target_sites (int): number of on-target sites
    """
    sites_df.loc[sites_df["total_mm_plus_indel_bases"] == 0, "on_target"] = True
    sites_df.loc[sites_df["total_mm_plus_indel_bases"] != 0, "on_target"] = False
    sites_df["on_target"] = sites_df["on_target"].astype(bool)
    total_on_target_sites = sites_df[sites_df["on_target"]].shape[0]
    if total_on_target_sites == 0:
        logging.error(f"No on-target sites found for {sample}!!!")
    if total_on_target_sites > 1:
        logging.error(f"More than one on-target site found for {sample}!!!")
    return total_on_target_sites


def calculate_guide_seq_scores(sites_df: pd.DataFrame) -> pd.DataFrame:
    """Calculate GUIDE-seq scores for a dataframe of sites
    Args:
        sites_df (pd.DataFrame): DataFrame of sites file
    Returns:
        sites_df (pd.DataFrame): DataFrame of sites file with GUIDE-seq scores added
    """
    on_target_read_counts = sites_df.loc[
        sites_df["on_target"], "bi.sum.mi"
    ].values.item()
    sites_df["GUIDE-seq score"] = sites_df["bi.sum.mi"] / on_target_read_counts
    return sites_df
