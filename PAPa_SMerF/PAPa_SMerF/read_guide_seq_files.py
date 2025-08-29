import os
import pandas as pd
import logging


def get_input_dict(input_file_dir: str):
    """Given a folder with all identified off-targets files, create a dictionary with the sample name as key and the dataframe of file contents as values
    Args:
        input_file_dir (str): path to folder with all identified off-targets
    Returns:
        identified_off_targets_dict (dict): dictionary with sample names as keys and dataframes of identified off-targets as values
    """
    suffix = "_identifiedOfftargets_for_annotation_file.txt"
    list_identified_off_targets_files = [
        (input_file_dir + "/" + file)
        for file in os.listdir(input_file_dir)
        if file.endswith(suffix)
    ]
    identified_off_targets_dict = {}
    for file in list_identified_off_targets_files:
        sites_df = pd.read_table(file)
        sample = file.split(suffix)[0].split("/")[-1]
        sites_df["Sample"] = sample
        if not check_file_empty(sites_df, sample):
            identified_off_targets_dict[sample] = sites_df
    identified_off_targets_dict = dict(sorted(identified_off_targets_dict.items()))
    return identified_off_targets_dict


def check_file_empty(sites_df, sample):
    """Check if a dataframe is empty and log a warning if it is
    Args:
        sites_df (pd.DataFrame): DataFrame of sites file
        sample (str): sample name
    Returns:
        True is file is empty
    """
    if sites_df.empty:
        if sample.split("-")[1].startswith("NC"):
            logging.info(
                f"{sample} has no identified off-targets, as expected for a negative control. No outputs written for this sample for this step"
            )
        else:
            logging.warning(
                f"{sample} has no identified off-targets and will be excluded from the analysis"
            )
        return True
    return False
