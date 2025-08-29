import os
import logging
import subprocess
import pandas as pd
from analyze_replicate_merging import (
    generate_replicate_summary_tables,
    add_number_replicates_for_loci,
)


def merge_donor_replicates_guide_seq(
    top_tier_sites_dict: dict, output_dir: str
) -> dict:
    """Merge replicates for the same donor
    Args:
        top_tier_sites_dict (dict): Dictionary where keys are guide names and values are df of scored-annotated sites files with a guide name column
    Returns:
        top_tier_sites_dict (dict): Dictionary where keys are guide names and values are df of scored-annotated sites files with a guide name column
    """
    os.mkdir(f"{output_dir}/merging_donor_replicates")
    donor_dict, nc_dict = get_dict_donors_and_samples(top_tier_sites_dict)
    new_top_tier_sites_dict = {}
    for donor, samples_dict in donor_dict.items():
        print(donor, samples_dict.keys())
        samples_list = list(samples_dict.keys())
        donor_output_dir = f"{output_dir}/merging_donor_replicates/{donor}"
        os.mkdir(donor_output_dir)
        bed_file_path_dict = write_sample_bedfiles(samples_dict, donor_output_dir)
        samples_dict = add_sample_names_to_columns(samples_dict)
        # Find the sample with the most sites
        max_sites_sample = max(samples_dict, key=lambda k: len(samples_dict[k]))
        write_logging_statements_for_donor_sample_set(
            donor, samples_list, max_sites_sample
        )
        if len(samples_list) == 2:
            # If there are 2 samples do simple bedtools interesect
            intersect_df = get_intersect_df(
                donor_output_dir, bed_file_path_dict.values(), samples_list, donor
            )
        elif len(samples_list) > 2:
            # If there are more than 2 samples the sample with the most sites will be used as a baseline for merging
            intersect_df = get_three_guide_intersect_df(
                donor_output_dir, bed_file_path_dict, donor, max_sites_sample
            )
        merged_df = assembled_merged_df(intersect_df, samples_dict, max_sites_sample)
        merged_df = add_number_replicates_for_loci(merged_df)
        merged_df["Donor"] = donor
        merged_df = merged_df.reset_index(drop=True)
        merged_df["guide_id"] = merged_df.index
        merged_df.to_csv(
            f"{donor_output_dir}/{donor}_merged_sites.tsv",
            sep="\t",
            index=False,
        )
        new_top_tier_sites_dict[donor] = merged_df
    generate_replicate_summary_tables(new_top_tier_sites_dict, output_dir)
    return new_top_tier_sites_dict


def get_dict_donors_and_samples(top_tier_sites_dict: dict) -> dict:
    """Get dictionary of donors and samples
    Args:
        top_tier_sites_dict (dict): Dictionary where keys are guide names and values are df of scored-annotated sites files with a guide name column
    Returns:
        donor_dicts (dict): Dictionary where keys are donors and values are dictionaries where keys are samples and values are df of scored-annotated sites files with a guide name column
    """
    donor_dicts = {}
    nc_dict = {}
    for sample, df in top_tier_sites_dict.items():
        rep_number = sample.rsplit("-")[1]
        if rep_number.startswith("NC"):
            nc_dict[sample] = df
        elif rep_number.startswith("S"):
            donor_group_name = (
                sample.rsplit("-")[0]
                + "-"
                + "S"
                + "-"
                + "-".join(sample.split("-")[2:])
            )
            if donor_group_name not in donor_dicts:
                donor_dicts[donor_group_name] = {}
                donor_dicts[donor_group_name][sample] = df
            elif donor_group_name in donor_dicts:
                donor_dicts[donor_group_name][sample] = df
    return donor_dicts, nc_dict


def write_logging_statements_for_donor_sample_set(
    donor: str, samples_list: list, max_sites_sample: str
) -> None:
    """Write logging statements for donor and sample set
    Args:
        donor (str): Donor
        samples_list (list): List of samples
        max_sites_sample (str): Sample with the most sites
    Returns:
        None
    """
    logging.info(f"Merging replicates for donor-set {donor}")
    logging.info(f"Samples: {samples_list}")
    logging.info(f"Number of samples: {len(samples_list)}")
    logging.info(
        f"Sample with the most sites (used as backbone for merging): {max_sites_sample}"
    )
    if len(samples_list) > 3:
        logging.error(
            "This is not currently supported, only 2 or 3 samples can be merged at a time."
        )


def write_sample_bedfiles(samples_dict: dict, donor_output_dir: str) -> dict:
    """Write bedfiles for each sample
    Args:
        samples_dict (dict): Dictionary where keys are samples and values are df of scored-annotated sites files with a guide name column
        output_dir (str): Output directory
    Returns:
        bedfile_path_dict (dict): List of paths to bedfiles with the key being the sample and the value being the path
    """
    bedfile_path_dict = {}
    for (
        sample,
        sample_df,
    ) in samples_dict.items():
        sample_bed = sample_df[
            [
                "chromosome",
                "coordinate_start",
                "coordinate_end",
                "guide_id",
                "strand",
                "GUIDE-seq score",
                "bi.sum.mi",
            ]
        ]
        sample_bed = sample_bed.sort_values(
            by=["chromosome", "coordinate_start", "coordinate_end"]
        ).reset_index(drop=True)
        bedfile_path = f"{donor_output_dir}/{sample}.bed"
        sample_bed.to_csv(bedfile_path, sep="\t", index=False, header=False)
        bedfile_path_dict[sample] = bedfile_path
    return bedfile_path_dict


def add_sample_names_to_columns(samples_dict: dict) -> dict:
    """Add sample names to columns for GUIDE-seq score and guide_id in the samples_dict
    Args:
        samples_dict (dict): Dictionary where keys are samples and values are df of scored-annotated sites files
    Returns:
        samples_dict (dict): Dictionary where keys are samples and values are df of scored-annotated sites files with some column names modified to include the sample name
    """
    for sample, sample_df in samples_dict.items():
        sample_df = sample_df.rename(
            columns={
                "guide_id": f"guide_id_{sample}",
                "GUIDE-seq score": f"GUIDE-seq score_{sample}",
                "bi.sum.mi": f"umi_read_counts_{sample}",
            }
        )
        samples_dict[sample] = sample_df
    return samples_dict


def get_three_guide_intersect_df(
    donor_output_dir: str, bedfile_path_dict: dict, donor: str, max_sites_sample: str
) -> pd.DataFrame:
    """Get intersect dataframe for multiple samples
    Args:
        output_dir (str): Output directory
        bedfile_path_dict (dict): Dictionary where keys are samples and values are paths to bedfiles
        donor (str): Donor
        max_sites_sample (str): Sample with the most sites
    Returns:
        merged_intersect_df (pd.DataFrame): Dataframe of intersected sites for multiple samples"""
    other_samples_dict = {
        k: v for k, v in bedfile_path_dict.items() if k != max_sites_sample
    }
    pairwise_intersect_dfs = []
    # Run bedtools using the max_sites_sample as the baseline for merging. Intersect each other sample with the max_sites_sample
    for sample, bedfile in other_samples_dict.items():
        pairwise_intersect_df = get_intersect_df(
            donor_output_dir,
            [bedfile_path_dict[max_sites_sample], bedfile],
            [max_sites_sample, sample],
            donor,
        )
        pairwise_intersect_dfs.append(pairwise_intersect_df)
    pairwise_intersect_dfs.append(pairwise_intersect_df)
    # Merge the pairwise intersects together
    merged_intersect_df = pairwise_intersect_dfs[0]
    for pairwise_df in pairwise_intersect_dfs[1:]:
        shared_columns = list(
            set(merged_intersect_df.columns) & set(pairwise_df.columns)
        )
        merged_intersect_df = pd.merge(
            merged_intersect_df, pairwise_df, how="outer", on=shared_columns
        )
    # Find intersects between samples other than the max_sites_sample and incorporate them
    merged_intersect_df = perform_secondary_merges(
        donor_output_dir, other_samples_dict, donor, merged_intersect_df
    )
    return merged_intersect_df


def perform_secondary_merges(
    donor_output_dir: str,
    other_samples_dict: dict,
    donor: str,
    merged_intersect_df: pd.DataFrame,
) -> pd.DataFrame:
    """Perform intersect between the two sites that are not the max_sites_sample. If there are new overlaps incorporate them into the table
    Args:
        output_dir (str): Output directory
        other_samples_dict (dict): Dictionary where keys are samples and values are df of scored-annotated sites files with a guide name column
        donor (str): Donor
        merged_intersect_df (pd.DataFrame): Dataframe of intersected sites for multiple samples, using the max site sample as the backbone
    Returns:
        merged_df (pd.DataFrame): Dataframe with merged results"""
    other_samples_intersect = get_intersect_df(
        donor_output_dir,
        list(other_samples_dict.values()),
        list(other_samples_dict.keys()),
        donor,
    )
    # Filter rows where neither guide_id from other_samples_intersect is in merged_intersect_df
    other_samples_intersect = other_samples_intersect[
        ~other_samples_intersect[f"guide_id_{list(other_samples_dict.keys())[0]}"].isin(
            merged_intersect_df[f"guide_id_{list(other_samples_dict.keys())[0]}"]
        )
        & ~other_samples_intersect[
            f"guide_id_{list(other_samples_dict.keys())[1]}"
        ].isin(merged_intersect_df[f"guide_id_{list(other_samples_dict.keys())[1]}"])
    ]
    # Concatenate the other_samples_intersect with the merged_intersect_df
    merged_intersect_df = pd.concat(
        [merged_intersect_df, other_samples_intersect], ignore_index=True
    )
    return merged_intersect_df


def get_intersect_df(
    donor_output_dir: str, bedfile_path_list: list, samples_list: list, donor: str
) -> pd.DataFrame:
    """Run Bedtools Intersect Between Sample BedFiles
    Args:
        output_dir (str): Output directory
        bedfile_path_list (list): List of paths to bedfiles
        samples_list (list): List of sample names
        donor (str): Donor
    Returns:
        intersect_df (pd.DataFrame): Dataframe of intersected sites
    """
    first_sample_id = samples_list[0]
    second_sample_id = samples_list[1]
    output_file_name = f"{donor_output_dir}/{donor}_bedtools_intersect_output_{first_sample_id}_{second_sample_id}.tsv"
    with open(
        output_file_name,
        "w",
    ) as outfile:
        result = subprocess.run(
            [
                "bedtools",
                "intersect",
                "-wa",
                "-wb",
                "-a",
                bedfile_path_list[0],
                "-b",
                bedfile_path_list[1],
            ],
            stdout=outfile,
            stderr=subprocess.PIPE,
        )
    if result.returncode != 0:
        logging.error(f"Error running bedtools between two samples: {result.stderr}")
    intersect_df = pd.read_table(
        output_file_name,
        names=[
            f"chromosome_{first_sample_id}",
            f"coordinate_start_{first_sample_id}",
            f"coordinate_end_{first_sample_id}",
            f"guide_id_{first_sample_id}",
            f"strand_{first_sample_id}",
            f"GUIDE-seq score_{first_sample_id}",
            f"umi_read_counts_{first_sample_id}",
            f"chromosome_{second_sample_id}",
            f"coordinate_start_{second_sample_id}",
            f"coordinate_end_{second_sample_id}",
            f"guide_id_{second_sample_id}",
            f"strand_{second_sample_id}",
            f"GUIDE-seq score_{second_sample_id}",
            f"umi_read_counts_{second_sample_id}",
        ],
    )
    if intersect_df.empty:
        logging.warning(
            "A bedtools intersect output file is empty. Something may be wrong."
        )
    # Filter the irrelevant columns
    intersect_df = intersect_df[
        [
            f"guide_id_{first_sample_id}",
            f"guide_id_{second_sample_id}",
            f"umi_read_counts_{first_sample_id}",
            f"umi_read_counts_{second_sample_id}",
            f"GUIDE-seq score_{first_sample_id}",
            f"GUIDE-seq score_{second_sample_id}",
        ]
    ]
    return intersect_df


def assembled_merged_df(
    intersect_df: pd.DataFrame, samples_dict: dict, max_sites_sample: str
) -> pd.DataFrame:
    """This function assembles the merged df by selecting the rows from the annotated sites table for the sample with the maximum guide-seq score
    Args:
        intersect_df (pd.DataFrame): Dataframe of intersected sites
        samples_dict (dict): Dictionary where keys are samples and values are df of scored-annotated sites files with a guide name column
        max_sites_sample (str): Sample with the most sites
    Returns:
        merged_df (pd.DataFrame): Dataframe with merged results"""
    final_sample_df_list = []
    guide_seq_score_columns = [
        col for col in intersect_df.columns if col.startswith("GUIDE-seq score_")
    ]

    for sample, sample_df in samples_dict.items():
        # Select rows with the maximum guide-seq score for each sample and then merge in info from the sample_df for those rows
        cols_to_check = [
            col for col in guide_seq_score_columns if col != f"GUIDE-seq score_{sample}"
        ]
        if sample != max_sites_sample:
            maximum_guide_seq_score_dfs_sample = intersect_df[
                intersect_df[f"GUIDE-seq score_{sample}"]
                > intersect_df[cols_to_check].max(axis=1)
            ]
        else:
            # If there is a tie choose the max_sites_sample as the one to use, so we use >= instead of >
            maximum_guide_seq_score_dfs_sample = intersect_df[
                intersect_df[f"GUIDE-seq score_{sample}"]
                >= intersect_df[cols_to_check].max(axis=1)
            ]
        maximum_guide_seq_score_dfs_sample[
            "GUIDE-seq score"
        ] = maximum_guide_seq_score_dfs_sample[f"GUIDE-seq score_{sample}"]
        final_sample_df = sample_df.merge(
            maximum_guide_seq_score_dfs_sample.drop(
                columns=[f"GUIDE-seq score_{sample}", f"umi_read_counts_{sample}"]
            ),
            how="inner",
            on=[f"guide_id_{sample}"],
        )
        # Make sure samples with no overlap are still included
        no_overlap_df = sample_df[
            ~sample_df[f"guide_id_{sample}"].isin(intersect_df[f"guide_id_{sample}"])
        ]
        no_overlap_df["GUIDE-seq score"] = no_overlap_df[f"GUIDE-seq score_{sample}"]
        final_sample_df = pd.concat([final_sample_df, no_overlap_df], ignore_index=True)
        final_sample_df_list.append(final_sample_df)
    final_df = pd.concat(final_sample_df_list, ignore_index=True)
    return final_df
