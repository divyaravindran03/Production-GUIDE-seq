import pandas as pd


def add_number_replicates_for_loci(merged_df: pd.DataFrame) -> pd.DataFrame:
    """Add a column to the merged dataframe with the number of replicates for each locus
    Args:
        merged_df (pd.DataFrame): Dataframe with merged results
    Returns:
        merged_df (pd.DataFrame): Dataframe with merged results and a new column 'Number of Replicates'
    """
    merged_df["Number of Replicates"] = merged_df.filter(like="GUIDE-seq score_").count(
        axis=1
    )
    return merged_df


def generate_replicate_summary_tables(
    new_top_tier_sites_dict: dict, output_dir: str
) -> None:
    """Generate summary tables for each donor showing the percentage of sites with different numbers of replicates
    Args:
        new_top_tier_sites_dict (dict): Dictionary where keys are donors and values are merged dataframes
        output_dir (str): Output directory
    Returns:
        None
    """
    summary_table = pd.DataFrame()
    for donor, merged_df in new_top_tier_sites_dict.items():
        replicate_counts = merged_df["Number of Replicates"].value_counts().sort_index()
        total_sites = len(merged_df)
        donor_summary = {
            "Donor": donor,
            "Total Sites": total_sites,
        }
        donor_summary.update(
            {
                f"{replicate_count} Replicates": f"{count} ({(count / total_sites * 100):.2f}%)"
                for replicate_count, count in replicate_counts.items()
            }
        )
        summary_table = pd.concat(
            [summary_table, pd.DataFrame([donor_summary])], ignore_index=True
        )

    summary_table = summary_table.fillna("0 (0.00%)")
    summary_table.to_csv(
        f"{output_dir}/merging_donor_replicates/replicate_summary_table.tsv",
        sep="\t",
        index=False,
    )
    return summary_table
