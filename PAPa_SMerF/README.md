# PAPa_SMERF (Post Alignment Processing Scoring, Merging and Filtering)

The PAPa_SMERF Python package is run after alignment with AligntoReference within the GUIDE-seq pipeline. The package performs the following tasks:
- reads in a folder of alignment output files ending in '_identifiedOfftargets_for_annotation_file.txt'
- calculates guide-seq scores for each row in each of the files
- filters rows with more than a number of differences (default: 6)
- merges together samples for the sample donor/group

The package and its tests should be run with the papa_smerf_env conda environment. This can be built from the environment.yml file.

`conda activate papa_smerf_env`

The package can be run using the following command:

`python PAPa_SMerF --input <directory containing input files> --output_dir  <name of new folder to write all outputs> `

The inputs are the following:
- `--input_dir`: the directory containing the input files. It is expected that input files are named like gDNA243-S3-R0066-GS-PR-2-WTCas9-DAG_identifiedOfftargets_for_annotation_file.txt with the names  ending in "identifiedOfftargets_for_annotation_file.txt" and the sample name in the beginning of the name having a replicate identifier (like S1, S2, S3, or NC1, NC2 etc.) in the second '-' seperated portion of the name.
- `--output_dir`: the name of the new folder to write all outputs. This will be created and should not already exist.
- `--difference_cutoff`: integer cutoff to use as the maximum number of differences (mismatches + gap bases) allowed (optional: default 6)

This package produces the following output folders within the output folder:
- **filter_by_mismatch_number**: folder that contains a table with filtering counts for every sample
- **merging_donor_replicates**: This folder contains:
    - A `replicate_summary_table` for all the merging that was performed.
    - A folder for each donor/group used for merging. Within those folders, the following files can be found:
        1. Bed files for each sample.
        2. Bedtools intersect output for each pairwise intersect.
        3. A final file named `{group}_merged_sites.tsv` that can be used further down in the pipeline.

Unit tests can be run with the following command: 

`PYTHONPATH=PAPa_SMerF pytest tests --cov PAPa_SMerF/ --cov-report=html:coverage_report`