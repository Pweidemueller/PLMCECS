#!/usr/bin/env python3
"""
Concatenate multiple Reactome pathway TSV files into one file.

For each input file, adds a 'reactome_pathway_name' column containing the
pathway identifier (e.g., R-HSA-5684996) extracted from the filename.

Usage example:
    bin/concat_reactome_pathways.py \
        data/Reactome_pathway_R-HSA-5684996.tsv \
        data/Reactome_pathway_R-HSA-5673001.tsv \
        --output combined_pathways.tsv
"""
from __future__ import annotations

import argparse
import logging
import re
from pathlib import Path

import pandas as pd

# Set up logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Concatenate multiple Reactome pathway TSV files into one file, "
            "adding a reactome_pathway_name column."
        )
    )
    parser.add_argument(
        "pathway_files",
        nargs="+",
        help="One or more paths to Reactome pathway TSV files",
    )
    parser.add_argument(
        "--output",
        required=False,
        default="combined_reactome_pathways.tsv",
        help="Output TSV file path (default: combined_reactome_pathways.tsv)",
    )
    parser.add_argument(
        "--log_level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Set logging level (default: INFO)",
    )
    return parser.parse_args()


def extract_pathway_name(filename: str) -> str:
    """
    Extract Reactome pathway identifier from filename.

    Args:
        filename: Path to Reactome pathway file (e.g., Reactome_pathway_R-HSA-5684996.tsv)

    Returns:
        Pathway identifier (e.g., R-HSA-5684996)

    Raises:
        ValueError: If pathway name cannot be extracted from filename
    """
    pathway_name = filename.split("_")[-1].split(".")[0]
    return pathway_name


def load_pathway_file(filepath: str) -> pd.DataFrame:
    """
    Load a Reactome pathway TSV file and add pathway name column.

    Args:
        filepath: Path to Reactome pathway TSV file

    Returns:
        DataFrame with added 'reactome_pathway_name' column
    """
    pathway_name = extract_pathway_name(filepath)
    logger.info(f"Loading {filepath} (pathway: {pathway_name})")

    # Read TSV file
    df = pd.read_csv(filepath, sep="\t")

    # Add pathway name column as the first column
    df.insert(0, "reactome_pathway_name", pathway_name)

    logger.info(f"Loaded {len(df)} rows from {pathway_name}")
    return df


def main():
    """Main execution function."""
    args = parse_args()

    # Set logging level
    logging.getLogger().setLevel(getattr(logging, args.log_level))

    if len(args.pathway_files) == 0:
        logger.error("No pathway files provided. Exiting.")
        return

    # Load all pathway files
    dataframes = []
    for filepath in args.pathway_files:
        path = Path(filepath)
        if not path.exists():
            logger.warning(f"File not found: {filepath}. Skipping.")
            continue

        try:
            df = load_pathway_file(filepath)
            dataframes.append(df)
        except Exception as e:
            logger.error(f"Error processing {filepath}: {e}. Skipping.")
            continue

    if len(dataframes) == 0:
        logger.error("No valid pathway files could be processed. Exiting.")
        return

    # Concatenate all dataframes
    logger.info(f"Concatenating {len(dataframes)} pathway files...")
    combined_df = pd.concat(dataframes, ignore_index=True)

    logger.info(
        f"Combined file contains {len(combined_df)} total rows from "
        f"{combined_df['reactome_pathway_name'].nunique()} unique pathways"
    )

    # Save results
    output_path = Path(args.output)
    combined_df.to_csv(output_path, sep="\t", index=False)
    logger.info(f"Saved combined pathways to {output_path}")


if __name__ == "__main__":
    main()
