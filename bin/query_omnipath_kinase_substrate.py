#!/usr/bin/env python3
"""
Query OmniPath for kinase-substrate relationships for genes in an input CSV file.

Inputs:
- A CSV/TSV file with a column named 'Gene' containing gene symbols

Outputs:
- A CSV file with columns: 'kinase', 'substrate' containing all kinase-substrate
  relationships where either the kinase or substrate is in the input gene list

Usage example:
    bin/query_omnipath_kinase_substrate.py \
        --all_genes input_genes.csv \
        --output kinase_substrate_results.csv
"""
from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Set

import pandas as pd
from omnipath.requests import Enzsub
import time

# Set up logging
logging.basicConfig(
    level=logging.INFO, format="%(asctime)s - %(levelname)s - %(message)s"
)
logger = logging.getLogger(__name__)


def parse_args() -> argparse.Namespace:
    """Parse command-line arguments."""
    parser = argparse.ArgumentParser(
        description=(
            "Query OmniPath for kinase-substrate relationships for genes in an input CSV file."
        )
    )
    parser.add_argument(
        "--all_genes",
        required=True,
        help=("CSV/TSV file with columns: 'Gene'"),
    )
    parser.add_argument(
        "--output",
        required=False,
        default="kinase_substrate_results.csv",
        help="Output CSV file path (default: kinase_substrate_results.csv)",
    )
    parser.add_argument(
        "--log_level",
        default="INFO",
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        help="Set logging level (default: INFO)",
    )
    return parser.parse_args()


def load_gene_list(gene_file: str) -> Set[str]:
    """
    Load gene list from CSV/TSV file.

    Args:
        gene_file: Path to input file with 'Gene' column

    Returns:
        Set of gene symbols
    """
    gene_path = Path(gene_file)

    # Try to detect delimiter
    with open(gene_path, "r") as f:
        first_line = f.readline()
        delimiter = "\t" if "\t" in first_line else ","

    df = pd.read_csv(gene_file, sep=delimiter)

    if "Gene" not in df.columns:
        raise ValueError(
            f"Input file must contain a column named 'Gene'. Found columns: {df.columns.tolist()}"
        )

    genes = set(df["Gene"].dropna().astype(str).str.upper().unique())
    logger.info(f"Loaded {len(genes)} unique genes from {gene_file}")

    return genes


def query_kinase_substrate_relationships(query_genes: Set[str]) -> pd.DataFrame:
    """
    Query OmniPath for kinase-substrate relationships.

    Args:
        query_genes: Set of gene symbols to query
        min_n_primary_sources: Minimum number of primary sources for a kinase-substrate relationship to be included
        min_n_references: Minimum number of references for a kinase-substrate relationship to be included
    Returns:
        DataFrame with columns: 'kinase', 'substrate'
    """
    logger.info(
        f"Querying OmniPath for kinase-substrate relationships for {len(query_genes)} genes..."
    )

    # Use OmniPath Enzsub to get enzyme-substrate (kinase-substrate) relationships
    # Convert set to list for the API call
    genes_list = list(query_genes)

    # Query OmniPath: partners parameter filters for genes that appear as either
    # enzyme (kinase) or substrate, genesymbols=True includes gene symbol columns
    enzsub = Enzsub()
    ks_network_all = []
    slice_size = 50
    for slice in range(0, len(genes_list), slice_size):
        ks_network = enzsub.get(
            partners=genes_list[slice : slice + slice_size], genesymbols=True
        )
        ks_network_all.append(ks_network)
        time.sleep(1)
    ks_network = pd.concat(ks_network_all)

    logger.info(
        f"Retrieved {len(ks_network)} kinase-substrate relationships from OmniPath"
    )

    # Check that we have the expected columns
    if (
        "enzyme_genesymbol" not in ks_network.columns
        or "substrate_genesymbol" not in ks_network.columns
    ):
        logger.error(
            f"Expected columns 'enzyme_genesymbol' and 'substrate_genesymbol' not found. "
            f"Available columns: {ks_network.columns.tolist()}"
        )
        raise ValueError(
            "OmniPath response does not contain expected gene symbol columns"
        )

    # Remove duplicates
    ks_network = ks_network.drop_duplicates()

    logger.info(
        f"Found {len(ks_network)} unique kinase-substrate relationships "
        f"involving {len(ks_network['enzyme_genesymbol'].unique())} kinases and "
        f"{len(ks_network['substrate_genesymbol'].unique())} substrates"
    )

    return ks_network


def main():
    """Main execution function."""
    args = parse_args()

    # Set logging level
    logging.getLogger().setLevel(getattr(logging, args.log_level))

    # Load gene list
    query_genes = load_gene_list(args.all_genes)

    if len(query_genes) == 0:
        logger.warning("No genes found in input file. Exiting.")
        return

    # Query OmniPath
    results_df = query_kinase_substrate_relationships(query_genes)

    # Save results
    output_path = Path(args.output)
    results_df.to_csv(output_path, index=False)
    logger.info(f"Saved results to {output_path}")


if __name__ == "__main__":
    main()
