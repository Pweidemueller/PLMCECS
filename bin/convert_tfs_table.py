#!/usr/bin/env python
# coding: utf-8

import argparse
import pandas as pd

def parse_arguments():
    parser = argparse.ArgumentParser(description="Convert TF table from XLS to CSV format")
    parser.add_argument("--input", required=True, help="Input XLS file path")
    parser.add_argument("--output", required=True, help="Output CSV file path")
    return parser.parse_args()

def main():
    args = parse_arguments()
    
    # Read the XLS file
    df = pd.read_excel(args.input)
    
    # Save as CSV
    df.to_csv(args.output, index=False)

if __name__ == "__main__":
    main()
