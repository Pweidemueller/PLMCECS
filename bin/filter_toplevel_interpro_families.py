#!/usr/bin/env python3
import argparse
import pandas as pd
import requests
import time
import h5py

def get_all_descendants(entry_ac):
    """
    Recursively collect all descendant InterPro IDs from the API.
    """
    url = f'https://www.ebi.ac.uk/interpro/api/entry/interpro/{entry_ac}'
    resp = requests.get(url)
    resp.raise_for_status()
    data = resp.json()
    descendants = set()

    def extract_descendants(node):
        for child in node.get('children', []):
            acc = child['accession']
            descendants.add(acc)
            extract_descendants(child)
    hierarchy = data.get('metadata', {}).get('hierarchy')
    if hierarchy:
        extract_descendants(hierarchy)
    return descendants


def main():
    parser = argparse.ArgumentParser(
        description="Filter top-level InterPro families (not descendants of another family)."
    )
    parser.add_argument(
        "entry_list_path", 
        help="Path to InterPro entry list file (TSV with ENTRY_AC, ENTRY_TYPE, ENTRY_NAME)"
    )
    parser.add_argument(
        "-o", "--output", 
        default="interpro_toplevel_families.tsv",
        help="Output TSV file for top-level families [default: interpro_toplevel_families.tsv]"
    )
    args = parser.parse_args()

    # 1. Read and filter the InterPro entry list
    df = pd.read_csv(args.entry_list_path, sep='\t')
    families_df = df[df['ENTRY_TYPE'] == 'Family'].copy()
    families = families_df['ENTRY_AC'].tolist()

    # 2. Collect all descendants for each family
    family_to_descendants = {}
    for i, entry_ac in enumerate(families):
        try:
            descendants = get_all_descendants(entry_ac)
            family_to_descendants[entry_ac] = descendants
            print(f"{i+1}/{len(families)}: {entry_ac} -> {len(descendants)} descendants")
            time.sleep(0.2)  # Be polite to the API
        except Exception as e:
            print(f"Error for {entry_ac}: {e}")

    # 3. Save results to file as h5
    
    with h5py.File(args.output.replace('.tsv', '.h5'), 'w') as h5f:
        for fam, desc in family_to_descendants.items():
            h5f.create_dataset(fam, data=list(desc), dtype=h5py.string_dtype(encoding='utf-8'))


    # 4. Remove ENTRY_AC that are descendants of another ENTRY_AC
    all_descendants = set.union(*family_to_descendants.values()) if family_to_descendants else set()
    top_level_families = [fam for fam in families if fam not in all_descendants]

    toplevel_df = families_df[families_df['ENTRY_AC'].isin(top_level_families)].copy()

    # 4. Write output table in the same structure as interpro_entry.list
    toplevel_df[['ENTRY_AC', 'ENTRY_TYPE', 'ENTRY_NAME']].to_csv(args.output, sep='\t', index=False)
    print(f"Wrote {len(toplevel_df)} top-level families to {args.output}")


if __name__ == "__main__":
    main()
