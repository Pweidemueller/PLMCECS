#!/usr/bin/env python
import decoupler as dc


def main():
    regulons = dc.get_collectri(organism="human")
    regulons = regulons.drop_duplicates()
    regulons.to_csv("collectri_human_regulons.tsv", index=False, sep="\t")


if __name__ == "__main__":
    main()
