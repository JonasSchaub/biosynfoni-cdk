"""Downloads the biosynthetic reaction chains of the original study, biosynthetic_chains_smiles.tsv of Zenodo record
14791205 (version 1.0.0, doi:10.5281/zenodo.14791205), and checks its MD5 checksum. The chains come from MetaCyc and
are not included in this repository; chain_molecules.py then writes the distinct chain molecules.

Usage: python3 -I download_chains.py <output file, e.g. data/input/biosynthetic_chains_smiles.tsv>
"""
import hashlib
import sys
import urllib.request

URL = "https://zenodo.org/records/14791205/files/biosynthetic_chains_smiles.tsv?download=1"
MD5 = "5fe6d319ed122c1a408fb0272e98cc94"


def main(out_path):
    with urllib.request.urlopen(URL, timeout=120) as response:
        content = response.read()
    checksum = hashlib.md5(content).hexdigest()
    if checksum != MD5:
        sys.exit(f"MD5 checksum {checksum} differs from {MD5}; file not written")
    with open(out_path, "wb") as out:
        out.write(content)
    print(f"{out_path} written ({len(content):,} bytes, MD5 {checksum})")


if __name__ == "__main__":
    main(sys.argv[1])
