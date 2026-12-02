"""Writes data/input/chebi_labelled_compounds.tsv, the labelled ChEBI compounds of the class prediction, from the ChEBI
three-star SDF and the class annotations of the original study (data/README.md). Repeats the data preparation of the
original study (chebi_and_classification() in experiments/0_prep_data.py of https://github.com/lucinamay/biosynfoni,
followed by the SMILES codes that RDKit writes for the molecules of its chebi.sdf):

- every SDF record that RDKit can read and whose ChEBI ID has class annotations is kept, in the order of the SDF;
- the annotated classes are consolidated into the seven classes of the original study (column "flavonoid" left out);
- molecules whose RDKit SMILES code contains "*" are left out;
- the molecules are written to an SDF and read again twice, as in the original pipeline, and the SMILES code is the
  one that RDKit writes for the molecule read last.

The classes of a compound are written in alphabetical order (the original script writes them in the order of a
Python set, which is arbitrary; the class prediction does not depend on it).

Usage: <python with RDKit> -I prepare_chebi_labelled.py <ChEBI_complete_3star.sdf[.gz]>
       <ChEBI_3star_classifications.tsv> <output.tsv>
The file data/input/chebi_labelled_compounds.tsv was written with RDKit 2025.03.6.
"""
import gzip
import sys
import tempfile
from pathlib import Path

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

# consolidation of the annotated classes, from consolidate_chebi_classes() of experiments/0_prep_data.py
CONSOLIDATION = {
    "alkaloid": ["alkaloid"], "aminoacid": ["amino_acid"], "aminofattyacid": ["amino_acid", "fatty_acid"],
    "aminoglycan": ["amino_acid", "carbohydrate"], "aminoglycoside": ["amino_acid", "carbohydrate"],
    "carbohydrate": ["carbohydrate"], "fattyacid": ["fatty_acid"], "flavanglycoside": ["carbohydrate", "phenylpropanoid"],
    "flavones": ["phenylpropanoid"], "flavonoid": ["phenylpropanoid"], "flavonoids": ["phenylpropanoid"],
    "glycoalkaloid": ["alkaloid", "carbohydrate"], "glycolipid": ["carbohydrate", "fatty_acid"],
    "glycopeptide": ["amino_acid", "carbohydrate"], "glycosaminoglycan": ["amino_acid", "carbohydrate"],
    "glycosinolate": ["amino_acid", "carbohydrate"], "glycosyloxyflavone": ["carbohydrate", "phenylpropanoid"],
    "glycosyloxyisoflavone": ["carbohydrate", "phenylpropanoid"], "isoprenoid": ["isoprenoid"], "lipid": ["fatty_acid"],
    "lipopeptide": ["amino_acid", "fatty_acid"], "liposaccharide": ["carbohydrate", "fatty_acid"],
    "peptide": ["amino_acid"], "phenylpropanoid": ["phenylpropanoid"], "polyketide": ["polyketide"],
    "polysaccharide": ["carbohydrate"], "saccharolipid": ["carbohydrate", "fatty_acid"], "steroid": ["isoprenoid"],
    "steroidalkaloid": ["alkaloid", "isoprenoid"], "terpene": ["isoprenoid"],
    "terpenealkaloid": ["alkaloid", "isoprenoid"], "terpeneglycoside": ["carbohydrate", "isoprenoid"],
    "terpenoid": ["isoprenoid"],
}
LEFT_OUT = "flavonoid"  # dropped by the original script before the consolidation


def read_classes(path):
    """returns the consolidated classes of every annotated ChEBI ID"""
    classes = {}
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")[1:]
        for line in f:
            fields = line.rstrip("\n").split("\t")
            assert set(fields[1:]) <= {"True", "False"}, fields[0]
            consolidated = set()
            for name, value in zip(header, fields[1:]):
                if name != LEFT_OUT and value == "True":
                    consolidated.update(CONSOLIDATION[name])
            classes[fields[0]] = consolidated
    return classes


def read_sdf(path):
    handle = gzip.open(path) if str(path).endswith(".gz") else open(path, "rb")
    return Chem.ForwardSDMolSupplier(handle), handle


def main(sdf_path, classes_path, out_path):
    classes = read_classes(classes_path)
    with tempfile.TemporaryDirectory() as tmp:
        classified_sdf, valid_sdf = Path(tmp) / "classified.sdf", Path(tmp) / "valid.sdf"
        supplier, handle = read_sdf(sdf_path)
        writer = Chem.SDWriter(str(classified_sdf))
        for mol in supplier:
            if mol is not None and mol.HasProp("ChEBI ID") and mol.GetProp("ChEBI ID") in classes:
                mol.SetProp("identifier", mol.GetProp("ChEBI ID"))
                writer.write(mol)
        writer.close()
        handle.close()
        writer = Chem.SDWriter(str(valid_sdf))
        for mol in Chem.SDMolSupplier(str(classified_sdf)):
            if "*" not in Chem.MolToSmiles(mol):
                writer.write(mol)
        writer.close()
        with open(out_path, "w") as out:
            out.write("chebi_id\tsmiles\tclasses\n")
            for mol in Chem.SDMolSupplier(str(valid_sdf)):
                chebi_id = mol.GetProp("identifier")
                out.write(f"{chebi_id}\t{Chem.MolToSmiles(mol)}\t{';'.join(sorted(classes[chebi_id]))}\n")


if __name__ == "__main__":
    main(*sys.argv[1:4])
