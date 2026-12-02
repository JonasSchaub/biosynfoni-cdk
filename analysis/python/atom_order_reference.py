"""Reference counts with the original Python Biosynfoni (full_1103, RDKit) for canonical and randomized SMILES."""
import sys, csv
from rdkit import Chem, RDLogger
from biosynfoni.concerto_fp import Biosynfoni
from biosynfoni.rdkfnx import BiosynfoniVersion
RDLogger.DisableLog("rdApp.*")
VERSION = "full_1103"
SUBS = BiosynfoniVersion(VERSION).substructures
LABELS = BiosynfoniVersion(VERSION).subs_ids
# mode name -> (intersub_overlap allowed, intrasub_overlap allowed)
MODES = {"none": (True, True), "inter": (False, True), "intra": (True, False), "both": (False, False)}
N_RANDOM = 5

def read_inputs(path):
    if path.endswith(".sdf"):
        for i, m in enumerate(Chem.SDMolSupplier(path)):
            if m is None:
                yield f"rec{i}", None
                continue
            name = m.GetProp("identifier") if m.HasProp("identifier") else (m.GetProp("_Name") or f"rec{i}")
            yield name, Chem.MolToSmiles(m)
    else:
        for line in open(path):
            line = line.rstrip("\n")
            if not line:
                continue
            smi, name = line.split("\t")[:2]
            m = Chem.MolFromSmiles(smi)
            yield name, (Chem.MolToSmiles(m) if m is not None else None)

def main(inp, set_name, out_smiles, out_counts):
    with open(out_smiles, "w") as fs, open(out_counts, "w") as fc:
        ws, wc = csv.writer(fs, delimiter="\t"), csv.writer(fc, delimiter="\t")
        wc.writerow(["set", "id", "atom_order", "mode"] + LABELS)
        for name, smi in read_inputs(inp):
            if smi is None:
                continue
            mol = Chem.MolFromSmiles(smi)
            variants = [smi] + list(Chem.MolToRandomSmilesVect(mol, N_RANDOM, randomSeed=42))
            for v, vsmi in enumerate(variants):
                ws.writerow([set_name, name, v, vsmi])
                vmol = Chem.MolFromSmiles(vsmi)
                for mode, (inter_ok, intra_ok) in MODES.items():
                    if v > 0 and mode in ("none", "inter"):
                        continue  # order-independent modes only for the canonical variant
                    fp = Biosynfoni(vmol, version_name=VERSION, intersub_overlap=inter_ok, intrasub_overlap=intra_ok).fingerprint
                    wc.writerow([set_name, name, v, mode] + list(fp))

if __name__ == "__main__":
    main(*sys.argv[1:5])
