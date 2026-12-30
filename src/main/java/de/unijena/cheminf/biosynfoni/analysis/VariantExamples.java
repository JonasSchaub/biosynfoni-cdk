package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.depict.DepictionGenerator;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter.BiosynfoniKey;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmilesParser;

import java.awt.Color;
import java.io.PrintWriter;
import java.util.List;
import java.util.Set;

/**
 * Depictions of example molecules for every pattern variant (Additional file 1): the matches of the original and of
 * the refined pattern of a key, without overlap filters, highlighted as in Fig. 1 (see
 * {@link MatchExamples#highlighted}). The number of matches is checked against the count of the fingerprinter.
 * Usage: {@code VariantExamples <output folder>}; writes {@code <nn>_original.png}, {@code <nn>_refined.png}, and
 * {@code examples.tsv} (variant, example, key label, role, original count, refined count, SMILES, and for the two amino
 * acid keys the label and the counts of the other key, since a residue can move from one key to the other).
 */
public final class VariantExamples {

    private VariantExamples() {
    }

    /**
     * Example molecule of a variant.
     *
     * @param variant the variant (switch name in MORTAR, column "Variant switch" of Table 1)
     * @param name    the name of the molecule
     * @param smiles  the SMILES code
     * @param key     the key shown
     * @param role    what the example shows: "no longer matched", "fewer matches", "newly matched", "more matches",
     *                "unchanged", or "limitation"
     */
    private record Example(String variant, String name, String smiles, BiosynfoniKey key, String role) {
    }

    private static final String NADH = "NC(=O)C1=CN(C=CC1)C1OC(COP(O)(=O)OP(O)(=O)OCC2OC(C(O)C2O)n2cnc3c(N)ncnc23)C(O)C1O";
    private static final String NADPH = "NC(=O)C1=CN(C=CC1)C1OC(COP(O)(=O)OP(O)(=O)OCC2OC(C(OP(O)(O)=O)C2O)n2cnc3c(N)ncnc23)C(O)C1O";
    private static final String GLUCOPYRANOSE = "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H](O)[C@@H]1O";
    private static final String DEOXYPODOPHYLLOTOXIN = "COc1cc(cc(OC)c1OC)C1C2C(COC2=O)Cc2cc3OCOc3cc12";

    /**
     * The examples, grouped by variant in the order of Table 1.
     */
    static final List<Example> EXAMPLES = List.of(
            new Example("NADH", "NADH", NADH, BiosynfoniKey.CO_NADH, "unchanged"),
            new Example("NADH", "NADPH", NADPH, BiosynfoniKey.CO_NADH, "no longer matched"),
            new Example("Amino acids", "L-glutamine", "N[C@@H](CCC(N)=O)C(=O)O", BiosynfoniKey.ALL_STD_AMINOS, "newly matched"),
            new Example("Amino acids", "L-arginine (second tautomer)", "N[C@@H](CCCN=C(N)N)C(=O)O",
                    BiosynfoniKey.ALL_STD_AMINOS, "newly matched"),
            new Example("Amino acids", "N-methyl-L-alanine residue (Ac-MeAla-NHMe)", "CC(=O)N(C)[C@@H](C)C(=O)NC",
                    BiosynfoniKey.ALL_STD_AMINOS, "newly matched"),
            new Example("Amino acids", "N-methyl-L-alanine (zwitterion)", "C[NH2+][C@@H](C)C(=O)[O-]",
                    BiosynfoniKey.ALL_STD_AMINOS, "newly matched"),
            new Example("Amino acids", "N6-acetyl-L-lysine", "CC(=O)NCCCC[C@H](N)C(=O)O", BiosynfoniKey.ALL_STD_AMINOS,
                    "no longer matched"),
            new Example("Amino acids", "L-alanine methyl ester", "COC(=O)[C@@H](C)N", BiosynfoniKey.NON_STD_AMINOS,
                    "no longer matched"),
            new Example("Amino acids", "L-DOPA", "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O", BiosynfoniKey.NON_STD_AMINOS,
                    "newly matched"),
            new Example("Open-chain sugars", "β-D-glucopyranose", GLUCOPYRANOSE, BiosynfoniKey.S_OPENPYR_C6O6, "no longer matched"),
            new Example("Open-chain sugars", "β-D-glucopyranose", GLUCOPYRANOSE, BiosynfoniKey.S_OPENFUR_C5O5, "no longer matched"),
            new Example("Open-chain sugars", "β-D-ribofuranose", "OC[C@H]1O[C@@H](O)[C@H](O)[C@@H]1O",
                    BiosynfoniKey.S_OPENFUR_C5O5, "no longer matched"),
            new Example("Open-chain sugars", "aldehydo-D-glucose", "OC[C@@H](O)[C@@H](O)[C@H](O)[C@H](O)C=O",
                    BiosynfoniKey.S_OPENPYR_C6O6, "unchanged"),
            new Example("Open-chain sugars", "D-ribitol", "OC[C@H](O)[C@H](O)[C@H](O)CO", BiosynfoniKey.S_OPENFUR_C5O5, "unchanged"),
            new Example("Phenethylamine", "tryptamine", "NCCc1c[nH]c2ccccc12", BiosynfoniKey.D_PHENYL_C2N, "no longer matched"),
            new Example("Phenethylamine", "2-aminoindane", "NC1Cc2ccccc2C1", BiosynfoniKey.D_PHENYL_C2N, "no longer matched"),
            new Example("Phenethylamine", "1,2,3,4-tetrahydroisoquinoline", "C1Cc2ccccc2CN1", BiosynfoniKey.D_PHENYL_C2N, "unchanged"),
            new Example("Phenethylamine", "benzyl cyanide", "N#CCc1ccccc1", BiosynfoniKey.D_PHENYL_C2N, "newly matched"),
            new Example("Phenethylamine", "cyclo-DOPA", "OC(=O)[C@@H]1Cc2cc(O)c(O)cc2N1", BiosynfoniKey.D_PHENYL_C2N, "limitation"),
            new Example("Phenyl side chain", "deoxypodophyllotoxin", DEOXYPODOPHYLLOTOXIN, BiosynfoniKey.D_PHENYL_C3, "no longer matched"),
            new Example("Phenyl side chain", "deoxypodophyllotoxin", DEOXYPODOPHYLLOTOXIN, BiosynfoniKey.D_PHENYL_C2, "no longer matched"),
            new Example("Phenyl side chain", "propylbenzene", "CCCc1ccccc1", BiosynfoniKey.D_PHENYL_C3, "unchanged"),
            new Example("Aromatic phenyl rings", "menthol", "CC(C)C1CCC(C)CC1O", BiosynfoniKey.D_PHENYL_C2, "no longer matched"),
            new Example("Aromatic phenyl rings", "propylcyclohexane", "CCCC1CCCCC1", BiosynfoniKey.D_PHENYL_C3, "no longer matched"),
            new Example("Aromatic phenyl rings", "propylcyclohexane", "CCCC1CCCCC1", BiosynfoniKey.D_PHENYL_C1, "no longer matched"),
            new Example("Aromatic phenyl rings", "shikimic acid", "O[C@@H]1CC(=C[C@@H](O)[C@H]1O)C(O)=O",
                    BiosynfoniKey.D_PHENYL_C1, "limitation"),
            new Example("Aromatic phenyl rings", "propylbenzene", "CCCc1ccccc1", BiosynfoniKey.D_PHENYL_C3, "unchanged"),
            new Example("Methylmalonyl", "butane", "CCCC", BiosynfoniKey.D2_METHYLMALONYL, "no longer matched"),
            new Example("Methylmalonyl", "propylbenzene", "CCCc1ccccc1", BiosynfoniKey.D2_METHYLMALONYL, "no longer matched"),
            new Example("Methylmalonyl", "butan-2-one", "CCC(C)=O", BiosynfoniKey.D2_METHYLMALONYL, "no longer matched"),
            new Example("Methylmalonyl", "2-methylbutanoic acid", "CCC(C)C(=O)O", BiosynfoniKey.D2_METHYLMALONYL, "fewer matches"),
            new Example("Phosphate/sulfonate", "methyl phosphate", "COP(=O)(O)O", BiosynfoniKey.PHOSPHATE, "fewer matches"),
            new Example("Phosphate/sulfonate", "ADP", "Nc1ncnc2n(cnc12)[C@@H]1O[C@H](COP(O)(=O)OP(O)(O)=O)[C@@H](O)[C@H]1O",
                    BiosynfoniKey.PHOSPHATE, "fewer matches"),
            new Example("Phosphate/sulfonate", "methyl hydrogen sulfate", "COS(=O)(=O)O", BiosynfoniKey.SULFONATE, "fewer matches"),
            new Example("Phosphate/sulfonate", "dimethyl sulfoxide", "CS(C)=O", BiosynfoniKey.SULFONATE, "unchanged"),
            new Example("Ether", "dimethyl peroxide", "COOC", BiosynfoniKey.O_ETHER, "no longer matched"),
            new Example("Ether", "diethyl ether", "CCOCC", BiosynfoniKey.O_ETHER, "unchanged"),
            new Example("Hydroxyl, hemiacetal", "dihydroartemisinin", "CC1CCC2C(C(O)OC3C24C1CCC(O3)(OO4)C)C",
                    BiosynfoniKey.O_HYDROXYL, "newly matched"),
            new Example("Hydroxyl, hemiacetal", "β-D-glucopyranose", GLUCOPYRANOSE, BiosynfoniKey.O_HYDROXYL, "more matches"),
            new Example("Hydroxyl, hemiacetal", "acetic acid", "CC(=O)O", BiosynfoniKey.O_HYDROXYL, "unchanged"),
            new Example("Hydroxyl, hemiacetal", "ethanol", "CCO", BiosynfoniKey.O_HYDROXYL, "unchanged"),
            new Example("Hydroxyl, nitro/N-oxide", "nitromethane (charge-separated form)", "C[N+](=O)[O-]",
                    BiosynfoniKey.O_HYDROXYL, "no longer matched"),
            new Example("Hydroxyl, nitro/N-oxide", "chloramphenicol (charge-separated form)",
                    "OCC(NC(=O)C(Cl)Cl)C(O)c1ccc(cc1)[N+](=O)[O-]", BiosynfoniKey.O_HYDROXYL, "fewer matches"),
            new Example("Hydroxyl, nitro/N-oxide", "pyridine N-oxide", "[O-][n+]1ccccc1", BiosynfoniKey.O_HYDROXYL, "no longer matched"),
            new Example("Hydroxyl, nitro/N-oxide", "N-methylhydroxylamine", "CNO", BiosynfoniKey.O_HYDROXYL, "unchanged"),
            new Example("Ring perception", "naphthalene", "c1ccc2ccccc2c1", BiosynfoniKey.R_C10, "no longer matched"),
            new Example("Ring perception", "naphthalene", "c1ccc2ccccc2c1", BiosynfoniKey.R_C6, "unchanged"),
            new Example("Ring perception", "bicyclo[3.1.0]hexane", "C1CC2CC2C1", BiosynfoniKey.R_C6, "no longer matched"),
            new Example("Ring perception", "cubane", "C12C3C4C1C5C2C3C45", BiosynfoniKey.R_C6, "no longer matched"),
            new Example("Ring perception", "androstane-3,17-diol", "CC12CCC3C(CCC4CC(O)CCC34C)C1CCC2O",
                    BiosynfoniKey.R_C10, "no longer matched"));

    /**
     * Returns the other one of the two amino acid keys, which exclude each other, or null for all other keys.
     */
    private static BiosynfoniKey otherAminoAcidKey(BiosynfoniKey key) {
        return switch (key) {
            case ALL_STD_AMINOS -> BiosynfoniKey.NON_STD_AMINOS;
            case NON_STD_AMINOS -> BiosynfoniKey.ALL_STD_AMINOS;
            default -> null;
        };
    }

    public static void main(String[] args) throws Exception {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        Color highlight = new Color(232, 145, 61);
        try (PrintWriter table = new PrintWriter(args[0] + "/examples.tsv", "UTF-8")) {
            table.println("index\tvariant\texample\tkey\trole\toriginal\trefined\tsmiles\tother_key\tother_original\tother_refined");
            for (int index = 0; index < EXAMPLES.size(); index++) {
                Example example = EXAMPLES.get(index);
                BiosynfoniKey otherKey = otherAminoAcidKey(example.key());
                int[] counts = new int[2];
                int[] otherCounts = new int[2];
                for (boolean isRefined : new boolean[] {false, true}) {
                    IAtomContainer molecule = parser.parseSmiles(example.smiles());
                    List<int[]> matches = MatchExamples.matches(molecule, example.key(), isRefined);
                    BiosynfoniFingerprinter fingerprinter = new BiosynfoniFingerprinter(false, false, !isRefined);
                    int[] allCounts = Molecules.counts(fingerprinter, molecule);
                    int count = allCounts[example.key().ordinal()];
                    if (matches.size() != count) {
                        throw new IllegalStateException(example.name() + ": " + matches.size() + " matches, count " + count);
                    }
                    counts[isRefined ? 1 : 0] = count;
                    if (otherKey != null) {
                        otherCounts[isRefined ? 1 : 0] = allCounts[otherKey.ordinal()];
                    }
                    Set<IChemObject> highlighted = MatchExamples.highlighted(molecule, example.key(), matches);
                    String file = String.format("%s/%02d_%s.png", args[0], index, isRefined ? "refined" : "original");
                    //large molecules, e.g. NADH, are drawn in a taller frame so that they stay readable
                    int height = molecule.getAtomCount() > 30 ? 1000 : 520;
                    new DepictionGenerator().withSize(700, height).withZoom(4.0).withMargin(20)
                            .withHighlight(highlighted, highlight).withOuterGlowHighlight(7.0)
                            .depict(molecule).writeTo(file);
                }
                table.println(String.join("\t", String.format("%02d", index), example.variant(), example.name(),
                        example.key().getLabel(), example.role(), String.valueOf(counts[0]), String.valueOf(counts[1]),
                        example.smiles(), otherKey == null ? "" : otherKey.getLabel(),
                        otherKey == null ? "" : String.valueOf(otherCounts[0]),
                        otherKey == null ? "" : String.valueOf(otherCounts[1])));
            }
        }
    }
}
