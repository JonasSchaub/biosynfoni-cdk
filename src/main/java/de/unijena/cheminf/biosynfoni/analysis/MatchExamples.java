package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.depict.DepictionGenerator;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter.BiosynfoniKey;
import org.openscience.cdk.graph.Cycles;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.interfaces.IBond;
import org.openscience.cdk.interfaces.IChemObject;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smarts.SmartsPattern;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.awt.Color;
import java.io.PrintWriter;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;

/**
 * Depictions of the matches of selected Biosynfoni keys in the original and the refined fingerprint, without overlap
 * filters (Fig. 1). All matches of a key are highlighted together, so overlapping matches share atoms. The amino acid
 * patterns match only the amino nitrogen atom; for them, the amino acid construct of this atom is highlighted (amino
 * nitrogen atom, alpha carbon atom, carbonyl group, and the oxygen or nitrogen atom bonded to it). The matches are
 * determined as in the fingerprinter without overlap filters (SMARTS pattern of the pattern set, or relevant cycles of
 * carbon atoms for the ring keys with the refined patterns), and their number is checked against the count of the
 * fingerprinter.
 * Usage: {@code MatchExamples <output folder>}; writes {@code <name>_original.png}, {@code <name>_variant.png}, and
 * {@code counts.tsv}.
 */
public final class MatchExamples {

    private MatchExamples() {
    }

    private record Example(String name, String smiles, BiosynfoniKey key) {
    }

    /**
     * Amino acid construct that both amino acid patterns check: amino nitrogen atom, alpha carbon atom, carbonyl group,
     * and the oxygen or nitrogen atom bonded to it.
     */
    private static final SmartsPattern AMINO_ACID_CONSTRUCT = SmartsPattern.create("[#7][#6X4][#6X3](=[#8X1])[#7,#8]");

    public static void main(String[] args) throws Exception {
        List<Example> examples = List.of(
                new Example("glucopyranose", "OC[C@H]1OC(O)[C@H](O)[C@@H](O)[C@@H]1O", BiosynfoniKey.S_OPENPYR_C6O6),
                new Example("tryptamine", "NCCc1c[nH]c2ccccc12", BiosynfoniKey.D_PHENYL_C2N),
                new Example("methyl_phosphate", "COP(=O)(O)O", BiosynfoniKey.PHOSPHATE),
                new Example("naphthalene", "c1ccc2ccccc2c1", BiosynfoniKey.R_C10),
                new Example("L-DOPA", "N[C@@H](Cc1ccc(O)c(O)c1)C(=O)O", BiosynfoniKey.NON_STD_AMINOS),
                new Example("dihydroartemisinin", "CC1CCC2C(C(O)OC3C24C1CCC(O3)(OO4)C)C", BiosynfoniKey.O_HYDROXYL),
                new Example("menthol", "CC(C)C1CCC(C)CC1O", BiosynfoniKey.D_PHENYL_C2),
                new Example("chloramphenicol", "OCC(NC(=O)C(Cl)Cl)C(O)c1ccc(cc1)[N+](=O)[O-]", BiosynfoniKey.O_HYDROXYL));
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        Color highlight = new Color(232, 145, 61);
        try (PrintWriter counts = new PrintWriter(args[0] + "/counts.tsv")) {
            counts.println("example\tkey\tpattern set\tmatches\tSMARTS or method");
            for (Example example : examples) {
                for (boolean isVariant : new boolean[] {false, true}) {
                    IAtomContainer molecule = parser.parseSmiles(example.smiles());
                    List<int[]> matches = MatchExamples.matches(molecule, example.key(), isVariant);
                    BiosynfoniFingerprinter fingerprinter = new BiosynfoniFingerprinter(false, false, !isVariant);
                    int count = Molecules.counts(fingerprinter, molecule)[example.key().ordinal()];
                    if (matches.size() != count) {
                        throw new IllegalStateException(example.name() + ": " + matches.size() + " matches, count " + count);
                    }
                    String method = example.key().getRingSize() > 0 && isVariant
                            ? "relevant carbocycles of size " + example.key().getRingSize()
                            : isVariant ? example.key().getRefinedSmarts() : example.key().getOriginalSmarts();
                    Set<IChemObject> highlighted = MatchExamples.highlighted(molecule, example.key(), matches);
                    String file = args[0] + "/" + example.name() + (isVariant ? "_variant" : "_original") + ".png";
                    new DepictionGenerator().withSize(700, 520).withZoom(4.0).withMargin(20)
                            .withHighlight(highlighted, highlight).withOuterGlowHighlight(7.0)
                            .depict(molecule).writeTo(file);
                    counts.println(example.name() + "\t" + example.key().getLabel() + "\t" + (isVariant ? "variant" : "original")
                            + "\t" + matches.size() + "\t" + method);
                }
            }
        }
    }

    /**
     * Returns the atoms and bonds to highlight for the given matches: the matched atoms and the bonds between them; for
     * the amino acid keys, whose patterns match only the amino nitrogen atom, the amino acid construct of this atom.
     *
     * @param molecule the molecule
     * @param key      the key
     * @param matches  the matches of the key, as atom indices
     * @return the atoms and bonds to highlight
     */
    static Set<IChemObject> highlighted(IAtomContainer molecule, BiosynfoniKey key, List<int[]> matches) {
        Set<IChemObject> highlighted = new HashSet<>();
        for (int[] match : matches) {
            Set<Integer> indices = new HashSet<>();
            for (int i : match) {
                indices.add(i);
            }
            if (key == BiosynfoniKey.ALL_STD_AMINOS || key == BiosynfoniKey.NON_STD_AMINOS) {
                for (int[] construct : AMINO_ACID_CONSTRUCT.matchAll(molecule)) {
                    if (construct[0] == match[0]) {
                        for (int i : construct) {
                            indices.add(i);
                        }
                    }
                }
            }
            for (int i : indices) {
                highlighted.add(molecule.getAtom(i));
            }
            for (IBond bond : molecule.bonds()) {
                if (indices.contains(bond.getBegin().getIndex()) && indices.contains(bond.getEnd().getIndex())) {
                    highlighted.add(bond);
                }
            }
        }
        return highlighted;
    }

    /**
     * Returns the matches of the given key in the given molecule as the fingerprinter determines them without overlap
     * filters: on a copy without explicit hydrogen atoms, prepared for SMARTS matching, the unique atom sets of the
     * SMARTS pattern of the pattern set or, for the ring keys with the refined patterns, the relevant cycles of the
     * given size that consist only of carbon atoms. The atom indices refer to the given molecule if it has no explicit
     * hydrogen atoms.
     *
     * @param molecule  the molecule
     * @param key       the key
     * @param isRefined whether the refined patterns are used
     * @return the matches, as atom indices
     */
    static List<int[]> matches(IAtomContainer molecule, BiosynfoniKey key, boolean isRefined) {
        IAtomContainer copy = AtomContainerManipulator.copyAndSuppressedHydrogens(molecule);
        SmartsPattern.prepare(copy);
        if (isRefined && key.getRingSize() > 0) {
            List<int[]> cycles = new ArrayList<>();
            for (int[] path : Cycles.relevant(copy).paths()) {
                int[] cycle = Arrays.copyOf(path, path.length - 1);
                if (cycle.length == key.getRingSize()
                        && Arrays.stream(cycle).allMatch(i -> copy.getAtom(i).getAtomicNumber() == 6)) {
                    cycles.add(cycle);
                }
            }
            return cycles;
        }
        SmartsPattern pattern = SmartsPattern.create(isRefined ? key.getRefinedSmarts() : key.getOriginalSmarts())
                .setPrepare(false);
        return Arrays.asList(pattern.matchAll(copy).uniqueAtoms().toArray());
    }
}
