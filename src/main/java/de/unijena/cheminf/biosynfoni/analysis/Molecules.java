package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.aromaticity.Kekulization;
import org.openscience.cdk.exception.CDKException;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;
import org.openscience.cdk.fingerprint.ICountFingerprint;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.smiles.SmiFlavor;
import org.openscience.cdk.smiles.SmilesGenerator;
import org.openscience.cdk.smiles.SmilesParser;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

/**
 * Reading and writing of molecules as in the analyses of the brief report: SMILES codes are parsed without aromaticity
 * information, kekulized, and configured with CDK atom types, as MORTAR imports them, and SDF records are written as
 * unique SMILES codes with aromatic symbols, as MORTAR writes them.
 */
public final class Molecules {

    private Molecules() {
    }

    /**
     * Parses a SMILES code, assigns a Kekulé structure, and perceives and configures the atom types.
     *
     * @param smiles the SMILES code
     * @return the molecule
     * @throws CDKException if the SMILES code is invalid or kekulization or atom typing fails
     */
    public static IAtomContainer parseSmiles(String smiles) throws CDKException {
        SmilesParser parser = new SmilesParser(SilentChemObjectBuilder.getInstance());
        parser.kekulise(false);
        IAtomContainer molecule = parser.parseSmiles(smiles);
        Kekulization.kekulize(molecule);
        AtomContainerManipulator.percieveAtomTypesAndConfigureAtoms(molecule);
        return molecule;
    }

    /**
     * Creates the unique SMILES code with aromatic symbols and without stereochemistry, retried with a kekulized
     * clone if it cannot be created directly.
     *
     * @param molecule the molecule
     * @return the unique SMILES code or null if it cannot be created
     */
    public static String uniqueSmiles(IAtomContainer molecule) {
        int flavor = SmiFlavor.Unique | SmiFlavor.UseAromaticSymbols;
        try {
            try {
                return SmilesGenerator.create(molecule, flavor, new int[molecule.getAtomCount()]);
            } catch (CDKException anException) {
                IAtomContainer clone = molecule.clone();
                Kekulization.kekulize(clone);
                return SmilesGenerator.create(clone, flavor, new int[clone.getAtomCount()]);
            }
        } catch (CDKException | NullPointerException | IllegalArgumentException | CloneNotSupportedException
                 | ArrayIndexOutOfBoundsException anException) {
            return null;
        }
    }

    /**
     * Returns the 39 counts of the count fingerprint of the given molecule, in key order.
     *
     * @param fingerprinter the fingerprinter
     * @param molecule      the molecule
     * @return the counts
     * @throws CDKException if the fingerprint cannot be generated
     */
    public static int[] counts(BiosynfoniFingerprinter fingerprinter, IAtomContainer molecule) throws CDKException {
        ICountFingerprint fingerprint = fingerprinter.getCountFingerprint(molecule);
        int[] counts = new int[fingerprinter.getSize()];
        for (int i = 0; i < counts.length; i++) {
            counts[i] = fingerprint.getCountForHash(i);
        }
        return counts;
    }
}
