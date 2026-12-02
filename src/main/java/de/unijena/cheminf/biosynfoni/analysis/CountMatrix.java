package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter.BiosynfoniKey;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;
import org.openscience.cdk.interfaces.IAtomContainer;
import org.openscience.cdk.io.iterator.IteratingSDFReader;
import org.openscience.cdk.silent.SilentChemObjectBuilder;
import org.openscience.cdk.tools.manipulator.AtomContainerManipulator;

import java.io.FileReader;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Biosynfoni count fingerprints of a compound list.
 * <ul>
 *   <li>{@code sdf <SDF> <compounds.tsv>}: writes the ChEBI ID and the unique SMILES code (hydrogen atoms suppressed) of
 *   every SDF record; records without a valid SMILES code are reported on standard error and left out.</li>
 *   <li>{@code counts <compounds.tsv> <output prefix>}: reads a TSV file with header whose first two columns are an
 *   identifier and a SMILES code and writes {@code <prefix>_original.tsv} (original fingerprint) and
 *   {@code <prefix>_variants.tsv} (refined fingerprint, i.e. all 13 pattern variants): one line per compound with the
 *   identifier and the 39 counts in the key order of Biosynfoni full_1103, headed by the key labels. The overlap
 *   filters are switched off, as in the original study.</li>
 * </ul>
 */
public final class CountMatrix {

    private CountMatrix() {
    }

    public static void main(String[] args) throws Exception {
        if (args.length == 3 && args[0].equals("sdf")) {
            CountMatrix.sdfToCompounds(args[1], args[2]);
        } else if (args.length == 3 && args[0].equals("counts")) {
            CountMatrix.writeCounts(args[1], args[2]);
        } else {
            System.err.println("usage: CountMatrix sdf <in.sdf> <compounds.tsv> | counts <compounds.tsv> <output prefix>");
            System.exit(2);
        }
    }

    private static void sdfToCompounds(String sdfPath, String outPath) throws Exception {
        int records = 0;
        int written = 0;
        try (IteratingSDFReader reader = new IteratingSDFReader(new FileReader(sdfPath), SilentChemObjectBuilder.getInstance());
             PrintWriter out = new PrintWriter(outPath)) {
            reader.setSkip(true);
            out.println("chebi_id\tsmiles");
            while (reader.hasNext()) {
                IAtomContainer molecule = reader.next();
                records++;
                String id = molecule.getProperty("ChEBI ID");
                String smiles = null;
                try {
                    smiles = Molecules.uniqueSmiles(AtomContainerManipulator.suppressHydrogens(molecule));
                } catch (Exception anException) {
                    // reported below
                }
                if (smiles == null || smiles.isEmpty()) {
                    System.err.println("no valid SMILES\t" + id + "\t" + molecule.getProperty("ChEBI Name"));
                    continue;
                }
                out.println(id + "\t" + smiles);
                written++;
            }
        }
        System.err.println(records + " records, " + written + " written, " + (records - written) + " left out");
    }

    private static void writeCounts(String compoundsPath, String prefix) throws Exception {
        List<String> lines = Files.readAllLines(Path.of(compoundsPath));
        StringBuilder header = new StringBuilder(lines.get(0).split("\t")[0]);
        for (BiosynfoniKey key : BiosynfoniKey.values()) {
            header.append('\t').append(key.getLabel());
        }
        Map<String, BiosynfoniFingerprinter> fingerprinters = new LinkedHashMap<>();
        fingerprinters.put("original", new BiosynfoniFingerprinter(false, false, true));
        fingerprinters.put("variants", new BiosynfoniFingerprinter(false, false, false));
        for (Map.Entry<String, BiosynfoniFingerprinter> entry : fingerprinters.entrySet()) {
            try (PrintWriter out = new PrintWriter(prefix + "_" + entry.getKey() + ".tsv")) {
                out.println(header);
                for (String line : lines.subList(1, lines.size())) {
                    String[] fields = line.split("\t");
                    int[] counts = Molecules.counts(entry.getValue(), Molecules.parseSmiles(fields[1]));
                    StringBuilder row = new StringBuilder(fields[0]);
                    for (int count : counts) {
                        row.append('\t').append(count);
                    }
                    out.println(row);
                }
            }
            System.err.println(prefix + "_" + entry.getKey() + ".tsv: " + (lines.size() - 1) + " compounds");
        }
    }
}
