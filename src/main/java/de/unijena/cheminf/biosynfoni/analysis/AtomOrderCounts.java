package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter.BiosynfoniKey;
import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;

import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

/**
 * Counts of the original fingerprint for the input SMILES codes of the comparison with the reference implementation,
 * without filters, with each filter, and with both filters; the randomised atom orders (atom order index above 0) only
 * with the intra-substructure overlap filter, whose result could depend on the atom order.
 * Usage: {@code AtomOrderCounts <smiles.tsv: set, id, atom order index, SMILES> <output.tsv>}.
 */
public final class AtomOrderCounts {

    private AtomOrderCounts() {
    }

    public static void main(String[] args) throws Exception {
        String[] modes = {"none", "inter", "intra", "both"};
        Map<String, BiosynfoniFingerprinter> fingerprinters = new LinkedHashMap<>();
        for (String mode : modes) {
            fingerprinters.put(mode, new BiosynfoniFingerprinter(mode.equals("intra") || mode.equals("both"),
                    mode.equals("inter") || mode.equals("both"), true));
        }
        List<String> labels = new ArrayList<>();
        for (BiosynfoniKey key : BiosynfoniKey.values()) {
            labels.add(key.getLabel());
        }
        try (PrintWriter out = new PrintWriter(args[1])) {
            out.println("set\tid\tatom_order\tmode\t" + String.join("\t", labels));
            for (String line : Files.readAllLines(Path.of(args[0]))) {
                String[] fields = line.split("\t");
                int atomOrder = Integer.parseInt(fields[2]);
                for (String mode : modes) {
                    if (atomOrder > 0 && (mode.equals("none") || mode.equals("inter"))) {
                        continue;
                    }
                    StringBuilder row = new StringBuilder(fields[0] + "\t" + fields[1] + "\t" + fields[2] + "\t" + mode);
                    try {
                        for (int count : Molecules.counts(fingerprinters.get(mode), Molecules.parseSmiles(fields[3]))) {
                            row.append('\t').append(count);
                        }
                    } catch (Exception anException) {
                        row.append("\tERROR ").append(anException.getClass().getSimpleName()).append(": ")
                                .append(anException.getMessage());
                    }
                    out.println(row);
                }
            }
        }
    }
}
