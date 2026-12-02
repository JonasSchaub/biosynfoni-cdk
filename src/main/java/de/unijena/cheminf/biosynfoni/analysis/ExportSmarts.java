package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter.BiosynfoniKey;

import java.io.PrintWriter;

/**
 * Writes the original and the refined SMARTS pattern of every Biosynfoni key (input of table1.py).
 * Usage: {@code ExportSmarts <output.tsv>}.
 */
public final class ExportSmarts {

    private ExportSmarts() {
    }

    public static void main(String[] args) throws Exception {
        try (PrintWriter out = new PrintWriter(args[0])) {
            out.println("label\toriginal SMARTS\tvariant SMARTS");
            for (BiosynfoniKey key : BiosynfoniKey.values()) {
                out.println(key.getLabel() + "\t" + key.getOriginalSmarts() + "\t" + key.getRefinedSmarts());
            }
        }
    }
}
