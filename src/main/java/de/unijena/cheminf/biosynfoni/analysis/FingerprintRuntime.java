package de.unijena.cheminf.biosynfoni.analysis;

import org.openscience.cdk.fingerprint.BiosynfoniFingerprinter;
import org.openscience.cdk.interfaces.IAtomContainer;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/**
 * Single-thread run time of the count fingerprint (molecules parsed beforehand), refined without and with both overlap
 * filters and original without filters; three repetitions after the first round as warm-up.
 * Usage: {@code FingerprintRuntime <compounds TSV with header, first two columns identifier and SMILES>}.
 */
public final class FingerprintRuntime {

    private FingerprintRuntime() {
    }

    public static void main(String[] args) throws Exception {
        List<String> lines = Files.readAllLines(Path.of(args[0]));
        List<IAtomContainer> molecules = new ArrayList<>();
        for (String line : lines.subList(1, lines.size())) {
            molecules.add(Molecules.parseSmiles(line.split("\t")[1]));
        }
        String[] configurations = {"variants, no filters", "variants, both filters", "original, no filters"};
        for (int round = 0; round < 4; round++) {
            for (String configuration : configurations) {
                boolean filters = configuration.endsWith("both filters");
                BiosynfoniFingerprinter fingerprinter = new BiosynfoniFingerprinter(filters, filters,
                        configuration.startsWith("original"));
                long start = System.nanoTime();
                for (IAtomContainer molecule : molecules) {
                    fingerprinter.getCountFingerprint(molecule);
                }
                double seconds = (System.nanoTime() - start) / 1e9;
                System.out.printf("round %d  %-24s %d molecules  %.1f s  %.2f ms per molecule%s%n", round, configuration,
                        molecules.size(), seconds, 1000 * seconds / molecules.size(), round == 0 ? "  (warm-up)" : "");
            }
        }
    }
}
