"""Additional file 1 of the brief report (PDF): one page per pattern variant (Figs. S1 to S12) with the problem of the
original pattern, the refinement, its reason, the number of changed ChEBI three-star compounds per key, and example
molecules whose matches with the original and with the refined pattern are highlighted (made by VariantExamples.java).
Usage: python3 -I additional_file_1.py <folder of VariantExamples> <key_statistics.tsv> <output .pdf>"""
import csv
import sys
import textwrap
from collections import OrderedDict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.image as mpimg
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

TITLE = ("Implementation and refinement of the Biosynfoni natural product fingerprint in the molecular fragmentation "
         "framework MORTAR")
AUTHORS = "Manuel Schauer, Marlon Raffelt, Achim Zielesny, Christoph Steinbeck, Jonas Schaub"
NAMES = {"co_nadh": "NADH", "allstnd_aminos": "Standard amino acid", "nonstnd_aminos": "Non-standard amino acid",
         "s_openpyr_C6O6": "Open-chain hexose (C6O6)", "s_openfur_C5O5": "Open-chain pentose (C5O5)",
         "d_phenylC2N_9": "Phenyl-C2-N unit", "d_phenylC3_9_strict": "Phenyl-C3 unit",
         "d_phenylC2_8_strict": "Phenyl-C2 unit", "d_phenylC1_7_strict": "Phenyl-C1 unit",
         "d2_methylmalonyl_C3": "Methylmalonyl (C3)", "phosphate_2": "Phosphate", "sulfonate_2": "Sulfonate",
         "n_nitrate_1": "Terminal nitrogen", "o_ether_1": "Ether oxygen", "o_hydroxyl_1": "Hydroxyl group"}
NAMES.update({f"r_c{n}": f"Carbocycle C{n}" for n in range(3, 11)})

# per variant (name of the switch in MORTAR and in Table 1): keys, problem of the original pattern, refinement, reason
VARIANTS = OrderedDict([
    ("NADH", (["co_nadh"],
              "The NADH pattern describes the complete cofactor (according to the reference implementation, based on "
              "its definition in PubChem). It does not test the 2′-oxygen atom of the adenosine ribose and therefore "
              "also matches NADPH, which is then counted as NADH and as NADPH.",
              "The 2′-oxygen atom of the adenosine ribose must not be bonded to a phosphorus atom ([O;!$(*P)]), so "
              "that NADPH is counted only by the NADPH key.",
              "The NADH and the NADPH key describe two different cofactors.")),
    ("Amino acids", (["allstnd_aminos", "nonstnd_aminos"],
                     "Both patterns follow the amino acid templates of the Daylight SMARTS examples and match only the "
                     "amino nitrogen atom. The standard pattern lists glycine, proline, and 17 side chains; the side "
                     "chain of glutamine is missing from the Daylight list, so that glutamine is matched by neither key. "
                     "Arginine is only matched if the double bond of its guanidine group is written to a terminal "
                     "nitrogen atom, whereas the lysine side chain accepts any substituent on its nitrogen atom, e.g. in "
                     "N6-acetyllysine, and also matches the ring of pipecolic acid. "
                     "The standard pattern accepts free amino groups and peptide nitrogen atoms with one hydrogen atom, "
                     "and acids, carboxylates, or amides, but no N-alkylated residues in peptides, no protonated "
                     "N-alkylated amino acids, and no esters. The non-standard "
                     "pattern is explained as “generic amino acid but not a standard amino acid”, but its first part "
                     "lists the same 17 standard side chains instead of a generic one; it therefore matches only "
                     "standard side chains with a modified amino or carboxy group, e.g. alanine methyl ester, and no "
                     "amino acid with a non-standard side chain, e.g. L-DOPA.",
                     "The standard pattern also accepts N-alkylated residues, e.g. N-methylated residues in peptides, "
                     "with a neutral and with a protonated nitrogen atom, and esters, e.g. in depsipeptides. It contains "
                     "the glutamine side chain and both notations of the arginine side chain, and the nitrogen atom of "
                     "the lysine side chain must not carry a substituent. The first part of the "
                     "non-standard pattern accepts any side chain at the alpha carbon atom, including "
                     "alpha,alpha-disubstituted amino acids; residues matched by the refined standard pattern are "
                     "excluded. Residues with a modified side chain, e.g. O-phosphoserine, O-glycosylated serine, "
                     "S-substituted cysteine, cystine, or N6-acetyllysine, therefore count as non-standard, as does "
                     "pipecolic acid.",
                     "The explanation of the standard key refers to the 20 standard amino acids, that of the "
                     "non-standard key to a generic amino acid; N-methylation and esterification modify the backbone, "
                     "not the side chain that identifies a standard amino acid. The count must not depend on the "
                     "tautomeric or charged form in which an amino acid is written. Since the patterns match only the "
                     "amino nitrogen atom, the amino acid backbone of this atom is highlighted.")),
    ("Open-chain sugars", (["s_openpyr_C6O6", "s_openfur_C5O5"],
                           "The patterns are chains of six or five carbon atoms that each carry an oxygen atom, with "
                           "any bonds and also within rings. They therefore also match the carbon atoms of sugar rings, "
                           "e.g. glucopyranose once as open-chain hexose and twice as open-chain pentose, and "
                           "furanoses as open-chain pentose.",
                           "The carbon–carbon bonds must not be ring bonds (!@).",
                           "The key names and the explanation of the pentose key (“linear furanose, in open form”) "
                           "describe open-chain sugars; sugar rings are counted by the pyranose and furanose keys.")),
    ("Phenethylamine", (["d_phenylC2N_9"],
                        "The pattern is a benzene ring with a two-carbon chain ending in a nitrogen atom; the chain may "
                        "form a five-membered ring with the benzene ring and is written without bond symbols, i.e. "
                        "with single or aromatic bonds. It therefore matches the pyrrole ring of every indole, e.g. in "
                        "tryptamine, and indanes like 2-aminoindane, but no chain with a multiple bond, e.g. benzyl "
                        "cyanide.",
                        "The benzene ring atom that carries the chain must not belong to a five-membered ring "
                        "(c1cccc[c;!$(*~1~*~*~*~*~1)]1…), i.e. the first chain carbon atom must not belong to a "
                        "five-membered ring fused to the benzene ring; the chain is written with any-bond "
                        "expressions.",
                        "The key stands for the C6C2N unit of phenylalanine and tyrosine (Dewick 2009). In most natural "
                        "products, a five-membered ring fused to the benzene ring is the pyrrole ring of a "
                        "tryptophan-derived indole, whose C2, C3, and N1 stem from ribose and anthranilate, not from a "
                        "phenylethylamine unit; indoles are covered by the indole-C2-N key. Six-membered ring closures "
                        "of phenylethylamine units, e.g. in tetrahydroisoquinolines, remain matched. Limitation: "
                        "phenylethylamine units that cyclise to a five-membered ring, e.g. cyclo-DOPA in betacyanins "
                        "and the dihydroxyindoles of melanin precursors, are excluded as well.")),
    ("Phenyl side chain", (["d_phenylC3_9_strict", "d_phenylC2_8_strict"],
                           "The second and third side-chain carbon atoms of the phenyl-C3 and phenyl-C2 patterns must "
                           "not belong to a six-membered ring, written as !$([r6]). In SMARTS, r6 refers only to the "
                           "smallest ring of an atom; an atom that belongs to a six-membered and a smaller ring is "
                           "therefore not excluded, e.g. in aryltetralin lignans, whose tetralin ring is fused to a "
                           "five-membered lactone ring.",
                           "The side-chain atoms must not belong to any six-membered ring, written as the recursive "
                           "expression !$(*~1~*~*~*~*~*~1) with any-bond expressions, so that six-membered rings with "
                           "a non-aromatic double bond are recognised as well.",
                           "The original pattern itself excludes side chains in six-membered rings, according to its "
                           "explanation “to prevent wrong identification of fused isoprenic rings”.")),
    ("Aromatic phenyl rings", (["d_phenylC3_9_strict", "d_phenylC2_8_strict", "d_phenylC1_7_strict"],
                               "The ring of the phenyl-C3, -C2, and -C1 patterns is written as six carbon atoms with "
                               "any bonds ([#6;R1]~1~…~1), so that cyclohexyl groups and monocyclic terpenes are "
                               "matched as phenyl units, e.g. menthol twice as phenyl-C2 unit.",
                               "All six ring atoms have to be aromatic ([c;R1]).",
                               "The key names describe phenyl units of the shikimate pathway. Limitation: "
                               "non-aromatic shikimate derivatives, e.g. shikimic acid, are no longer matched "
                               "either.")),
    ("Methylmalonyl", (["d2_methylmalonyl_C3"],
                       "The pattern [#6]~[#6][C;D1;h3] matches every chain of three carbon atoms that ends in a methyl "
                       "group, e.g. chain ends of fatty acids, ethyl groups on aromatic rings, and methyl ketones, i.e. "
                       "mostly acetate-derived structures.",
                       "The methyl group must be bonded to an aliphatic carbon atom with three or four heavy-atom "
                       "neighbours that is not a carbonyl carbon atom ([#6]~[C;D3,D4;!$(*=[#8])]-[C;D1;h3]), i.e. to a "
                       "branching point as in polyketide chains built from methylmalonyl units.",
                       "In methylmalonyl-derived units, the methyl group is a branch of the chain. Without overlap "
                       "filters, a methyl branch with two chain neighbours is matched twice, as with the original "
                       "pattern: both matches contain the methyl group and the branching carbon atom, but a different "
                       "neighbour (in 2-methylbutanoic acid, the carboxy carbon atom or the CH2 group). Matches that "
                       "consist of exactly the same atoms are always counted only once. With the intra-substructure "
                       "overlap filter, such a methyl branch is counted once. Terpenoid methyl groups are still "
                       "matched; with the inter-substructure overlap filter, they are taken by the isoprene key "
                       "first.")),
    ("Phosphate/sulfonate", (["phosphate_2", "sulfonate_2"],
                             "The patterns P~O and S~O match every phosphorus–oxygen and sulfur–oxygen pair, so that a "
                             "phosphate or sulfate group is counted four times, although the explanation states that "
                             "additional oxygen atoms are not matched.",
                             "Only the phosphorus or sulfur atom bonded to at least one oxygen atom is matched "
                             "([P;$(*~[#8])], [S;$(*~[#8])]), i.e. one count per phosphorus or sulfur atom.",
                             "The keys count phosphate and sulfonate groups (explanation: “does not match additional "
                             "oxygens”).")),
    ("Ether", (["o_ether_1"],
               "The ether pattern excludes esters, phosphate and sulfate esters, and ring oxygen atoms, but not "
               "peroxides, so that an acyclic peroxide counts as two ether oxygen atoms.",
               "Oxygen atoms bonded to a further oxygen atom are excluded (!$(*[#8])).",
               "A peroxide oxygen atom is no ether oxygen atom (explanation: “ether oxygen, i.e. oxygen with two "
               "separate bonds”).")),
    ("Hydroxyl, hemiacetal", (["o_hydroxyl_1"],
                              "The hydroxyl pattern excludes oxygen atoms bonded to a carbon atom that carries a "
                              "further oxygen atom (!$(*C~O)). This excludes carboxylic acids, but also the hydroxyl "
                              "groups of hemiacetals and hemiketals, e.g. the anomeric hydroxyl group of reducing "
                              "sugars; its parts !$(P) and !$(S) have no effect because they test the oxygen atom "
                              "itself.",
                              "Only oxygen atoms bonded to a carbonyl carbon atom are excluded (!$(*C=O)).",
                              "A hemiacetal hydroxyl group is a hydroxyl group; carboxylic acids remain excluded.")),
    ("Hydroxyl, nitro/N-oxide", (["o_hydroxyl_1"],
                                 "The hydroxyl pattern also matches the negatively charged oxygen atom of nitro groups "
                                 "and N-oxides in the charge-separated form. RDKit converts these groups into this "
                                 "form, so that the reference implementation always counts them; in the CDK, the "
                                 "count depends on the notation of the input.",
                                 "Oxygen atoms bonded to a nitrogen atom that carries a further oxygen atom "
                                 "(!$(*[#7]~[#8])), i.e. of nitro groups and nitrate esters, and negatively charged "
                                 "oxygen atoms bonded to a positively charged nitrogen atom (!$([#8-][#7+])), i.e. of "
                                 "N-oxides, are excluded.",
                                 "These oxygen atoms are no hydroxyl groups, and the count no longer depends on the "
                                 "notation; hydroxylamines remain matched.")),
    ("Ring perception", ([f"r_c{n}" for n in range(3, 11)],
                         "The ring keys are cyclic SMARTS paths of three to ten carbon atoms with any bonds "
                         "([#6]~1~[#6]~…~[#6]~1). They match every cycle of a ring system, including the perimeters of "
                         "fused and bridged ring systems: naphthalene contains a ten-membered cycle, cubane sixteen "
                         "six-membered cycles.",
                         "The ring keys count the relevant cycles, i.e. the cycles of the union of all minimum cycle "
                         "bases (Vismara 1997), as computed by the CDK, that consist of three to ten carbon atoms.",
                         "The keys describe carbocycles, not paths around fused or bridged ring systems; every face of "
                         "cubane remains a four-membered ring (6 → 6).")),
])
# references cited in the texts of the variants, in the style of the brief report
REFERENCES = {
    "Phenethylamine": "Dewick PM (2009) Medicinal natural products: a biosynthetic approach, 3rd edn. Wiley, "
                      "Chichester. doi:10.1002/9780470742761",
    "Ring perception": "Vismara P (1997) Union of all the minimum cycle bases of a graph. Electron J Comb 4:R9. "
                       "doi:10.37236/1294",
}
INTRO = ("Each of the following pages describes one of the 12 pattern variants of Table 1: the problem of the original "
         "pattern of the Python reference implementation (Biosynfoni version “full_1103”), the refined pattern, and "
         "the reason for the refinement, followed by the number of ChEBI three-star compounds (release 241, 52,578 "
         "compounds) whose count of a key changes between the original and the refined patterns (as in Fig. 2a; for "
         "keys that two variants change, the number refers to both variants together). The example molecules show "
         "the matches of the original pattern (left) and of the refined pattern (right) of the key named in the row, "
         "found with the CDK fingerprinter without overlap filters; all matches of a key are highlighted together, so "
         "overlapping matches share atoms, and the number below a structure is the count of the key. The amino acid "
         "patterns match only the amino nitrogen atom; for them, the amino acid backbone of this atom is highlighted. "
         "Every count was checked against the fingerprinter. The complete patterns are part of the source code of "
         "the fingerprinter and of the MORTAR Biosynfoni fragmenter.")
ROLES = {"no longer matched": "no longer matched", "fewer matches": "fewer matches", "newly matched": "newly matched",
         "more matches": "more matches", "unchanged": "unchanged", "limitation": "limitation (see text)"}
WIDTH, HEIGHT = 8.27, 11.69
LINE = 0.0128  # height of one text line at 8.5 pt, as a fraction of the page height


def text(fig, x, y, content, width, size=8.5, weight="normal", color="black"):
    """writes wrapped text at (x, y) from the top and returns the y position below it"""
    lines = textwrap.wrap(content, width)
    fig.text(x, y, "\n".join(lines), fontsize=size, fontweight=weight, va="top", color=color, linespacing=1.3)
    return y - len(lines) * LINE * size / 8.5 - 0.006


def effect(keys, stats):
    """one sentence per key with the number of changed ChEBI three-star compounds"""
    parts = []
    for key in keys:
        row = stats[key]
        changed, lower, higher = int(row["changed"]), int(row["lower"]), int(row["higher"])
        if changed == 0:
            parts.append(f"{NAMES[key]}: no change")
        else:
            detail = ", ".join(s for s in (f"{lower:,} lower" if lower else "", f"{higher:,} higher" if higher else "")
                               if s)
            parts.append(f"{NAMES[key]}: {changed:,} ({detail})")
    return "Changed ChEBI three-star compounds (of 52,578). " + "; ".join(parts) + "."


def label(row):
    """key and role of an example; for an amino acid that moves from one of the two keys to the other, also that key"""
    lines = [NAMES[row["key"]], ROLES[row["role"]]]
    if row["other_key"]:
        change, other_change = (int(row[f"{prefix}refined"]) - int(row[f"{prefix}original"]) for prefix in ("", "other_"))
        if change * other_change < 0:
            other = NAMES[row["other_key"]].lower()
            lines.append(f"(now: {other})" if other_change > 0 else f"(before: {other})")
    return "\n".join(lines)


def main(examples_dir, statistics_path, output_path):
    examples_dir = Path(examples_dir)
    examples = list(csv.DictReader(open(examples_dir / "examples.tsv", encoding="utf-8"), delimiter="\t"))
    stats = {r["key"]: r for r in csv.DictReader(open(statistics_path), delimiter="\t")}
    if [e["variant"] for e in examples if e["variant"] not in VARIANTS]:
        sys.exit("example with unknown variant")
    with PdfPages(output_path) as pdf:
        fig = plt.figure(figsize=(WIDTH, HEIGHT))
        y = 0.955
        fig.text(0.08, y, "Additional file 1", fontsize=15, fontweight="bold", va="top")
        y = text(fig, 0.08, 0.925, TITLE, 95, size=10)
        y = text(fig, 0.08, y - 0.004, AUTHORS, 120, size=9, color="#444444")
        y = text(fig, 0.08, y - 0.02, "Pattern variants of the refined Biosynfoni fingerprint: problem of the original "
                                      "pattern, refinement, and example matches (Figs. S1 to S12)", 90, size=11,
                 weight="bold")
        y = text(fig, 0.08, y - 0.01, INTRO, 112, size=9)
        y -= 0.02
        fig.text(0.08, y, "Figure", fontsize=9, fontweight="bold", va="top")
        fig.text(0.18, y, "Variant (switch in MORTAR)", fontsize=9, fontweight="bold", va="top")
        fig.text(0.46, y, "Keys", fontsize=9, fontweight="bold", va="top")
        y -= 0.022
        for number, (variant, (keys, *_)) in enumerate(VARIANTS.items(), start=1):
            fig.text(0.08, y, f"Fig. S{number}", fontsize=9, va="top")
            fig.text(0.18, y, variant, fontsize=9, va="top")
            names = ", ".join(NAMES[k] for k in keys) if variant != "Ring perception" else "Carbocycles C3 to C10"
            y2 = text(fig, 0.46, y, names, 60, size=9)
            y = min(y - 0.022, y2 - 0.004)
        pdf.savefig(fig)
        plt.close(fig)
        for number, (variant, (keys, problem, refinement, reason)) in enumerate(VARIANTS.items(), start=1):
            rows = [e for e in examples if e["variant"] == variant]
            fig = plt.figure(figsize=(WIDTH, HEIGHT))
            fig.text(0.06, 0.975, "Additional file 1", fontsize=8, va="top", color="#777777")
            y = text(fig, 0.06, 0.955, f"Fig. S{number}  {variant}", 80, size=12, weight="bold")
            y = text(fig, 0.06, y - 0.004, "Original pattern. " + problem, 118)
            y = text(fig, 0.06, y, "Refined pattern. " + refinement, 118)
            y = text(fig, 0.06, y, "Reason. " + reason, 118)
            y = text(fig, 0.06, y, effect(keys, stats), 118, color="#333333")
            if variant in REFERENCES:
                y = text(fig, 0.06, y, "Reference. " + REFERENCES[variant], 118, color="#333333")
            y -= 0.012
            fig.text(0.47, y, "original pattern (reference implementation)", fontsize=8.5, ha="center", va="top",
                     fontweight="bold")
            fig.text(0.79, y, "refined pattern (this work)", fontsize=8.5, ha="center", va="top", fontweight="bold")
            y -= 0.02
            images = {(row["index"], which): mpimg.imread(examples_dir / f"{row['index']}_{which}.png")
                      for row in rows for which in ("original", "refined")}
            # row height from the aspect ratio of the images at a width of 0.32 page widths, limited by the space left
            needed = [0.32 * WIDTH / HEIGHT * max(images[(row["index"], w)].shape[0] / images[(row["index"], w)].shape[1]
                                                  for w in ("original", "refined")) + 0.03 for row in rows]
            scale = min(1.0, (y - 0.03) / sum(needed))
            for row, row_needed in zip(rows, needed):
                row_height = row_needed * scale
                top = y
                text(fig, 0.06, top - 0.01, row["example"], 30, size=9, weight="bold")
                row_label = label(row)
                # a label with a third line starts a little higher, so that it keeps its distance from the line below
                label_offset = row_height * 0.45 - (0.006 if row_label.count("\n") > 1 else 0)
                fig.text(0.06, top - 0.01 - label_offset, row_label,
                         fontsize=8.5, va="top", linespacing=1.3, color="#333333")
                for x, which in ((0.31, "original"), (0.63, "refined")):
                    ax = fig.add_axes([x, top - row_height + 0.016, 0.32, row_height - 0.02])
                    ax.imshow(images[(row["index"], which)])
                    ax.axis("off")
                    fig.text(x + 0.16, top - row_height + 0.012, f"count {row[which]}", fontsize=8.5, ha="center",
                             va="top")
                fig.add_artist(plt.Line2D([0.06, 0.95], [top - row_height - 0.002] * 2, color="#dddddd",
                                          linewidth=0.6))
                y = top - row_height - 0.004
            pdf.savefig(fig)
            plt.close(fig)
    print(output_path)


if __name__ == "__main__":
    main(*sys.argv[1:4])
