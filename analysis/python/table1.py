"""Table 1 of the brief report: original and variant SMARTS (or matching algorithm) of every key that a variant
changes, with a one-line description of the change and the changed parts highlighted (bold, dark orange) in the Word file. Long patterns are shortened to the
changed parts with their context ("…"); the amino acid patterns use placeholders for the side-chain lists. The exact
patterns are written by ExportSmarts.java.
Writes table1.tsv (plain text) and table1.md (pandoc pipe table with raw OpenXML runs for the highlighting, inserted
into the manuscript when the Word file is built) into the output folder.
Usage: python3 -I table1.py <SMARTS tsv of ExportSmarts.java> <output folder>"""
import csv
import difflib
import sys
from pathlib import Path
from xml.sax.saxutils import escape

S4 = Path(sys.argv[1])
OUT = Path(sys.argv[2])
HIGHLIGHT = "C55A11"
CONTEXT = 10

# key label -> (key name shown, variants), in key order; the carbocycle keys form one row
ROWS = [
    ("co_nadh", "NADH", "NADH", "no match on NADPH"),
    ("allstnd_aminos", "Standard amino acid", "Amino acids", "also N-alkylated and esterified residues; glutamine and second arginine tautomer added; no modified lysine"),
    ("nonstnd_aminos", "Non-standard amino acid", "Amino acids", "any side chain, not only standard ones"),
    ("s_openpyr_C6O6", "Open-chain hexose (C6O6)", "Open-chain sugars", "no ring bonds"),
    ("s_openfur_C5O5", "Open-chain pentose (C5O5)", "Open-chain sugars", "no ring bonds"),
    ("d_phenylC2N_9", "Phenyl-C2-N unit", "Phenethylamine", "first chain carbon in no five-membered ring fused to the benzene ring (indole)"),
    ("d_phenylC3_9_strict", "Phenyl-C3 unit", "Phenyl side chain; aromatic phenyl rings",
     "aromatic ring; side chain in no six-membered ring"),
    ("d_phenylC2_8_strict", "Phenyl-C2 unit", "Phenyl side chain; aromatic phenyl rings",
     "aromatic ring; side chain in no six-membered ring"),
    ("d_phenylC1_7_strict", "Phenyl-C1 unit", "Aromatic phenyl rings", "aromatic ring"),
    ("d2_methylmalonyl_C3", "Methylmalonyl (C3)", "Methylmalonyl", "methyl group on a branching, non-carbonyl carbon"),
    ("phosphate_2", "Phosphate", "Phosphate/sulfonate", "one match per phosphorus atom"),
    ("sulfonate_2", "Sulfonate", "Phosphate/sulfonate", "one match per sulfur atom"),
    ("o_ether_1", "Ether oxygen", "Ether", "no peroxides"),
    ("o_hydroxyl_1", "Hydroxyl group", "Hydroxyl, hemiacetal; hydroxyl, nitro/N-oxide",
     "includes hemiacetal OH; excludes nitro and N-oxide oxygen"),
    ("r_c", "Carbocycles C3–C10", "Ring perception", "rings, not perimeters of fused ring systems"),
]
# shortened forms of the amino acid patterns (placeholders in angle quotes); the highlighting is computed on these
MANUAL = {
    "allstnd_aminos": ("…$([NX3H](C)(C))][CX4H2][CX3](=[OX1])[OX2H,OX1-,N])…$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH])…"
                       "[CH2X4][CH2X4][NX4+,NX3+0])…",
                       "…$([NX3H](C)(C)),$([NX3](C)(C)(C)),$([NX4H2+](C)(C)),$([NX4H+](C)(C)(C))][CX4H2][CX3](=[OX1])"
                       "[OX2,OX1-,N])…$([CH2X4][CH2X4][CH2X4][NX2+0,NHX3+]=[CH0X3]([NH2X3])[NH2X3])…"
                       "$([CH2X4][CH2X4][CX3](=[OX1])[OH0-,OH]),$([CH2X4][CH2X4][CX3](=[OX1])[NX3H2])…"
                       "[CH2X4][CH2X4][NH3X4+,NH2X3+0])…"),
    "nonstnd_aminos": ("[$([NX3,NX4+][CX4H](‹17 standard side chains›)[CX3](=[OX1])[O,N]);!$(‹standard amino acid›)]",
                       "[$([NX3,NX4+][CX4;H1,H0]([*])[CX3](=[OX1])[O,N]);!$(‹standard amino acid›)]"),
    "r_c": ("[#6]~1~[#6]~…~[#6]~1 (3 to 10 atoms)", "relevant cycles of 3 to 10 carbon atoms"),
}


def segments(original, variant, shorten=True):
    """returns the segment lists (text, changed) of both patterns, shortened to the changes with context"""
    matcher = difflib.SequenceMatcher(None, original, variant, autojunk=False)
    ops = matcher.get_opcodes()
    total = len(original) + len(variant)
    out = []
    for text, side in ((original, 0), (variant, 1)):
        segs = []
        for tag, i1, i2, j1, j2 in ops:
            a, b = (i1, i2) if side == 0 else (j1, j2)
            part = text[a:b]
            if not part:
                continue
            if tag == "equal" and shorten and total > 120:
                first, last = (tag, i1, i2, j1, j2) == ops[0], (tag, i1, i2, j1, j2) == ops[-1]
                if len(part) > 2 * CONTEXT + 1:
                    head = "" if first else part[:CONTEXT]
                    tail = "" if last else part[-CONTEXT:]
                    part = head + "…" + tail
            segs.append((part, tag != "equal"))
        out.append(segs)
    return out


def openxml(segs):
    runs = []
    for text, changed in segs:
        # the children of w:rPr must follow the order of the OOXML schema (rFonts, b, color, sz), otherwise Word
        # refuses to open the file
        props = '<w:rFonts w:ascii="Consolas" w:hAnsi="Consolas" w:cs="Consolas"/>'
        if changed:
            props += f'<w:b/><w:color w:val="{HIGHLIGHT}"/>'
        props += '<w:sz w:val="14"/><w:szCs w:val="14"/>'
        runs.append(f'<w:r><w:rPr>{props}</w:rPr><w:t xml:space="preserve">{escape(text)}</w:t></w:r>')
    return "`" + "".join(runs) + "`{=openxml}"


patterns = {r["label"]: (r["original SMARTS"], r["variant SMARTS"]) for r in csv.DictReader(open(S4), delimiter="\t")}
# relative column widths (number of dashes); build_v3.py sets the absolute widths for the landscape page
md = ["| Key | Variant | Change | Original pattern (reference implementation) | Refined pattern (this work) |",
      "|-------|-------|---------|-----------------|-----------------|"]
tsv = [["key", "variant", "change", "original pattern (shortened)", "refined pattern (shortened)"]]
for label, name, variant, change in ROWS:
    original, changed = MANUAL.get(label) or patterns[label]
    seg_o, seg_v = segments(original, changed, shorten=label not in MANUAL)
    if label == "r_c":
        seg_v = [(changed, True)]
    md.append(f"| {name} | {variant} | {change} | {openxml(seg_o)} | {openxml(seg_v)} |")
    tsv.append([name, variant, change, "".join(t for t, _ in seg_o), "".join(t for t, _ in seg_v)])
OUT.mkdir(parents=True, exist_ok=True)
(OUT / "table1.md").write_text("\n".join(md) + "\n", encoding="utf-8")
with open(OUT / "table1.tsv", "w", encoding="utf-8", newline="") as f:
    csv.writer(f, delimiter="\t", lineterminator="\n").writerows(tsv)
for row in tsv[1:]:
    print(row[0], "|", row[2], "|", row[3], "|", row[4])
