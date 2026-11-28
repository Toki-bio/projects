"""Parts of every read in the whole-read B2 alignments (full/*.fa) -> per-read table + BED for ViewAlign.

Usage: python build_b2_page.py <dir with full/*.fa> <out_dir>
Row 1 of each alignment is the B2A consensus (177 nt). For each read row (ungapped coordinates, 0-based half-open):
  B2        = read bases aligned inside the columns spanned by the B2A row
  TSO       = from the template-switch oligo (found by core AAGCAGTGG, ATCAACGCAG or GCAGAGTACAT; start = core start
              minus the core's offset in AAGCAGTGGTATCAACGCAGAGTACATGGG) to the B2 start, if it lies in the 80 nt before the B2
  terminator= last TCTTT or TTTT ending within the last 15 nt of the B2
  polyA     = B2 end to the first run of >= 5 G after the B2 (FLAM-seq adds a G/I tail after the poly(A))
  GI_tail   = that G run (extended over following G)
  primer    = the RT-primer end TCTCGCTATAGTGAGTCGTATTACCA (found by core GCTATAGTGAGTCGTATTACCA) after the G run
  barcode   = bases between the G run and the primer
Outputs: <out>/<class>.bed (first read only; ViewAlign draws one track) and <out>/parts.tsv (all reads).
"""
import os, re, sys

src, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
TSO = "AAGCAGTGGTATCAACGCAGAGTACATGGG"
CORES = [("GCAGAGTACAT", TSO.index("GCAGAGTACAT")), ("ATCAACGCAG", TSO.index("ATCAACGCAG")), ("AAGCAGTGG", 0)]
PRIMER_CORE = "GCTATAGTGAGTCGTATTACCA"
COL = {"TSO": "120,120,120", "B2": "31,119,180", "terminator": "214,39,40", "polyA": "44,160,44",
       "GI_tail": "148,103,189", "barcode": "255,127,14", "primer": "120,120,120"}
DESC = {"TSO": "template-switch oligo (marks the RNA 5' end)", "B2": "B2 SINE part of the read (aligned to B2A 1-177)",
        "terminator": "TCTTT/TTTT at the B2 3' end (pol III terminator)", "polyA": "A-tail after the B2, up to the added G/I tail",
        "GI_tail": "G/I tail added by FLAM-seq after the poly(A) (reads as G)", "barcode": "sample barcode",
        "primer": "RT-primer end"}


def read_fa(p):
    names, seqs = [], []
    for line in open(p, encoding="utf-8"):
        line = line.strip()
        if line.startswith(">"):
            names.append(line[1:].split()[0]); seqs.append("")
        elif line:
            seqs[-1] += line.upper()
    return names, seqs


def parts(aln_row, c1, c2):
    seq = aln_row.replace("-", "")
    pos, k = [], 0
    for ch in aln_row:
        pos.append(k if ch != "-" else None)
        if ch != "-": k += 1
    inside = [pos[c] for c in range(c1, c2 + 1) if pos[c] is not None]
    if not inside:
        return seq, {}
    b0, b1 = inside[0], inside[-1] + 1
    f = {"B2": (b0, b1)}
    up = seq[max(0, b0 - 80):b0]; off0 = max(0, b0 - 80)
    for core, coff in CORES:
        i = up.rfind(core)
        if i >= 0:
            s = off0 + i - coff
            f["TSO"] = (max(0, s), b0)
            break
    tail_zone = seq[max(b0, b1 - 15):b1]
    m = list(re.finditer(r"TCTTT|TTTT", tail_zone))
    if m:
        z = max(b0, b1 - 15)
        f["terminator"] = (z + m[-1].start(), z + m[-1].end())
    g = re.search(r"G{5,}", seq[b1:])
    if g:
        gs, ge = b1 + g.start(), b1 + g.end()
        if gs > b1: f["polyA"] = (b1, gs)
        f["GI_tail"] = (gs, ge)
        p = seq.find(PRIMER_CORE, ge)
        if p >= 0:
            ps = p - 4 if seq[p - 4:p] == "TCTC" else p
            if ps > ge: f["barcode"] = (ge, ps)
            f["primer"] = (ps, min(len(seq), p + len(PRIMER_CORE)))
    return seq, f


rows = []
for fn in sorted(os.listdir(os.path.join(src, "full"))):
    if not fn.endswith(".fa"): continue
    cls = fn[:-3]
    names, seqs = read_fa(os.path.join(src, "full", fn))
    cons = seqs[0]
    cidx = [i for i, ch in enumerate(cons) if ch != "-"]
    c1, c2 = cidx[0], cidx[-1]
    bed = [f'track name="{cls} parts of {names[1]}"']
    for j in range(1, len(names)):
        seq, f = parts(seqs[j], c1, c2)
        polyA = f.get("polyA"); nA = seq[polyA[0]:polyA[1]].count("A") if polyA else 0
        rows.append([cls, names[j], len(seq)] + [f[k][1] - f[k][0] if k in f else "" for k in
                    ("TSO", "B2", "polyA", "GI_tail", "barcode")] + [nA, seq[f["terminator"][0]:f["terminator"][1]] if "terminator" in f else ""])
        if j == 1:
            for k in ("TSO", "B2", "terminator", "polyA", "GI_tail", "barcode", "primer"):
                if k in f:
                    s, e = f[k]
                    bed.append("\t".join([names[j], str(s), str(e), k, "0", "+", str(s), str(e), COL[k],
                                          "1", str(e - s), "0", DESC[k] + f" ({e - s} nt)"]))
    open(os.path.join(out, cls + ".bed"), "w", encoding="utf-8", newline="\n").write("\n".join(bed) + "\n")
with open(os.path.join(out, "parts.tsv"), "w", encoding="utf-8", newline="\n") as o:
    o.write("class\tread\tread_len\tTSO\tB2\tpolyA_len\tGI_tail\tbarcode\tA_in_polyA\tterminator\n")
    for r in rows:
        o.write("\t".join(map(str, r)) + "\n")
print(len(rows), "reads")
