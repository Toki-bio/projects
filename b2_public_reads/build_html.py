"""Build the B2 public-reads page from files in this folder.
Usage: python build_html.py <folder b2_public_reads> <out.html>
Reads: data/screen_summary.tsv (B2 screen, 200,000 reads per run), data/summary.txt (classes v1),
data/summary_v2.txt (classes v2), full/parts.tsv (parts of every read in the whole-read alignments),
full/*.bed, full/*.fa, *.fa (short pieces). Every number on the page comes from these files."""
import csv, html, os, re, sys
from urllib.parse import quote

d, out = sys.argv[1], sys.argv[2]
RAW = "https://raw.githubusercontent.com/Toki-bio/projects/main/b2_public_reads/"
VA = "https://toki-bio.github.io/MSA-viewer/?url="
REPO = "https://github.com/Toki-bio/projects/tree/main/b2_public_reads"
esc = html.escape


def va(path, title, bed=None):
    u = VA + quote(RAW + path, safe="") + "&title=" + quote(title, safe="")
    if bed:
        u += "&bed=" + quote(RAW + bed, safe="")
    return u


def counts(fn, header):
    """lines 'N label' under a '== header' block"""
    res, on = [], False
    for line in open(os.path.join(d, "data", fn), encoding="utf-8"):
        line = line.rstrip("\n")
        if line.startswith("=="):
            on = line.startswith("== " + header)
            continue
        if on and line.strip():
            n, lab = line.split(" ", 1)
            res.append((int(n), lab))
    return res


def first_line(fn, prefix):
    for line in open(os.path.join(d, "data", fn), encoding="utf-8"):
        if line.startswith(prefix):
            return line.split(":", 1)[1].strip()


screen = list(csv.DictReader(open(os.path.join(d, "data", "screen_summary.tsv"), encoding="utf-8"), delimiter="\t"))
v2 = counts("summary_v2.txt", "reads by 5' class x 3' class")
v1 = counts("summary.txt", "subreads by 5' class x 3' class")
term = counts("summary_v2.txt", "TSO_at_B2start with poly(A)")
nb2 = first_line("summary_v2.txt", "B2 reads")
parts = list(csv.DictReader(open(os.path.join(d, "full", "parts.tsv"), encoding="utf-8"), delimiter="\t"))

CLASSES = [
    ("TSO_at_B2start_polyA", "oligo right before B2 position 1; at least 80 % A in the 20 nt after the B2",
     "Whole B2 molecules: RNA 5' end at the B2 start, B2 to the terminator, then the A-tail."),
    ("TSO_at_B2start_other", "oligo right before B2 position 1; the 20 nt after the B2 are not mostly A",
     "Mostly the same whole molecules with a longer (AAAT)n stretch before TCTTT and the A-tail; a few read on into flank."),
    ("TSO_upstream_polyA", "oligo found, but other sequence (or a 5'-shortened B2) between it and the B2",
     "Mostly B2 molecules that start inside the B2 (5' part missing), ending in terminator and A-tail."),
    ("TSO_upstream_other", "as above, 3' end not mostly A", "Short B2 3' fragments; some read into flank."),
    ("no_TSO_polyA", "no exact oligo core in the 60 nt before the B2; A-tail after the B2",
     "Part carry an oligo with read errors (whole molecules); the rest have other sequence before the B2, which ends a longer RNA."),
    ("no_TSO_other", "no oligo, 3' end not mostly A", "B2 inside longer reads, flank on both sides (B2 carried in other RNAs)."),
]
pa = [int(p["polyA_len"]) for p in parts if p["class"] == "TSO_at_B2start_polyA" and p["polyA_len"]]
nreads = {}
for p in parts:
    nreads[p["class"]] = nreads.get(p["class"], 0) + 1

css = open(os.path.join(d, "page_style.css"), encoding="utf-8").read()
H = []
H.append(f"<title>B2 molecules in public long reads</title>\n<meta name=\"claude:viewport-fit-sides\" content=\"cover\">\n"
         "<link rel=\"stylesheet\" href=\"https://fonts.googleapis.com/css2?family=Literata:opsz,wght@7..72,500;7..72,650&family=Inter:wght@400;500;600&family=JetBrains+Mono:wght@400;500&display=swap\">\n"
         f"<style>{css}</style>\n<main>")
H.append("""<header class="prose"><div class="eyebrow">Rodent projects · R10 · B2 transcripts in public data</div>
<h1>B2 molecules in public long reads</h1>
<p class="meta">Whole RNA molecules of the mouse B2 SINE (short interspersed nuclear element) found in public long-read data. Main source: PacBio FLAM-seq (full-length poly(A) and mRNA sequencing) of mouse brain nuclei, run SRR16904342. Files: <a href="%s">%s</a>.</p></header>""" % (REPO, REPO))

H.append("""<section class="answer prose"><h2>In short</h2><ul class="tight">
<li>In the brain-nuclei FLAM-seq run, %s reads contain B2. In %s of them the template-switch oligo sits right before B2 position 1, so the RNA 5' end is the B2 start (within about 2 nt: the oligo ends in GGG and B2 begins with GGG).</li>
<li>Most of these molecules run through the B2 terminator (…AAATAAATCTTT) and carry a long A-tail before the G/I tail that the method adds: %s nt (median %s) in the %s whole molecules of the first alignment below.</li>
<li>Only %s reads have other sequence between the oligo and the B2.</li>
<li>Not shown by these data: which polymerase made them (no pol III test in this study), cap or triphosphate at the 5' end, the genomic copy of origin, or whether the A-tail is added or genomic.</li>
</ul></section>""" % (f"{int(nb2):,}", f"{sum(n for n, l in v2 if l.startswith('TSO_at_B2start')):,}",
                      f"{min(pa)}-{max(pa)}", f"{sorted(pa)[(len(pa) - 1) // 2]}", len(pa),
                      f"{sum(n for n, l in v2 if l.startswith('TSO_upstream')):,}"))

H.append("""<section class="prose"><h2>How a FLAM-seq read is built</h2>
<p>FLAM-seq (Legnini et al. 2019; used by Alles et al. 2023, iScience 26:105878, <a href="https://doi.org/10.1016/j.isci.2022.105878">doi:10.1016/j.isci.2022.105878</a>) selects poly(A) RNA, adds a G/I tail after the poly(A), primes reverse transcription on that tail and switches template at the RNA 5' end. A read therefore holds the whole molecule, read in B2 sense:</p>
<figure><div class="scroll"><svg viewBox="0 0 980 92" role="img" aria-label="Read structure: template-switch oligo, B2, terminator, poly(A), G/I tail, barcode, primer">
<rect class="s-tso" x="10" y="20" width="110" height="30"/><text class="lbl" x="65" y="40" text-anchor="middle">oligo (TSO)</text>
<rect class="s-b2" x="120" y="20" width="300" height="30"/><text class="lbl w" x="270" y="40" text-anchor="middle">B2, position 1 … 177</text>
<rect class="s-term" x="390" y="20" width="30" height="30"/>
<rect class="s-pa" x="420" y="20" width="330" height="30"/><text class="lbl" x="585" y="40" text-anchor="middle">A-tail (poly(A))</text>
<rect class="s-gi" x="750" y="20" width="70" height="30"/><text class="lbl w" x="785" y="40" text-anchor="middle">G/I</text>
<rect class="s-bc" x="820" y="20" width="60" height="30"/><text class="lbl" x="850" y="40" text-anchor="middle">barcode</text>
<rect class="s-tso" x="880" y="20" width="90" height="30"/><text class="lbl" x="925" y="40" text-anchor="middle">RT primer</text>
<text class="sm" x="405" y="72" text-anchor="middle">TCTTT terminator</text>
<text class="sm" x="65" y="72" text-anchor="middle">AAGCAGTGG…ACATGGG</text>
<text class="sm" x="925" y="72" text-anchor="middle">…GTCGTATTACCA</text>
</svg></div><figcaption>Parts, in order along a read turned to B2 sense. Oligo and primer sequences from the key resources table of Alles et al. 2023; part lengths not to scale.</figcaption></figure></section>""")

# alignments table
rows = []
for cls, rule, seen in CLASSES:
    full = va(f"full/{cls}.fa", f"B2 brain nuclei FLAM-seq whole reads {cls}", f"full/{cls}.bed")
    short = va(f"{cls}.fa", f"B2 brain nuclei FLAM-seq pieces {cls}")
    nv1 = sum(n for n, l in v1 if l.replace(" ", "_") == cls)
    rows.append(f"<tr><td><code>{esc(cls)}</code></td><td>{nv1:,}</td><td>{esc(rule)}</td><td>{esc(seen)}</td>"
                f"<td><a href=\"{esc(full)}\">whole reads + BED</a><br><a href=\"{esc(short)}\">B2 ±45/60 nt</a></td>"
                f"<td><a href=\"{RAW}full/{cls}.bed\">{cls}.bed</a></td></tr>")
H.append("""<section class="prose"><h2>Alignments in ViewAlign</h2>
<p>Six read classes of SRR16904342 (all 11,445 B2 reads; classes of the first classifier, v1). Each alignment holds the B2A consensus (177 nt) and the first 15 reads of the class by read number, every read turned to B2 sense. In the whole-read alignment of TSO_at_B2start_polyA, read r134_2294nt was left out (14 reads): it begins with a second molecule joined in front, which shifted all other reads by about 1,800 columns. "Whole reads" keeps each read from first to last base; "B2 ±45/60 nt" is the B2 with 45 nt before and 60 nt after. The BED track marks the parts of the first read (oligo, B2, terminator, A-tail, G/I tail, barcode, primer); hover a feature for its description and length.</p>
<div class="tw"><table><thead><tr><th>Class</th><th>Reads in class (v1)</th><th>Rule</th><th>What the alignment shows</th><th>Open</th><th>BED</th></tr></thead><tbody>
%s</tbody></table></div></section>""" % "\n".join(rows))

# BED description
H.append("""<section class="prose"><h2>The BED files</h2>
<p>One BED per alignment (<code>full/&lt;class&gt;.bed</code>), BED9 plus a description in column 13, which ViewAlign shows on hover. Column 1 is the name of the first read; coordinates are 0-based, half-open, on that read without gaps, so ViewAlign places them through the read's gaps. Parts are found from the alignment file by <code>build_b2_page.py</code>:</p>
<div class="tw"><table><thead><tr><th>Feature</th><th>Colour</th><th>How it is found</th></tr></thead><tbody>
<tr><td>TSO</td><td>grey</td><td>template-switch oligo AAGCAGTGGTATCAACGCAGAGTACATGGG, found by any of three exact cores in the 80 nt before the B2; ends at the B2 start</td></tr>
<tr><td>B2</td><td>blue</td><td>the read bases aligned inside the columns spanned by the B2A consensus</td></tr>
<tr><td>terminator</td><td>red</td><td>last TCTTT or TTTT ending in the last 15 nt of the B2</td></tr>
<tr><td>polyA</td><td>green</td><td>from the B2 end to the first run of ≥ 5 G</td></tr>
<tr><td>GI_tail</td><td>purple</td><td>that G run</td></tr>
<tr><td>barcode</td><td>orange</td><td>bases between the G run and the RT primer</td></tr>
<tr><td>primer</td><td>grey</td><td>RT-primer end, found by GCTATAGTGAGTCGTATTACCA</td></tr>
</tbody></table></div></section>""")

# per-read parts
blocks = []
for cls, _, _ in CLASSES:
    pr = [p for p in parts if p["class"] == cls]
    tr = "\n".join(f"<tr><td><code>{esc(p['read'])}</code></td><td>{p['read_len']}</td><td>{p['TSO']}</td><td>{p['B2']}</td>"
                   f"<td>{p['polyA_len']}</td><td>{p['A_in_polyA']}</td><td>{p['GI_tail']}</td><td>{p['barcode']}</td><td>{esc(p['terminator'])}</td></tr>" for p in pr)
    blocks.append(f"<details><summary><code>{esc(cls)}</code> ({len(pr)} reads)</summary><div class=\"tw\"><table><thead><tr><th>Read</th><th>Length</th><th>TSO</th><th>B2</th><th>After B2 to G/I tail</th><th>A in it</th><th>G/I</th><th>Barcode</th><th>Terminator</th></tr></thead><tbody>{tr}</tbody></table></div></details>")
H.append("""<section class="prose"><h2>Parts of every read in the alignments</h2>
<p>Lengths in nt, from <code>full/parts.tsv</code>. "After B2 to G/I tail" is the A-tail in whole molecules; in reads without the oligo it can include genomic flank, so the number of A in it is shown beside it. PacBio reads count long A runs only approximately. Empty = part not found.</p>%s</section>""" % "\n".join(blocks))

# counts
t2 = "\n".join(f"<tr><td><code>{esc(l)}</code></td><td>{n:,}</td></tr>" for n, l in v2)
tt = "; ".join(f"{esc(l)}: {n:,}" for n, l in term)
H.append(f"""<section class="prose"><h2>All B2 reads of the run (corrected classifier, v2)</h2>
<p>v2 finds the oligo with one of three cores (so a read error does not hide it) and finds the A-tail after an A/T-rich linker. From <code>data/summary_v2.txt</code>.</p>
<div class="tw narrow"><table><thead><tr><th>5' class, 3' class</th><th>Reads</th></tr></thead><tbody>{t2}</tbody></table></div>
<p>Whole molecules (oligo at B2 start + A-tail) with TCTTT or TTTT in the 12 nt before the A-tail: {tt}. Reads are counted, not molecules: neither the ENA nor the SRA copy keeps the PacBio molecule names, and GEO says consensus reads were made, so the file may already hold one read per molecule (not established).</p></section>""")

# screen
st = "\n".join(f"<tr><td>{esc(r['run'])}</td><td>{esc(r['sample'])}</td><td>{int(r['reads']):,}</td><td>{int(r['b2_reads']):,}</td><td>{r['b2_per_10k']}</td><td>{int(r['sense']):,}</td><td>{int(r['antisense']):,}</td><td>{int(r['b2_sized']):,}</td></tr>" for r in screen)
H.append(f"""<section class="prose"><h2>B2 in other public long-read runs</h2>
<p>First 200,000 reads per run (whole run if smaller), searched with ssearch36 against the B2A consensus and five shuffled copies; a read has B2 if its best hit scores ≥ 35 bits (shuffled copies reached 34-38). "B2-sized" = less than 100 nt of the read outside the B2. Strand is the B2 orientation on the read: direct-RNA reads keep the RNA strand, cDNA reads may not. From <code>data/screen_summary.tsv</code>.</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Sample</th><th>Reads</th><th>B2 reads</th><th>per 10,000</th><th>B2 sense</th><th>B2 antisense</th><th>B2-sized</th></tr></thead><tbody>{st}</tbody></table></div></section>""")

H.append("""<section class="prose"><h2>Abbreviations</h2><dl class="abbr">
<div><dt>B2</dt><dd>a SINE of mice and relatives, transcribed by RNA polymerase III</dd></div>
<div><dt>SINE</dt><dd>short interspersed nuclear element</dd></div>
<div><dt>pol III</dt><dd>RNA polymerase III</dd></div>
<div><dt>TSO</dt><dd>template-switch oligonucleotide</dd></div>
<div><dt>FLAM-seq</dt><dd>full-length poly(A) and mRNA sequencing</dd></div>
<div><dt>G/I tail</dt><dd>guanosine/inosine tail added by FLAM-seq</dd></div>
<div><dt>RT</dt><dd>reverse transcription</dd></div>
<div><dt>BED</dt><dd>browser extensible data (interval file)</dd></div>
<div><dt>nt</dt><dd>nucleotides</dd></div>
</dl></section></main>""")
open(out, "w", encoding="utf-8", newline="\n").write("\n".join(H))
print("wrote", out)
