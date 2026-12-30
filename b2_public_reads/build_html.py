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

# ---- night 2026-11-29 results ----
def rows_tsv(fn):
    return list(csv.DictReader(open(os.path.join(d, "data", fn), encoding="utf-8"), delimiter="\t"))


ends = rows_tsv("ends_summary.tsv")
runs = {r["run"]: r for r in rows_tsv("screen_runs.tsv")}
METHOD = {"PRJNA779378": "FLAM-seq (PacBio, SMART oligo)", "PRJDB15682": "nanopore cDNA (trimmed reads)",
          "PRJNA1157309": "PAIso-seq2 (PacBio arrays)", "PRJNA1329216": "PAIso-seq2 (PacBio arrays)",
          "PRJNA1249412": "PAIso-seq2 (PacBio arrays)", "PRJNA1157193": "PAIso-seq (PacBio)",
          "PRJNA529588": "PAIso-seq (PacBio)", "PRJNA860296": "PAIso-seq (PacBio)", "PRJNA729864": "PAIso-seq (PacBio subreads)",
          "PRJNA947647": "nanopore PCR-cDNA", "PRJNA928732": "PALS-NS nanopore cDNA", "PRJNA1034151": "nanopore PCR-cDNA",
          "PRJNA780496": "nanopore direct RNA", "PRJNA1145116": "nanopore direct RNA (NERD-seq / standard)",
          "PRJNA719114": "nanopore (GEO: direct RNA)", "PRJNA1229591": "nanopore direct RNA", "PRJNA497103": "nanopore direct RNA"}
er = []
for r in sorted(ends, key=lambda x: -(int(x["at_start"]) + int(x["readstart"]))):
    st = runs.get(r["run"], {}).get("study", "")
    er.append(f"<tr><td>{esc(r['run'])}</td><td>{esc(r['sample'])}</td><td>{esc(METHOD.get(st, st))}</td><td>{int(r['b2_reads']):,}</td>"
              f"<td>{esc(r['anchor'])}</td><td>{esc(r['peak_d'])}</td><td>{int(r['at_start']):,}</td><td>{int(r['at_start_polyA']):,}</td>"
              f"<td>{int(r['readstart']):,}</td><td>{int(r['readstart_polyA']):,}</td></tr>")
whole_sets = [r for r in ends if int(r["at_start"]) >= 50 or int(r["readstart"]) >= 100]

tails = {}
for fn in sorted(os.listdir(os.path.join(d, "data"))):
    m = re.match(r"(SRR\d+)_summary\.txt$", fn)
    if not m: continue
    for line in open(os.path.join(d, "data", fn), encoding="utf-8"):
        f = line.rstrip("\n").split("\t")
        if len(f) == 6 and f[0] in ("b2_whole", "no_b2", "b2_other"):
            tails[(m.group(1), f[0])] = f
sc = {}
for line in open(os.path.join(d, "data", "size_control.txt"), encoding="utf-8"):
    f = line.rstrip("\n").split("\t")
    sc[(f[0], f[2])] = {"ins": f[1].replace("insert ", ""), "n": f[3].split()[1], "med": f[5].split()[1], "ge": f[7].split()[1]}
FRAC = [("SRR16904342", "nuclei 1"), ("SRR16904343", "nuclei 2"), ("SRR16904344", "cytoplasm 1"), ("SRR16904345", "cytoplasm 2")]
tr = []
for rn, lab in FRAC:
    b, o = tails[(rn, "b2_whole")], tails[(rn, "no_b2")]
    s = sc[(rn, "no_b2_size_matched")]
    tr.append(f"<tr><td>{rn}</td><td>{lab}</td><td>{int(b[1]):,}</td><td>{b[3]} ({b[2]}-{b[4]})</td><td>{b[5]}</td>"
              f"<td>{int(o[1]):,}</td><td>{o[3]} ({o[2]}-{o[4]})</td><td>{o[5]}</td><td>{s['ins']}</td><td>{int(s['n']):,}</td><td>{s['med']}</td><td>{s['ge']}</td></tr>")

cs_lines = open(os.path.join(d, "data", "copies_summary.txt"), encoding="utf-8").read().splitlines()
ctrl = {m.group(1): (int(m.group(2)), int(m.group(3)), int(m.group(4))) for m in
        (re.match(r"control (ctrl\d): n (\d+), assigned (\d+), assigned to own copy (\d+)", l) for l in cs_lines) if m}
molr = [re.match(r"(SRR\d+): whole molecules with a hit (\d+), assigned (\d+), distinct copies (\d+)", l) for l in cs_lines]
molr = [m.groups() for m in molr if m]
post = open(os.path.join(d, "data", "copies_post.txt"), encoding="utf-8").read().splitlines()
t2 = [re.match(r"copy (\d+) (\S+) (\d+) (\d+): (\d+) molecules", l) for l in post]
t2 = [m.groups() for m in t2 if m]
m3 = re.search(r"measured read tail (\d+);.*?\(tail not genomic\) (\d+);", "\n".join(post))
mg = re.search(r"closed runs\): n (\d+), median (\d+), 90th pct (\d+)", "\n".join(post))
amb = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(os.path.join(d, "data", "copies_ambiguous.tsv"), encoding="utf-8").read().splitlines()}
sub = [l.split("\t") for l in open(os.path.join(d, "data", "copies_subfamily.txt"), encoding="utf-8").read().splitlines() if l.count("\t") == 3]
molfam, ctlfam = {}, {}
for g, fam, n, _ in sub:
    (ctlfam if g == "control" else molfam)[fam] = (ctlfam if g == "control" else molfam).get(fam, 0) + int(n)
mt, ct = sum(molfam.values()), sum(ctlfam.values())
famrows = "\n".join(f"<tr><td>{f}</td><td>{molfam.get(f,0):,} ({100*molfam.get(f,0)/mt:.1f} %)</td><td>{ctlfam.get(f,0):,} ({100*ctlfam.get(f,0)/ct:.1f} %)</td></tr>"
                    for f in ("B2_Mm1a", "B2_Mm1t", "B2_Mm2", "none"))
idl = [l for l in open(os.path.join(d, "data", "copies_subfamily.txt"), encoding="utf-8") if l.startswith("n ")][0].strip()

H.append(f"""<section class="answer prose"><h2>Night of 29 November: what the other datasets and the genome add</h2><ul class="tight">
<li>B2 at the molecule 5' end is found in {len(whole_sets)} of {len(ends)} screened public runs (at least 50 oligo-anchored reads, or at least 100 reads that start with B2). The strongest evidence is in libraries whose 5' oligo marks the RNA end: FLAM-seq brain, nanopore cDNA of oocytes ({int(next(r for r in ends if r['run']=='SRR23943001')['at_start']):,} reads) and cortex ({int(next(r for r in ends if r['run']=='SRR26622714')['at_start']):,}), PAIso-seq and PAIso-seq2 of oocytes, 2-cell embryos and spermatids; most of these carry an A-tail. Direct-RNA runs (no 5' oligo) give weaker evidence, and some (spermatids) show few A-tails. The human HeLa run, a negative control, has {next(r for r in ends if r['run']=='SRR16904308')['b2_reads']} B2 reads. Table below.</li>
<li>In FLAM-seq brain, whole B2 molecules carry longer A-tails than other RNAs of the same size in both nuclear and both cytoplasmic samples, and they are far more frequent in nuclei.</li>
<li>Copy search: {sum(int(m[2]) for m in molr):,} of {sum(int(m[1]) for m in molr):,} brain whole molecules are assigned to one genomic copy (control: {ctrl['ctrl0'][2]:,} of {ctrl['ctrl0'][0]:,} known copies assigned to their own copy, none to a wrong one). The paper's testis copies 24 and 29 are among them. For {int(m3.group(2)):,} of {int(m3.group(1)):,} assigned molecules the A-tail is at least 50 nt longer than the A-run in the genome after the copy (median {mg.group(2)} nt), so the tail is added, not genomic.</li>
<li>Transcribed copies are mostly young: B2_Mm1a is {100*molfam.get('B2_Mm1a',0)/mt:.0f} % of molecules but {100*ctlfam.get('B2_Mm1a',0)/ct:.0f} % of random copies.</li>
</ul></section>""")

H.append(f"""<section class="prose"><h2>Whole B2 molecules in public long-read datasets</h2>
<p>Each run: first 200,000 reads (30,000 PAIso-seq2 arrays; whole run if smaller). Every B2 read (best ssearch36 hit to B2A ≥ 35 bits) is turned to B2 sense. A 5' oligo of the library is looked for in the 120 nt before the B2: SMART (…GCAGAGTACAT), ONT strand-switch primer (…GGTGCTGATATTGCT) or Illumina read-1 (…ACGCTCTTCCGATCT, PAIso-seq2). d = nt between that oligo core and the B2; the most common d among B2 hits that start at B2A position 1-3 is the library's peak (the oligo's own tail, a barcode or a UMI). "At 5' end" = B2 starts at position 1-3 and d is within 4 nt of the peak. For reads without any oligo (direct RNA, trimmed cDNA) "B2 starts the read" = B2 starts within the first 25 nt of the read and at position ≤ 25. A-tail = a run of ≥ 10 A within 60 nt after the B2 (A/T-rich linker allowed). From <code>data/ends_summary.tsv</code> (script 14_ends_general.sh).</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Sample</th><th>Method</th><th>B2 reads</th><th>5' oligo</th><th>Peak d</th><th>B2 at 5' end</th><th>…with A-tail</th><th>B2 starts the read</th><th>…with A-tail</th></tr></thead><tbody>
{''.join(er)}</tbody></table></div>
<p>In PAIso-seq2, which does not select poly(A), most B2-started reads without an A-tail by this rule continue past the terminator into genomic flank (read-through), so they are not counted as non-polyadenylated B2 RNA.</p></section>""")

H.append(f"""<section class="prose"><h2>A-tail lengths in FLAM-seq brain: nuclei and cytoplasm</h2>
<p>Rule fixed before results: read oriented by the RT primer; the G/I tail is the last run of ≥ 5 G within 40 nt before the primer; the A-tail is the A-rich stretch before it (walk back while ≥ 8 of the last 10 bases are A). Only reads with the 5' oligo; reads with two primers (joined molecules, 17-25 % of each run) are left out. Size-matched control: reads without B2 whose insert (read length minus tail) lies between the 10th and 90th percentile of the B2-molecule inserts of the same run. Values: n, median (quartiles), share ≥ 200 nt. From <code>data/SRR*_summary.txt</code> and <code>data/size_control.txt</code>.</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Fraction</th><th>B2 whole n</th><th>B2 whole tail</th><th>≥ 200</th><th>All non-B2 n</th><th>Non-B2 tail</th><th>≥ 200</th><th>Size range</th><th>Size-matched non-B2 n</th><th>Median</th><th>≥ 200</th></tr></thead><tbody>
{''.join(tr)}</tbody></table></div>
<p>Control with a known answer: reads without B2 have longer tails in nuclei than in cytoplasm, as Alles et al. 2023 report. Short molecules in general carry longer tails, so the fair comparison is with size-matched reads; B2 molecules are longer there too, in all four samples. PacBio counts long A runs only approximately; the same error applies to every read of a run.</p></section>""")

mr = "".join(f"<tr><td>{a}</td><td>{int(b):,}</td><td>{int(c):,}</td><td>{int(e):,}</td></tr>" for a, b, c, e in molr)
t2r = "".join(f"<tr><td>{a}</td><td>{b}:{int(c):,}-{int(e):,}</td><td>{f}</td></tr>" for a, b, c, e, f in t2)
H.append(f"""<section class="prose"><h2>Genomic copies of the whole molecules</h2>
<p>Library: the owner's sear2k B2A copies of GRCm38 (247,800, each with 50 nt of flank; <code>mmu-B2A.bnk</code>). Query: the B2 part of every whole molecule of the four brain runs. blastn (word 11); hits at one genomic place are one copy. A molecule is assigned when its best copy covers ≥ 90 % of it at ≥ 95 % identity and scores ≥ 10 bits more than any other copy. Control: 2,000 random copies searched as queries, exact and with 2 % substitutions: assigned {ctrl['ctrl0'][1]:,} and {ctrl['ctrl2'][1]:,}, to their own copy {ctrl['ctrl0'][2]:,} and {ctrl['ctrl2'][2]:,}. (The UCSC RepeatMasker library was meant to be added; its build failed on a line-ending problem and was left out after the next check showed few molecules lack a library copy.) From <code>data/copies_*.txt</code> (scripts 12, 15, 16).</p>
<div class="tw narrow"><table><thead><tr><th>Run</th><th>Whole molecules with a hit</th><th>Assigned</th><th>Different copies</th></tr></thead><tbody>{mr}</tbody></table></div>
<p>Unassigned molecules: {amb.get('margin_below_10_bits',0):,} fail only the 10-bit margin (near-identical copies; {amb.get('exact_tie',0):,} exact ties), {amb.get('identity_below_95',0):,} identity, {amb.get('coverage_below_0.9',0):,} coverage. Identity to the best copy: {esc(idl)}.</p>
<p>Copies from the owner's 2025 testis Table 2 among the brain molecules (assigned within 300 bp):</p>
<div class="tw narrow"><table><thead><tr><th>Table 2 copy</th><th>GRCm38</th><th>Molecules</th></tr></thead><tbody>{t2r}</tbody></table></div>
<p>A-tail origin: for each assigned molecule, the A-rich run in the genome right after the copy (in its 50-nt flank) against the read's A-tail. Genomic runs: median {mg.group(2)} nt, 90th percentile {mg.group(3)} nt, none reaching the flank end. Read tail ≥ genomic run + 50 nt in {int(m3.group(2)):,} of {int(m3.group(1)):,} molecules: the tail is added after transcription.</p>
<p>RepeatMasker subfamily of the best copy (UCSC mm10 rmsk record overlapping the copy by ≥ 50 nt):</p>
<div class="tw narrow"><table><thead><tr><th>Subfamily</th><th>Whole molecules</th><th>2,000 random copies</th></tr></thead><tbody>{famrows}</tbody></table></div></section>""")

# ---- pol III dependence and other SINE families ----
pl = [l.split("|") for l in open(os.path.join(d, "data", "pol3_summary.txt"), encoding="utf-8").read().splitlines() if "|" in l]
POLNOTE = {"B2": "B2 SINE", "5S": "pol III, needs TFIIIC (positive control; few reads)", "7SL": "pol III",
           "7SK": "pol III, TFIIIC-independent", "RPPH1": "pol III, TFIIIC-independent", "Gapdh": "pol II", "Actb": "pol II",
           "tRNA": "mature tRNA (lost by library size)", "U6": "U6 (lost by library size)"}
prow = []
for p in pl:
    name = p[0].strip(); g = {}
    for part in p[1:5]:
        f = part.split()
        g[f[0]] = f[1]
    rat = re.search(r"ratio 4h ([\d.]+), 24h ([\d.]+)", p[5])
    prow.append(f"<tr><td>{esc(name)}</td><td>{esc(POLNOTE.get(name, ''))}</td><td>{g['ctrl_4h']}</td><td>{g['dTAG13_4h']}</td><td>{rat.group(1)}</td><td>{g['ctrl_24h']}</td><td>{g['dTAG13_24h']}</td><td>{rat.group(2)}</td></tr>")
H.append(f"""<section class="prose"><h2>Pol III dependence: TFIIIC depletion in embryonic stem cells</h2>
<p>Public total RNA-seq of Schnabl-Baumgartner et al. 2026 (GEO GSE297833): mouse embryonic stem cells with GTF3C1 (TFIIIC subunit) tagged for degradation, control or dTAG13 for 4 h and 24 h, 3 replicates each. Read 1 of each run was aligned (bowtie2, very-sensitive-local) to a small panel: the B2A consensus, mature tRNAs, 5S, 7SK, U6, RNase P RNA (RPPH1), 7SL, Gapdh and Actb; values are reads per million reads, mean of 3 replicates. From <code>data/pol3_summary.txt</code>.</p>
<div class="tw"><table><thead><tr><th>RNA</th><th>Polymerase / role</th><th>Control 4 h</th><th>dTAG13 4 h</th><th>Ratio</th><th>Control 24 h</th><th>dTAG13 24 h</th><th>Ratio</th></tr></thead><tbody>{''.join(prow)}</tbody></table></div>
<p>B2 RNA falls by about a fifth after TFIIIC loss, with no overlap between replicates; 5S falls more, while the TFIIIC-independent pol III RNAs (7SK, RPPH1) and the pol II mRNAs do not fall. The B2 drop is a lower bound for its pol III part, because these short reads also count B2 sequence inside pol II transcripts.</p></section>""")

# TLDR-seq (cap-trapped, 3' adapter ligation) mouse ES cells, full runs (16.8 M reads; toy files kept in data/ for the record)
tl_end = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "tldr_full_ends_summary.tsv"), encoding="utf-8") if l.strip()][1:]
tl_pan = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "tldr_full_panel_summary.tsv"), encoding="utf-8") if l.strip()][1:]
cap_of = {"U1": "TMG cap (pol II)", "U2": "TMG cap (pol II)", "histone": "m7G cap (pol II)", "Gapdh": "m7G cap (pol II)", "Actb": "m7G cap (pol II)",
          "B2": "? (pol III start expected)", "7SK": "methyl-phosphate cap (pol III)", "U6": "methyl-phosphate cap (pol III)",
          "5S": "none, 5' triphosphate (pol III)", "7SL": "none, 5' triphosphate (pol III)", "tRNA": "none (pol III, processed)", "RPPH1": "none, 5' triphosphate (pol III)"}
tp = {}
for r in tl_pan:
    g = r[1]; tp.setdefault(g, [0, 0, 0])
    for i in range(3): tp[g][i] += int(r[2 + i])
def pct(v):
    return f'{100*v[2]/v[1]:.2f}' if v[1] >= 100 else 'n &lt; 100'
torder = ["U2", "U1", "histone", "Gapdh", "Actb", "B2", "7SK", "5S", "7SL", "RPPH1", "tRNA", "U6"]
trow = "".join(f"<tr><td>{esc(g)}</td><td>{esc(cap_of[g])}</td><td>{tp[g][0]:,}</td><td>{tp[g][1]:,}</td><td>{tp[g][2]:,}</td><td>{pct(tp[g])}</td></tr>" for g in torder if g in tp)
tsum = [sum(int(r[k]) for r in tl_end) for k in (2, 7, 8, 9)]
H.append(f"""<section class="prose"><h2>A cap-trapped library: TLDR-seq of mouse embryonic stem cells</h2>
<p>TLDR-seq (true length of diverse capped RNA sequencing; Auxillos et al. 2025, NAR; GEO GSE279131) ligates an adapter to the 3' end of all RNA, keeps only molecules that pass cap trapping, and adds a 5' adapter; nanopore reads then run from the RNA's first base to its 3' end, tail included, with no oligo(dT). Three mouse embryonic stem cell runs (SRR30923612, SRR30923620, SRR30923611), all reads (4.53, 7.23 and 5.02 M): {tsum[0]:,} B2 reads, {tsum[1]:,} whole B2 molecules (B2 from consensus position 1-3 right after the 5' adapter), {tsum[2]:,} of them with an A-run after the B2 (≥ 10 A within 60 nt, A/T linker allowed, as in the table of public runs above), {tsum[3]:,} of those with TTTT or TCTTT just before it. From <code>data/tldr_full_ends_summary.tsv</code> (scripts 105, 106, 14b; the shuffled B2 controls reached 38.7-42.3 bits in these large runs, above the 35-bit read threshold, so the B2 read count includes some noise; whole molecules also need the adapter right before B2 position 1).</p>
<p>Cap trapping should remove pol III RNAs, which start with a triphosphate. To see how strict it is, the same reads were mapped to a panel of RNAs with known 5' ends; a molecule counts as whole when it starts at reference position 1-3 at the same distance from the 5' adapter, and "with A-run" here means ≥ 10 A starting within 15 nt after the aligned end (a stricter rule, so B2 has fewer than above). Gapdh and Actb give no whole molecules because their RefSeq 5' ends do not match the reads (not studied). Pooled over the three runs, from <code>data/tldr_full_panel_summary.tsv</code> (script 102b):</p>
<div class="tw"><table><thead><tr><th>RNA</th><th>5' end</th><th>Reads</th><th>Whole molecules</th><th>Whole, with A-run</th><th>% with A-run</th></tr></thead><tbody>{trow}</tbody></table></div>
<p>Cap trapping leaks: uncapped pol III RNAs (5S, 7SL, RPPH1) and 7SK, which has no m7G cap, come through as whole molecules in thousands, so this library cannot tell whether B2 RNAs carry a cap. The tail result is clear: most whole B2 molecules end in an A-run, while every other whole RNA in the same reads, capped or not, almost never does, so neither the library nor nanopore sequencing adds A-runs to RNA 3' ends. Whole tailed B2 RNAs are thus found in a third library type, made by 3' ligation without oligo(dT), in a second cell type. Nanopore tail lengths are not used here.</p></section>""")
# FLEP-seq2 mouse organ atlas, 18 tissues x 2 replicates (scripts 122-124, 120 v10 rule h, 126 v2, hfull v2, 127 v3, 128 v2, 130, 131 v3,
# 132/133, 125 v2; owner cutoff for an added tail: excess > 80 nt). Spliced into build_html.py by splice_flep18.py.
fl = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "flep_full_summary.tsv"), encoding="utf-8") if l.strip()]
fh, fl = fl[0], fl[1:]
fi = {k: i for i, k in enumerate(fh)}
def fv(r, k): return int(r[fi[k]])
def tis_of(r): return r[1].replace("FLEP-seq2 ", "").rsplit("_rep", 1)[0]
TNAME = {"smallintestine": "small intestine", "largeintestine": "large intestine", "adrenalgland": "adrenal gland", "bonemarrow": "bone marrow"}
def tn(t): return TNAME.get(t, t)
ftis = []
for r in fl:
    if tis_of(r) not in ftis: ftis.append(tis_of(r))
SUMK = ("reads", "b2_reads", "whole", "tailed14", "A_at_adapter", "placed_excess_measured", "excess_gt80", "noise_n", "noise_gt80")
fpool = {t: {k: 0 for k in SUMK} for t in ftis}; fp99 = {t: [] for t in ftis}; nrep = {t: 0 for t in ftis}
for r in fl:
    t = tis_of(r); nrep[t] += 1; fp99[t].append(fv(r, "noise_p99"))
    for k in SUMK: fpool[t][k] += fv(r, k)
def rng(v): return f"{min(v)}" if min(v) == max(v) else f"{min(v)}-{max(v)}"
frow = "".join(f"<tr><td>{esc(tn(t))}</td><td>{fpool[t]['reads']:,}</td><td>{fpool[t]['b2_reads']:,}</td><td>{fpool[t]['whole']:,}</td><td>{fpool[t]['tailed14']:,} ({100*fpool[t]['tailed14']/fpool[t]['whole']:.0f} %)</td><td>{fpool[t]['A_at_adapter']:,}</td><td>{fpool[t]['placed_excess_measured']:,}</td><td><b>{fpool[t]['excess_gt80']:,}</b></td><td>{fpool[t]['noise_n']:,}</td><td>{fpool[t]['noise_gt80']:,}</td><td>{rng(fp99[t])}</td></tr>" for t in ftis)
ftot = {k: sum(fpool[t][k] for t in ftis) for k in SUMK}
frow += f"<tr><td><b>all 18 tissues</b></td><td>{ftot['reads']:,}</td><td>{ftot['b2_reads']:,}</td><td>{ftot['whole']:,}</td><td>{ftot['tailed14']:,} ({100*ftot['tailed14']/ftot['whole']:.0f} %)</td><td>{ftot['A_at_adapter']:,}</td><td>{ftot['placed_excess_measured']:,}</td><td><b>{ftot['excess_gt80']:,}</b></td><td>{ftot['noise_n']:,}</td><td>{ftot['noise_gt80']:,}</td><td>{rng([x for t in ftis for x in fp99[t]])}</td></tr>"
fexp = sum(fpool[t]['placed_excess_measured'] * fpool[t]['noise_gt80'] / fpool[t]['noise_n'] for t in ftis if fpool[t]['noise_n'])
fmed = {}
for line in open(os.path.join(d, "data", "flep_rule_h_distributions.txt"), encoding="utf-8"):
    if line.startswith("== "): org = line.split()[1]
    if line.strip().startswith("excess pct"): fmed[org] = int(line.split(":")[1].split()[0])
fcop = [int(x) for x in re.findall(r"\d+", open(os.path.join(d, "data", "flep_added80_copy_counts.txt"), encoding="utf-8").read())]
apct = [100 * fpool[t]['tailed14'] / fpool[t]['whole'] for t in ftis]
H.append(f"""<section class="prose"><h2>A ligation library from organs: FLEP-seq2 of 18 mouse tissues</h2>
<p>FLEP-seq2 (Lei et al. 2026, Nat Commun, <a href="https://doi.org/10.1038/s41467-026-71703-6">doi:10.1038/s41467-026-71703-6</a>; Genome Sequence Archive (GSA) CRA028430) depletes rRNA from total RNA, ligates an adapter to the RNA 3' end and marks the 5' end by strand switching; nanopore reads then cover the molecule from its first base to the 3' adapter, tail included, with no oligo(dT). All 36 runs (18 tissues, 2 replicates each) were taken from the authors' mm10 BAM files (primary records, adapters kept as soft clips) and searched for B2 as above; a molecule counts as whole when the strand-switch adapter sits right before B2 position 1-3 (peak distance 2-3 nt in every run). The testis replicate 2 BAM in GSA holds 5,834,276 reads, a third of the 16,083,932 in the paper's Table 1 (not explained). Replicates are pooled in the table; per-run values are in <code>data/flep_full_summary.tsv</code> (script 126):</p>
<div class="tw"><table><thead><tr><th>Tissue</th><th>Reads</th><th>B2 reads</th><th>Whole B2 molecules</th><th>With an A-run</th><th>Read ends in A at the 3' adapter</th><th>Placed, genome A-run measured</th><th>Added tail &gt; 80 nt</th><th>Read-through molecules (noise)</th><th>Noise &gt; 80 nt</th><th>Noise 99th percentile per run, nt</th></tr></thead><tbody>{frow}</tbody></table></div>
<p>Whole B2 molecules are found in every tissue, {min(fpool[t]['whole'] for t in ftis):,} to {max(fpool[t]['whole'] for t in ftis):,} per tissue; {min(apct):.0f}-{max(apct):.0f} % of them have an A-run after the B2. An A-run in the read can be the copy's own genomic A-run, so each tail was compared with the genome. "Placed" = the authors' alignment has mapping quality (MAPQ) ≥ 20 and aligns the read's B2 end base, which ties the read to one copy. For a read ending in A at the adapter, the 12 read bases before the A-run were matched in the genome next to the copy, and the excess = read A-run minus the genomic A-run there. The noise of this comparison was measured on molecules that read on through the A-run into the copy's flank (read length from the B2 end to the flank minus the genome length). Most placed tails are the copy's own A-run: the median excess is {min(fmed.values())}-{max(fmed.values())} nt per tissue (<code>data/flep_rule_h_distributions.txt</code>). With the cutoff excess &gt; 80 nt, {ftot['excess_gt80']:,} molecules carry an added tail, against {fexp:.0f} expected from the noise alone (noise fraction &gt; 80 nt times placed molecules, per tissue, summed). They come from {fcop[0]:,} copies, {fcop[-1]} of them with two or more such molecules (<code>data/flep_added80_copy_counts.txt</code>).</p>
<p>Evidence: <a href="{esc(va('proof/FLEP_B2_added80_evidence.fa', 'FLEP-seq2 B2 added tails >80 nt, 18 tissues'))}">alignment of the 15 copies with most added-tail molecules over all 36 runs</a> (each: the genome from 189 nt before the B2 end to 200 nt after it, flank in lower case; two other molecules of the same copy; up to three added-tail molecules; read to the 3' adapter, adapter in lower case). The copy with most added-tail molecules is chr5:73542175, where the genome has no A-run after the T-run.</p></section>""")
# FLEP-seq2 copies: T class and overlap with FLAM-seq proven copies (127 v3, 128 v2; 18 tissues pooled)
tcls, tov, sec = {}, {}, ""
for line in open(os.path.join(d, "data", "flep_tclass_overlap_summary.txt"), encoding="utf-8"):
    line = line.rstrip("\n")
    if line.startswith("== "): sec = line; continue
    if sec.startswith("== FLEP T class"):
        g_, c_, n_, _ = line.split("\t"); tcls.setdefault(g_, {})[c_] = int(n_)
    elif sec.startswith("== overlap"):
        m_ = re.match(r"(\S+) FLAM:(\S+) (\d+) of (\d+)", line)
        o_ = tov.setdefault(m_.group(1), [0, int(m_.group(4))]); o_[0] += int(m_.group(3)) if "proven_added" in m_.group(2) else 0
tgen = {}
for line in open(os.path.join(d, "data", "b2_tclass_v2_summary.txt"), encoding="utf-8"):
    f_ = line.split("\t")
    if f_[0] in ("genome", "proven_added") and len(f_) >= 3: tgen.setdefault(f_[0], {})[f_[1]] = int(f_[2])
tfi = {}
for line in list(open(os.path.join(d, "data", "flep_tclass_fisher.tsv"), encoding="utf-8"))[1:]:
    f_ = line.rstrip("\n").split("\t"); tfi[(f_[0], f_[4])] = (f_[7], f_[8])
def tpc(dd, strong=False):
    n_ = sum(dd.values()); t_ = dd.get("T+strong", 0) + (0 if strong else dd.get("T+weak", 0)); return f"{t_:,} ({100*t_/n_:.0f} %)"
TGL = [("added", "Added tail &gt; 80 nt"), ("templated", "A-run as long as the genome's (excess ≤ 24 nt)"), ("untailed", "No tail, 3' adapter at the B2 end"), ("readthrough", "Read-through into the copy's flank")]
def pv(t, g): return "" if g == "added" else f" <span class=\"fitwhy\">p {tfi[(t, g)][1]}</span>"
tcrow = "".join(f"<tr><td>{lab}</td><td>{sum(tcls[g].values()):,}</td><td>{tpc(tcls[g])}{pv('T+', g)}</td><td>{tpc(tcls[g], True)}{pv('T+strong', g)}</td><td>{tov[g][0]:,} ({100*tov[g][0]/tov[g][1]:.0f} %){pv('in_FLAM_proven', g)}</td></tr>" for g, lab in TGL)
tcrow += f"<tr><td>Genome (B2 copy library)</td><td>{sum(tgen['genome'].values()):,}</td><td>{tpc(tgen['genome'])}{pv('T+', 'genome')}</td><td>{tpc(tgen['genome'], True)}{pv('T+strong', 'genome')}</td><td></td></tr>"
tcrow += f"<tr><td>FLAM-seq brain, proven added (for comparison)</td><td>{sum(tgen['proven_added'].values()):,}</td><td>{tpc(tgen['proven_added'])}</td><td>{tpc(tgen['proven_added'], True)}</td><td></td></tr>"
def orp(t, g): return f"odds ratio {tfi[(t, g)][0]}, p {tfi[(t, g)][1]}"
H.append(f"""<section class="prose"><h2>FLEP-seq2: which copies the molecules come from</h2>
<p>Each placed FLEP-seq2 molecule was assigned to the B2 copy of the sear2k library whose B2 end lies within 20 nt of the molecule's genome B2-end base, same strand; the copy's T class is the one used above for FLAM-seq (T+ = AATAAA followed by a terminator; strong = ≥ 4 T, weak = TCTTT or TTT). Counts are distinct copies, 18 tissues pooled. The last column gives how many of these copies are also among the copies with proven added tails in FLAM-seq brain nuclei. p = two-sided Fisher exact test of the added-tail group against that group. From <code>data/flep_tclass_overlap_summary.txt</code> and <code>data/flep_tclass_fisher.tsv</code> (scripts 127, 128).</p>
<div class="tw"><table><thead><tr><th>Molecules (placed)</th><th>Copies</th><th>T+</th><th>T+ strong</th><th>Also proven added in FLAM-seq brain</th></tr></thead><tbody>{tcrow}</tbody></table></div>
<p>Copies whose molecules stop at the copy's end are mostly T+, whether the molecule carries an added tail, a templated A-run or no tail; read-through molecules come from copies that are T+ much less often. Added-tail copies are T+ somewhat more often than copies giving templated A-runs ({orp('T+', 'templated')}) and about as often as copies giving untailed molecules ({orp('T+', 'untailed')}). They are also more often among the FLAM-seq proven copies than copies giving templated ({orp('in_FLAM_proven', 'templated')}) or untailed molecules ({orp('in_FLAM_proven', 'untailed')}), so the two libraries, from different studies, point to the same tailed copies.</p></section>""")
# B2 copies across tissues (130, 131 v3, 132/133): paper style (2025 B2 paper), replicate noise floor, DESeq2 vs strict check, paper-way counts
pst = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "flep_expr_de_paper_style.tsv"), encoding="utf-8") if l.strip()]
psh, pst = pst[0], pst[1:]; pi_ = {k: i for i, k in enumerate(psh)}
psv = {(r[pi_["T"]], r[pi_["tissue"]]): r for r in pst}
prow = "".join(f"<tr><td>{esc(tn(t))}</td>" + "".join(f"<td>{int(psv[(T, t)][pi_['transcribed']]):,}</td>" for T in ("1", "3", "11")) + f"<td>{int(psv[('11', t)][pi_['specific']]):,}</td></tr>" for t in ftis if ("1", t) in psv)
vv = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "flep_expr_de_venn_pairs.tsv"), encoding="utf-8") if l.strip()][1:]
def vmed(typ, T):
    x = sorted(int(r[7]) for r in vv if r[0] == typ and r[3] == T); n_ = len(x)
    return (x[(n_ - 1) // 2] + x[n_ // 2]) / 2 if n_ else float("nan")
vrow = "".join(f"<tr><td>{lab}</td>" + "".join(f"<td>{vmed(typ, T):.0f} %</td>" for T in ("1", "3", "5", "11")) + f"<td>{sum(1 for r in vv if r[0] == typ and r[3] == '11')}</td></tr>" for typ, lab in (("replicates", "Two replicates of the same tissue"), ("tissues", "Two different tissues")))
ag = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "flep_expr_de_agreement.tsv"), encoding="utf-8") if l.strip()]
agh, ag = ag[0], ag[1:]; ai = {k: i for i, k in enumerate(agh)}
def asum(k): return sum(int(r[ai[k]]) for r in ag)
pwc = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "flep_paperway_compare.tsv"), encoding="utf-8") if l.strip()]
pwh, pwc = pwc[0], pwc[1:]; pwi = {k: i for i, k in enumerate(pwh)}
sp = [float(r[pwi["whole_spearman_vs_ours"]]) for r in pwc]
H.append(f"""<section class="prose"><h2>B2 copies across the 18 tissues</h2>
<p>Counts per B2 copy: whole molecules placed and assigned to one library copy (all 3' outcomes), per run (<code>data/flep_expr_totals.tsv</code>, script 130). The libraries hold some leftover genomic DNA, most in spleen and thymus. The number of DNA reads was estimated from the read density in the quietest tenth of the genome and subtracted from the total reads of each run (last column of that table, script 149); 0-7 % of the reads in most runs, 27 % in one thymus run, 38 % and 42 % in the two spleen runs. As in the 2025 B2 paper, each run was scaled to the run with the fewest reads and a copy counts as transcribed in a tissue at ≥ T scaled molecules (both replicates summed). From <code>data/flep_expr_de_paper_style.tsv</code> (script 131):</p>
<div class="tw"><table><thead><tr><th>Tissue</th><th>Copies, T ≥ 1</th><th>T ≥ 3</th><th>T ≥ 11</th><th>T ≥ 11, in this tissue only</th></tr></thead><tbody>{prow}</tbody></table></div>
<p>How much of "transcribed in one tissue only" is noise: the same threshold comparison was run on two libraries at a time, the two replicates of one tissue against two different tissues (replicate 1 vs replicate 1, replicate 2 vs replicate 2). Median share of transcribed copies seen in only one of the two libraries, from <code>data/flep_expr_de_venn_pairs.tsv</code>:</p>
<div class="tw narrow"><table><thead><tr><th>Pair</th><th>T ≥ 1</th><th>T ≥ 3</th><th>T ≥ 5</th><th>T ≥ 11</th><th>Pairs</th></tr></thead><tbody>{vrow}</tbody></table></div>
<p>Replicates of the same tissue already disagree on about half of their transcribed copies, so a single library cannot show which copies are tissue-specific; the difference between the two rows is the tissue signal. Copy by copy, two tests were run for each of the {len(ag)} tissue pairs on the {int(ag[0][ai['tested']]):,} copies with ≥ 5 molecules over all runs: DESeq2 with size factors fixed from the corrected total reads of each run, and a strict check (both replicates of one tissue above both of the other after scaling by reads, a binomial test of the pooled counts, Benjamini-Hochberg &lt; 0.05, and ≥ 10 molecules in the pair). DESeq2 called {asum('deseq2'):,} copy differences, the strict check {asum('strict'):,}; {asum('both_same_direction'):,} of the DESeq2 calls are strict calls in the same direction, {asum('deseq2_only')} are DESeq2-only and {asum('opposite')} go the opposite way (<code>data/flep_expr_de_agreement.tsv</code>). With two replicates DESeq2 is the more cautious test here. The 2025 paper's own counting (MAPQ ≥ 25, ≥ 100 aligned bases, reads merged per copy with bedtools merge -d -20) applied to the same whole molecules gives per-copy counts with Spearman correlation {min(sp):.2f}-{max(sp):.2f} with ours per run (<code>data/flep_paperway_compare.tsv</code>, scripts 132, 133); applied to all reads of these total-RNA libraries it does not work, because long reads of pol II RNAs span several copies and merge into one cluster.</p></section>""")
# Pol III ChIP-seq at B2 copies (scripts 139-144; data/chip_groups_liver.tsv). Inserted into build_html.py before "# Library methods".
cg = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "chip_groups_liver.tsv"), encoding="utf-8") if l.strip()]
cgh, cg = cg[0], cg[1:]; cgi = {k: i for i, k in enumerate(cgh)}
CGL = [("tRNA", "tRNA genes (positive control)"), ("B2_liver_molecules", "B2 copies with whole molecules in FLEP-seq2 liver"),
       ("B2_liver_templated", "&nbsp;&nbsp;of these, giving templated A-runs"), ("B2_liver_untailed", "&nbsp;&nbsp;giving untailed molecules"),
       ("B2_liver_readthrough", "&nbsp;&nbsp;giving read-through molecules"), ("B2_liver_added", "&nbsp;&nbsp;giving added tails &gt; 80 nt"),
       ("B2_other_tissues_only", "B2 copies with molecules only in other tissues"), ("B2_background", "All other B2 copies (no molecule in any tissue)")]
cgv = {r[cgi["group"]]: r for r in cg if r[cgi["mappable_only"]] == "FALSE"}
def cpv(r): p_ = r[cgi["wilcox_p_vs_background"]]; return "" if p_ == "NA" else p_
crow = "".join(f"<tr><td>{lab}</td><td>{int(cgv[g][cgi['copies']]):,}</td><td>{int(cgv[g][cgi['chip_reads']]):,}</td><td>{int(cgv[g][cgi['input_reads']]):,}</td><td><b>{float(cgv[g][cgi['pooled_ratio']]):.2f}</b></td><td>{100*float(cgv[g][cgi['share_bound']]):.1f} %</td><td>{cpv(cgv[g])}</td></tr>" for g, lab in CGL if g in cgv)
H.append(f"""<section class="prose"><h2>Pol III on the transcribed copies: ChIP-seq in liver</h2>
<p>Public pol III ChIP-seq of mouse liver (Canella et al. 2012, Genome Research, <a href="https://doi.org/10.1101/gr.130286.111">doi:10.1101/gr.130286.111</a>; GEO GSE33421; antibodies to the pol III subunits RPC1 and RPC4, with input; each of the two replicates is pooled chromatin of five livers collected at two circadian time points; 76-nt tags) was mapped to GRCm38 with bowtie2; reads with mapping quality ≥ 30 were counted in windows of ±100 nt around each B2 copy of the library and each tRNA gene (RepeatMasker tRNA class). ChIP = RPC1 and RPC4 pooled, input = both inputs; counts are scaled by the number of reads kept (scripts 139-144, <code>data/chip_groups_liver.tsv</code>). Liver is also one of the 18 FLEP-seq2 tissues, so the copies can be grouped by the whole molecules seen in liver. "Clearly bound" = ≥ 3 ChIP reads and ≥ 4 times the scaled input; p = Wilcoxon test of the per-copy log2 ratio against the last row.</p>
<div class="tw"><table><thead><tr><th>Copies</th><th>n</th><th>ChIP reads</th><th>Input reads</th><th>Pol III ChIP / input</th><th>Clearly bound</th><th>p</th></tr></thead><tbody>{crow}</tbody></table></div>
<p>Pol III is enriched at the B2 copies whose whole molecules are seen in liver, and much less at copies whose molecules come only from other tissues (ratio {float(cgv["B2_other_tissues_only"][cgi["pooled_ratio"]]):.2f}, against {float(cgv["B2_background"][cgi["pooled_ratio"]]):.2f} for the rest of the genome; that small difference is significant only because the groups are large). The added-tail group is too small in liver to test on its own. Restricting every group to copies with at least one input read (mappable copies) gives the same picture.</p></section>""")
# Pol III ChIP-seq in NIH3T3, mock and MHV68 (GSE288677; scripts 139-143, 145; data/chip_groups_nih3t3_*.tsv).
def nrd(x):
    t = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", f"chip_groups_nih3t3_{x}.tsv"), encoding="utf-8") if l.strip()]
    hh = {k: i for i, k in enumerate(t[0])}
    return {r[hh["group"]]: {k: r[i] for k, i in hh.items()} for r in t[1:] if r[hh["mappable_only"]] == "FALSE"}
NM, NV = nrd("mock"), nrd("MHV68")
NGL = [("tRNA", "tRNA genes (positive control)"), ("B2_any_molecules", "B2 copies with whole molecules in any FLEP-seq2 tissue"),
       ("B2_any_templated", "&nbsp;&nbsp;giving templated A-runs"), ("B2_any_untailed", "&nbsp;&nbsp;giving untailed molecules"),
       ("B2_any_readthrough", "&nbsp;&nbsp;giving read-through molecules"), ("B2_any_added", "&nbsp;&nbsp;giving added tails &gt; 80 nt"),
       ("B2_in_9plus_tissues", "&nbsp;&nbsp;seen in ≥ 9 of 18 tissues"), ("B2_background", "All other B2 copies (no molecule in any tissue)")]
def npv(r): v = r["wilcox_p_vs_background"]; return "" if v == "NA" else ("&lt; 1e-300" if float(v) == 0 else v)
nrow = "".join(f"<tr><td>{lab}</td><td>{int(NM[g]['copies']):,}</td><td><b>{float(NM[g]['pooled_ratio']):.2f}</b></td><td>{100*float(NM[g]['share_bound']):.1f} %</td><td>{npv(NM[g])}</td><td><b>{float(NV[g]['pooled_ratio']):.2f}</b></td><td>{100*float(NV[g]['share_bound']):.1f} %</td><td>{npv(NV[g])}</td></tr>" for g, lab in NGL)
H.append(f"""<section class="prose"><h2>Pol III on the transcribed copies: ChIP-seq in NIH3T3 cells, mock and MHV68-infected</h2>
<p>Public Polr3A ChIP-seq of mouse NIH3T3 fibroblasts, mock-treated or infected with murine gammaherpesvirus 68 (MHV68), which induces B2 transcription (Lari et al. 2025, PNAS, <a href="https://doi.org/10.1073/pnas.2507186122">doi:10.1073/pnas.2507186122</a>; GEO GSE288677; 2 ChIP replicates and 1 input per condition, 150-nt paired reads). The first 50 million read pairs of each run were mapped and counted as for liver (read 1 of proper pairs, mapping quality ≥ 30; 25-31 million reads kept per run). NIH3T3 is not a FLEP-seq2 tissue, so copies are grouped by whole molecules seen in any of the 18 tissues (script 145_chip_groups_any.R, <code>data/chip_groups_nih3t3_mock.tsv</code>, <code>data/chip_groups_nih3t3_MHV68.tsv</code>). Columns as in the liver table; p = Wilcoxon test against the last row.</p>
<div class="tw"><table><thead><tr><th rowspan="2">Copies</th><th rowspan="2">n</th><th colspan="3">Mock</th><th colspan="3">MHV68</th></tr><tr><th>ChIP / input</th><th>Clearly bound</th><th>p</th><th>ChIP / input</th><th>Clearly bound</th><th>p</th></tr></thead><tbody>{nrow}</tbody></table></div>
<p>In these cells pol III sits on the copies that give whole molecules in the mouse organs (ratio {float(NM["B2_any_molecules"]["pooled_ratio"]):.2f} mock, {float(NV["B2_any_molecules"]["pooled_ratio"]):.2f} infected, against {float(NM["B2_background"]["pooled_ratio"]):.2f} and {float(NV["B2_background"]["pooled_ratio"]):.2f} for the other copies), most of all on the copies seen in many tissues and on the added-tail copies ({float(NM["B2_any_added"]["pooled_ratio"]):.2f} mock, {float(NV["B2_any_added"]["pooled_ratio"]):.2f} infected; {int(NM["B2_any_added"]["copies"])} copies). Infection raises pol III at these same copies and not at the other copies or at tRNA genes. The cells, the mouse and the laboratory differ from the FLEP-seq2 atlas, so the agreement does not come from a shared sample.</p></section>""")
# Library methods, brief form of data/supp_table_methods.tsv (agent table 2026-12-02, quotes in data/supp_table_methods.md)
mt = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "supp_table_methods.tsv"), encoding="utf-8") if l.strip()][1:]
def cut(x):
    x = x.strip()
    for sep in ("; ", " ("):
        if sep in x: x = x.split(sep)[0]
    return x
def word(x):
    w = x.strip().split(" ")[0].rstrip(",;:").lower()
    return w if w in ("yes", "no", "partly") else cut(x)
def p3(x):
    return re.sub(r'\s*\([^()]{4,}\)', '', x).strip()
def ref(x):
    m = re.search(r"(19|20)\d\d", x)
    first = x.split(",")[0].split(" ")[0] if not x.startswith(("Name", "ONT")) else x.split(" ")[0]
    return f"{first} {m.group(0)}" if m and not x.startswith(("Name", "ONT")) else cut(x)
def fit(r):
    # suitability rule for whole pol III SINE RNAs with the RNA's own tail (owner asked for colours, 2026-12-02); from the table's own columns
    w = lambda x: x.strip().lower().split(" ")[0].rstrip(",;:")
    own, span, nona, pol3, five = w(r[7]), w(r[9]), w(r[8]), r[5].strip().lower(), r[4].strip().lower()
    if span not in ("yes", "partly"): return "no", "no read spans the molecule"
    if own != "yes": return "no", "tail made by primer or method"
    why = []
    if five.startswith("none"): why.append("5' end not marked")
    if span == "partly": why.append("5' end often lost")
    if nona != "yes": why.append("poly(A)-selected")
    if w(pol3) == "no": why.append("cap-dependent" if "cap" in five else "pol III 5' end not marked")
    return ("partly", "; ".join(dict.fromkeys(why))) if why else ("yes", "whole molecule, own tail, 5' end marked")
FITC = {"yes": "fit-y", "partly": "fit-p", "no": "fit-n"}
mrow = "".join(
    f"<tr class=\"{FITC[fit(r)[0]]}\"><td><b>{esc(cut(r[0]))}</b><br><span class=\"fitwhy\">{esc(fit(r)[1])}</span></td><td>{esc(ref(r[1]))}</td><td>{esc(cut(r[2]))}</td><td>{esc(cut(r[3]))}</td><td>{esc(cut(r[4]))}</td>"
    f"<td>{esc(cut(r[6]))}</td><td>{esc(word(r[7]))}</td><td>{esc(word(r[8]))}</td><td>{esc(p3(r[5]))}</td><td>{esc(p3(r[11]))}</td></tr>" for r in mt)
H.append(f"""<section class="prose"><h2>Library methods: what each read can show</h2>
<p>One row per RNA sequencing method met in this project. "Tail is the RNA's own" = the A-run in the read was in the RNA, not made by an oligo(dT) primer. "Pol III 5' end" = whether a 5'-triphosphate end (pol III RNA, B2, Alu) can be marked. Most cells are cut at the first clause (the pol III and "Used here" columns are not); the full table with references, evidence status and a source quote for each method's chemistry is <code>data/supp_table_methods.tsv</code> and <code>data/supp_table_methods.md</code> (draft supplementary table; papers read 2026-12-02, some only as abstract, as noted there). Row colour = fit for our task, by a fixed rule on the table's own columns: <b>green</b>, the tail is the RNA's own, one read spans the molecule, the 5' end is marked, non-poly(A) RNA is kept and a pol III 5' end is not excluded; <b>amber</b>, own tail and whole molecule but one of the other conditions fails (reason given); <b>red</b>, the tail is made by an oligo(dT) primer or added by the method, or no read spans the molecule.</p>
<div class="tw"><table class="mtab"><thead><tr><th>Method (fit for whole pol III SINE RNAs)</th><th>Reference</th><th>Platform</th><th>RNA input</th><th>5' end marked by</th><th>3' end captured by</th><th>Tail is the RNA's own</th><th>Non-poly(A) RNA</th><th>Pol III 5' end</th><th>Used here</th></tr></thead><tbody>{mrow}</tbody></table></div></section>""")
# TERA-seq 5TERA3, HeLa, Alu (scripts 112 v2, 113 v2; Slurm 34570012; data/tera_rel5full_summary.tsv = alu/results/tera/rel5full_summary.tsv)
te = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "tera_rel5full_summary.tsv"), encoding="utf-8") if l.strip()]
teh, te = te[0], te[1:]
tei = {k: i for i, k in enumerate(teh)}
te.sort(key=lambda r: -int(r[tei["reads_in"]]))
def tv(r, k): return int(r[tei[k]])
def tt(k): return sum(tv(r, k) for r in te)
terow = "".join(f"<tr><td>{esc(r[0])}</td><td>{tv(r,'reads_in'):,}</td><td>{tv(r,'with_rel5'):,}</td><td>{tv(r,'Alu_reads'):,}</td><td>{tv(r,'Alu_whole'):,}</td><td>{tv(r,'Alu_whole_Arun'):,}</td><td>{tv(r,'Alu_whole_rel3'):,}</td><td>{tv(r,'7SL_whole'):,}</td><td>{tv(r,'7SL_whole_Arun'):,}</td></tr>" for r in te)
H.append(f"""<section class="prose"><h2>Alu in a library that marks both native RNA ends: TERA-seq of HeLa cells</h2>
<p>TERA-seq (true end-to-end RNA sequencing; Ibrahim et al. 2021, NAR, <a href="https://doi.org/10.1093/nar/gkab713">doi:10.1093/nar/gkab713</a>) is nanopore direct RNA with adapters ligated to both native ends. In its 5TERA3 libraries, total RNA depleted of rRNA and "abundant small, non-coding RNAs" is treated with RppH (RNA 5' pyrophosphohydrolase) before 5' adapter ligation, so triphosphate pol III ends can be marked too, and the 3' adapter is ligated with or without a poly(A) tail. Human HeLa only, so this tests Alu, not B2; whether the small-RNA depletion probes also removed 7SL-like (Alu) RNA is not established. All reads of the three 5TERA3 runs (PRJNA673166) were trimmed with the authors' own 5'-adapter rule (cutadapt, REL5 adapter, error rate 0.29), searched for Alu, 7SL and BC200 and given the best family. Whole = sense, consensus start ≤ 3 and read start ≤ 5 nt after trimming; A-run as in the B2 table above; 3' adapter = the REL3 adapter found after the Alu. 7SL, a pol III RNA without a tail, is the control. From <code>data/tera_rel5full_summary.tsv</code> (scripts 112, 113):</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Reads</th><th>With 5' adapter</th><th>Alu reads</th><th>Whole Alu</th><th>Whole Alu with A-run</th><th>Whole Alu with 3' adapter</th><th>Whole 7SL</th><th>Whole 7SL with A-run</th></tr></thead><tbody>{terow}</tbody></table></div>
<p>The 5' mark works for pol III RNA: {tt('7SL_whole'):,} whole 7SL molecules start at the trimmed adapter, and {tt('7SL_whole_Arun')} of them end in an A-run. Whole Alu molecules are few ({tt('Alu_whole')}), and {tt('Alu_whole_Arun')} of them carry an A-run, so these libraries are too small to test Alu tails.</p></section>""")

os_rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "othersine_summary.tsv"), encoding="utf-8") if l.strip()]
seen_md5_dup = {"SRR25435221"}            # identical reads to SRR24283328 (same sample.fa md5)
bad_peak = {r[1] for r in os_rows if r[8] not in ("NA",) and int(r[8]) > 40}
alns = {fn.split("_")[1]: fn for fn in os.listdir(os.path.join(d, "other_sines")) if fn.endswith("_whole_polyA.fa")}
orow = []
for r in sorted(os_rows, key=lambda x: (x[0], -int(x[9]))):
    fam, run = r[0], r[1]
    note = "same reads as SRR24283328" if run in seen_md5_dup else ("peak distance not a 5' end" if run in bad_peak else "")
    link = ""
    if run in alns:
        link = f"<a href=\"{esc(va('other_sines/' + alns[run], fam + ' ' + run + ' whole molecules'))}\">alignment</a>"
    orow.append(f"<tr><td>{esc(fam)}</td><td>{esc(run)}</td><td>{esc(r[2])}</td><td>{int(r[3]):,}</td><td>{int(r[5]):,}</td><td>{esc(r[7])}</td><td>{esc(r[8])}</td><td>{int(r[9]):,}</td><td>{int(r[10]):,}</td><td>{int(r[11]):,}</td><td>{int(r[12]):,}</td><td>{link}</td><td>{note}</td></tr>")
H.append(f"""<section class="prose"><h2>Other SINE families with a polyadenylation signal and terminator</h2>
<p>The same screen and whole-molecule test, with SINEBase consensuses (sines.eimb.ru): CAN (carnivores), VES (bats), DIP (jerboas), Rhin-1 (horseshoe bats), TUB (tree shrew), C (lagomorphs), ERE-A (horse), CHRS-1 (ruminants). One run per public long-read study found by a records search; eight Darwin Tree of Life "transcriptomic" runs with mean read length 9-15 kb looked genomic and were left out, and no long-read RNA of moles (TAL) was found. Columns as in the B2 table. The SINEBase consensuses of several families end in their own A-rich tail, so for these families "with A-tail" may include the copy's genomic tail; the 5' result does not depend on it. From <code>data/othersine_summary.tsv</code>.</p>
<div class="tw"><table><thead><tr><th>SINE</th><th>Run</th><th>Sample</th><th>Reads</th><th>SINE reads</th><th>5' oligo</th><th>Peak d</th><th>At 5' end</th><th>…with A-tail</th><th>SINE starts read</th><th>…with A-tail</th><th>View</th><th>Note</th></tr></thead><tbody>{''.join(orow)}</tbody></table></div></section>""")

# ---- negative control and per-molecule proof ----
ends_b2 = {r["run"]: r for r in rows_tsv("ends_summary.tsv")}
scr_b2 = {r["run"]: r for r in rows_tsv("screen_summary.tsv")}
negrows = []
for rn, lab in FRAC:
    cells = [f"<td>{rn}</td><td>{lab}</td>"]
    for fam, es, ss in (("B2", ends_b2, scr_b2), ("B1", {r['run']: r for r in rows_tsv('neg_B1_ends.tsv')}, {r['run']: r for r in rows_tsv('neg_B1_screen.tsv')}),
                        ("B4", {r['run']: r for r in rows_tsv('neg_B4_ends.tsv')}, {r['run']: r for r in rows_tsv('neg_B4_screen.tsv')})):
        e, s = es[rn], ss[rn]
        share = 100 * int(e["at_start"]) / max(1, int(s["b2_reads"]))
        cells.append(f"<td>{int(s['b2_reads']):,}</td><td>{int(e['at_start']):,} ({share:.0f} %)</td>")
    negrows.append("<tr>" + "".join(cells) + "</tr>")
pf = open(os.path.join(d, "data", "proof_summary.txt"), encoding="utf-8").read().splitlines()
strict = {(l.split("\t")[0], l.split("\t")[1]): (int(l.split("\t")[3]), int(l.split("\t")[5])) for l in pf if "strict_added_molecules" in l}
t3 = {}
for l in pf:
    m = re.match(r"(\S+)\t(\S+)\tmolecules (\d+)\tunique_body_mapped (\d+)\tadded (\d+)\treadthrough (\d+)\tnot_longer (\d+)\tgenomic_open (\d+)\tgenomic_Arun_median (\S+)\tread_tail_median (\S+)\tadded_with_shorter_T_run (\d+)", l)
    if m: t3[(m.group(1), m.group(2))] = m.groups()
PLAB = {("B2", "SRR16904342"): "mouse brain nuclei 1", ("B2", "SRR16904343"): "mouse brain nuclei 2", ("CAN", "ERR14857342"): "dog CFA-MM1 cells",
        ("VES", "SRR37547736"): "Artibeus", ("B1", "SRR16904342"): "mouse brain nuclei 1 (T- control)", ("B1", "SRR16904343"): "mouse brain nuclei 2 (T- control)"}
prr = []
o35m = {}
for l in open(os.path.join(d, "data", "strict_ont35_summary.tsv"), encoding="utf-8").read().splitlines():
    f = l.split("\t")
    if len(f) >= 8: o35m[(f[0], f[1])] = (int(f[5]), int(f[7]))
for k in PLAB:
    g = t3[k]; s = o35m.get(k, strict[k])   # nanopore runs: proven count after the read A-run >= 35 rule
    pfa = f"proof/{k[0]}_{k[1]}_proof.fa"
    prr.append(f"<tr><td>{k[0]}</td><td>{esc(PLAB[k])}</td><td>{int(g[2]):,}</td><td>{int(g[3]):,}</td><td>{int(g[4]):,}</td><td>{int(g[5]):,}</td><td>{g[8]}</td><td>{int(g[10]):,}</td>"
               f"<td><b>{s[0]:,}</b> ({s[1]:,})</td><td><a href=\"{esc(va(pfa, k[0] + ' ' + k[1] + ' genome copy vs read'))}\">genome vs read</a></td></tr>")
H.append(f"""<section class="answer prose"><h2>Negative control and per-molecule proof</h2>
<p><b>Negative control.</b> B1 and B4 are mouse SINEs without the polyadenylation signal and terminator of B2 (T-, by sequence; no experiment has shown them unpolyadenylated). In the same FLAM-seq brain runs their sequence is common inside other RNAs, but whole molecules that start at the SINE's position 1 are rare:</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Fraction</th><th>B2 reads</th><th>B2 at 5' end (share)</th><th>B1 reads</th><th>B1 at 5' end</th><th>B4 reads</th><th>B4 at 5' end</th></tr></thead><tbody>{''.join(negrows)}</tbody></table></div>
<p><b>Per-molecule proof</b> (the owner's rule): a molecule counts only if its SINE body matches one genome copy uniquely (MAPQ ≥ 20 and second-best score ≤ 90 % of the best) and identically (PacBio: no mismatch; nanopore: ≤ 5 % differences for read errors), and that copy's genome lacks the long A-tail: the read's A-rich tail is more than 24 nt longer than the genome's A-rich stretch at the RNA end (A-rich: 10-nt windows with at least 8 A), and the read does not continue into the copy's own flank after its A-tail (read-through, ≥ 80 % identity over 20 nt). B2 and B1 rows use this rule (scripts 27_tail_origin_v4, 28_strict_proof_v2); the CAN and VES rows use the earlier contiguous A-run rule (27 v3). "Shorter T-run" = the read's longest T run at the SINE end is shorter than the genome's, i.e. the RNA ends inside the terminator, as in the 2025 paper's pol III category. The evidence alignments show, for up to 12 copies, the genome copy (body + 100 nt after) directly above a read from it. From <code>data/proof_summary.txt</code> (scripts 27_tail_origin_v3, 28_strict_proof).</p>
<div class="tw"><table><thead><tr><th>SINE</th><th>Sample</th><th>Whole molecules</th><th>Placed uniquely</th><th>Tail added</th><th>Read-through</th><th>Genomic A-rich end, median</th><th>Added with shorter T-run</th><th>Proven molecules (copies)</th><th>Evidence</th></tr></thead><tbody>{''.join(prr)}</tbody></table></div>
<p>Nanopore caveat (artefact checks, project README): in the yak x cattle nanopore cDNA run, whole 5S and U6 molecules, which are not polyadenylated in cells, also carry non-genomic A-runs of 40-240 nt (5 of 34 whole pol III control molecules), so on nanopore cDNA a long A-run does not by itself show an added tail; nanopore rows here are evidence of RNA 5' ends and copies, and the tail evidence rests on FLAM-seq. For the nanopore runs (CAN, VES) "Proven molecules" also requires a read A-run ≥ 35 nt (next section: the oligo(dT) primer alone gives 15-24 nt); the other columns are before that rule. Tail lengths on nanopore cDNA are capped by the primer, and CAN copies can be T+ or T- individually (the lab's CAN paper, as summarised in the project's manuscript_logic.md; not checked here); these copies have not yet been classified one by one. The mapping method was first checked on B2: it finds the same genome copies as the B2 copy library (identical genomic A-run length for 2,063 of 2,071 molecules placed by both).</p></section>""")

# ---- B2 T+/T- copies: proven polyadenylated vs read-through (FLAM-seq) ----
CLS = ["T+strong", "T+weak", "T-rudimentary", "PAS_noterm", "noPAS", "noPAS_ATTAAA"]
bt = [l.split("\t") for l in open(os.path.join(d, "data", "b2_tclass.txt"), encoding="utf-8").read().splitlines() if l.count("\t") == 3 and not l.startswith("proven_added_vs_")]
btm = {(g, c): (int(n), float(s)) for g, c, n, s in bt}
BGRP = [("genome", "all copies of the owner's sear2k B2A library (GRCm38)"), ("proven_added", "proven polyadenylated (FLAM-seq nuclei, 2 runs)"),
        ("placed_no_tail", "placed uniquely, RNA ends without an added tail"), ("placed_readthrough", "placed uniquely, RNA reads through into the flank")]
btr = []
for g, lab in BGRP:
    tot = sum(btm.get((g, c), (0, 0))[0] for c in CLS)
    btr.append(f"<tr><td>{esc(lab)}</td><td>{tot:,}</td>" + "".join(f"<td>{100*btm.get((g, c), (0, 0))[1]:.0f} %</td>" for c in CLS) + "</tr>")
bf = [l.rstrip("\n").split("\t") for l in open(os.path.join(d, "data", "b2_tclass_fisher.tsv"), encoding="utf-8")][1:]
CLAB = {"T+": "T+ (strong or weak)", "T+strong": "T+ strong", "PAS_noterm": "AATAAA without terminator"}
GLAB = {"placed_no_tail": "no added tail", "placed_readthrough": "read-through"}
bfr = "".join(f"<tr><td>{esc(CLAB.get(r[1], r[1]))}</td><td>{esc(GLAB.get(r[0], r[0]))}</td><td>{r[2]}</td><td>{r[3]}</td><td>{r[4]}</td></tr>" for r in bf)
H.append(f"""<section class="answer prose"><h2>B2 copies with and without a terminator: polyadenylated vs read-through</h2>
<p>The within-family control. Each B2 copy is classed from its own genomic sequence by the same rule as below for CAN (any AATAAA followed within 40 nt by ≥ 4 T = T+strong, by TCTTT/TTT = T+weak, by TCTT = rudimentary, by none = AATAAA without terminator; window = last 60 nt of the copy + 50-nt flank). In FLAM-seq the whole tail is read. Each placed molecule (unique, identical genome copy) falls in one of three groups: added tail (read A-rich tail longer than the copy's genomic A-rich end by more than 24 nt), read-through (the read continues into the copy's own flank), or no added tail. Of 4,057 placed molecules, 3,813 (94 %) carry an added tail, 164 (4 %) read through and 80 (2 %) end without one. Distinct copies, both nuclear runs. From <code>data/b2_tclass.txt</code> (scripts 27_tail_origin_v4, 28_strict_proof_v2, 33_b2_tclass_v2).</p>
<div class="tw"><table><thead><tr><th>Copies</th><th>n</th><th>T+ strong</th><th>T+ weak</th><th>Rudimentary TCTT</th><th>AATAAA, no terminator</th><th>No AATAAA</th><th>Only ATTAAA</th></tr></thead><tbody>{''.join(btr)}</tbody></table></div>
<div class="tw narrow"><table><thead><tr><th>Class</th><th>Compared with</th><th>Proven polyadenylated</th><th>Other group</th><th>Fisher p</th></tr></thead><tbody>{bfr}</tbody></table></div>
<p>Almost every placed B2 molecule carries an added tail. The tail goes with the terminator: copies whose RNA reads through into the flank are rarely strong T+ (5 % against 60 %) and often have AATAAA without a terminator (27 % against 3 %). This is the logic of the lab's papers: the polyadenylation signal works only after pol III has stopped at a terminator. The few copies whose RNA ends without a tail are only moderately less T+.</p></section>""")

# ---- CAN T+/T- copies and the nanopore primer rule ----
o35 = [l.split("\t") for l in open(os.path.join(d, "data", "strict_ont35_summary.tsv"), encoding="utf-8").read().splitlines() if l.strip()]
tc = [l.split("\t") for l in open(os.path.join(d, "data", "can_tclass_v2.txt"), encoding="utf-8").read().splitlines() if l.count("\t") == 3]
CLS = ["T+strong", "T+weak", "T-rudimentary", "PAS_noterm", "noPAS", "noPAS_ATTAAA"]
GRP = [("genome", "all CAN copies in the dog genome (sear)"), ("proven_added_readA35", "proven polyadenylated (read A-run ≥ 35)"),
       ("placed_not_added", "placed uniquely, tail not proven added"), ("added_but_readA_below35", "tail longer than genome but read A-run < 35")]
tcm = {(g, c): (int(n), float(s)) for g, c, n, s in tc}
tcr = []
for g, lab in GRP:
    tot = sum(tcm.get((g, c), (0, 0))[0] for c in CLS)
    tcr.append(f"<tr><td>{esc(lab)}</td><td>{tot:,}</td>" + "".join(f"<td>{100*tcm.get((g, c), (0, 0))[1]:.0f} %</td>" for c in CLS) + "</tr>")
o35r = "".join(f"<tr><td>{r[0]}</td><td>{r[1]}</td><td>{int(r[3]):,}</td><td>{int(r[5]):,}</td><td>{int(r[7]):,}</td></tr>" for r in o35)
H.append(f"""<section class="prose"><h2>CAN copies with and without a polyadenylation signal and terminator</h2>
<p><b>Nanopore cDNA needs one more rule.</b> Its anchored oligo(dT) RT primer gives a read A-run of 15-24 nt by itself (dog run ERR14857342: the main peak of all reads), and it can prime on a short genomic A-run, cutting the read there so that read-through is invisible. A tail on nanopore cDNA therefore counts as added only if the read A-run is also ≥ 35 nt (FLAM-seq is not affected: its G/I tail is added at the true RNA end).</p>
<div class="tw narrow"><table><thead><tr><th>SINE</th><th>Run</th><th>Proven before</th><th>Proven with read A-run ≥ 35</th><th>Copies</th></tr></thead><tbody>{o35r}</tbody></table></div>
<p><b>T class of each CAN copy</b> from its own genomic sequence (the lab's T+ definition: AATAAA, then a pol III terminator): window = last 60 nt of the sear hit + the 50-nt 3' flank; T+strong = an AATAAA followed within 40 nt by ≥ 4 T; T+weak = by TCTTT/TTT only; rudimentary = by TCTT only; PAS_noterm = AATAAA without terminator; noPAS = no AATAAA (ATTAAA noted). All 930,097 CAN copies found by sear (github Toki-bio/sear2k) in the dog genome GCF_011100685.1. From <code>data/can_tclass_v2.txt</code> (scripts 29-32).</p>
<div class="tw"><table><thead><tr><th>Copies</th><th>n</th><th>T+ strong</th><th>T+ weak</th><th>Rudimentary TCTT</th><th>AATAAA, no terminator</th><th>No AATAAA</th><th>Only ATTAAA</th></tr></thead><tbody>{''.join(tcr)}</tbody></table></div>
<p>Proven polyadenylated CAN copies are mostly T+ (strong T+ twice as frequent as in the genome), but not only. The within-family comparison is weak here because this library is oligo(dT)-primed: every captured molecule had some A-stretch, so "not proven" mostly means "tail not measurably longer than the primer", not "not polyadenylated". A clean T+/T- test needs a library that does not select poly(A) (like PAIso-seq2), which does not exist for dog.</p></section>""")

# ---- CAN replication over all dog runs of PRJEB88593 (script 37_can_replication_table.sh) ----
cr = [l.split("\t") for l in open(os.path.join(d, "data", "can_replication.tsv"), encoding="utf-8").read().splitlines()[1:] if l.strip()]
def pc(x):
    return "" if x == "NA" else f"{100*float(x):.0f} %"
def ni(x):
    return "" if x == "NA" else f"{int(x):,}"
crr = "".join(f"<tr><td>{esc(r[0])}</td><td>{esc(r[1].replace('Canis lupus familiaris ', ''))}</td><td>{int(r[2]):,}</td><td>{ni(r[3])}</td><td>{pc(r[4])}</td><td>{pc(r[5])}</td><td>{ni(r[6])}</td><td>{pc(r[7])}</td><td>{pc(r[8])}</td></tr>"
              for r in cr if r[0].startswith("ERR148573"))
H.append(f"""<section class="answer prose"><h2>CAN: the same result in all eight dog runs, none in human cells</h2>
<p>All eight dog cell-line runs of PRJEB88593 (nanopore cDNA; CFA = dog, HSA = human cell lines of the same study) went through the same chain: screen, whole molecules, unique placement, added tail with read A-run ≥ 35, subfamily (best of the lab's Can_a1/a2/b1/b2 consensuses) and T class of each copy (rule above). The two human lines are the negative control: CAN does not exist in the human genome. Proven copies of different runs overlap (one genome) and are not pooled. "Genome T+" is the share in 5,000 random CAN copies. From <code>data/can_replication.tsv</code> (scripts 34_can_subfam.sh, 36_can_runs.sbatch, 37_can_replication_table.sh).</p>
<div class="tw"><table><thead><tr><th>Run</th><th>Sample</th><th>Whole molecules with poly(A)</th><th>Proven copies</th><th>Can_b1 among proven</th><th>T+ among proven</th><th>Placed, not added</th><th>T+ among those</th><th>Genome T+</th></tr></thead><tbody>{crr}</tbody></table></div>
<p>Every dog run has whole polyadenylated CAN molecules, the proven copies are mostly Can_b1 (75-91 %; 51 % of genome copies) and mostly T+ (77-91 % against 59 %). The human lines have none.</p></section>""")

# ---- Pan2 zygote test (PAIso-seq2, GSE308206 / SRR35421559; scripts 41-44) ----
mc = {}
for l in open(os.path.join(d, "data", "merged_counts.txt"), encoding="utf-8").read().splitlines():
    f = l.split()
    if f and f[0] == "tailed_molecules": mc[f[1]] = int(f[4])
pv = {}; pt = {}
sec = 0
for l in open(os.path.join(d, "data", "b2_summary_v2.txt"), encoding="utf-8").read().splitlines():
    if l.startswith("=="): sec += 1; continue
    f = l.split("\t")
    if sec == 1 and len(f) == 4: pv[(f[0], f[1])] = int(f[2])
    if sec == 2 and len(f) == 5: pt[f[0]] = f[1:]
PS = [("WT_PN3_1", "wild type 1"), ("WT_PN3_2", "wild type 2"), ("KO_PN3_1", "Pan2 knockout 1"), ("KO_PN3_2", "Pan2 knockout 2")]
p2r = "".join(f"<tr><td>{lab}</td><td>{mc[s]}</td><td>{int(pt[s][0]):,}</td><td>{pt[s][2]} ({pt[s][1]}-{pt[s][3]})</td><td>{pv.get((s, 'noTail'), 0)}</td><td>{pv.get((s, 'noTail_ATtail'), 0)}</td></tr>" for s, lab in PS)
H.append(f"""<section class="prose"><h2>Zygotes without the deadenylase Pan2 (PAIso-seq2)</h2>
<p>PAIso-seq2 reads whole molecules and keeps RNAs without a poly(A) tail (the sample barcode follows the RNA end directly). Run SRR35421559 (GSE308206) holds mouse zygotes (PN3) of wild type and Pan2 knockout, two each; its late 2-cell samples share one barcode in the authors' sheet and are not used. Whole B2 molecules = B2 from position 1 to its end, then the tail, then the barcode; an (AAAT)n stretch between B2 and the A-run counts as B2 (same rule as for FLAM-seq). From <code>data/merged_counts.txt</code> and <code>data/b2_summary_v2.txt</code> (scripts 41_paiso2_segment.awk, 43_paiso2_b2.sbatch, 44_paiso2_b2_v2.sh).</p>
<div class="tw narrow"><table><thead><tr><th>Zygotes</th><th>Median tail, all tailed molecules (nt)</th><th>Whole B2 with poly(A)</th><th>B2 tail median (Q1-Q3, nt)</th><th>B2 ending without a tail</th><th>B2 ending in its genomic A/T stretch only</th></tr></thead><tbody>{p2r}</tbody></table></div>
<p>B2 tails are long in both genotypes and shorter in the knockout to about the same degree as all tails, so no B2-specific Pan2 effect is visible. Whole B2 molecules that end without a tail are almost absent, although this method would capture them. The authors' own per-gene table (GSM9240219_pA_length.xlsx) also puts the knockout lower (gene medians 15/16 vs 13/14 nt over 5,540 genes found in all four samples), so the sample labels are not swapped; why their values are much lower than the molecule medians here is not established.</p></section>""")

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
<div><dt>TLDR-seq</dt><dd>true length of diverse capped RNA sequencing</dd></div>
<div><dt>m7G cap</dt><dd>7-methylguanosine cap of pol II mRNAs</dd></div>
<div><dt>TMG cap</dt><dd>2,2,7-trimethylguanosine cap of U snRNAs</dd></div>
<div><dt>snRNA</dt><dd>small nuclear RNA</dd></div>
<div><dt>pol II</dt><dd>RNA polymerase II</dd></div>
</dl></section></main>""")
open(out, "w", encoding="utf-8", newline="\n").write("\n".join(H))
print("wrote", out)
