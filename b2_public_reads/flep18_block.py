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
<p>Counts per B2 copy: whole molecules placed and assigned to one library copy (all 3' outcomes), per run (<code>data/flep_expr_totals.tsv</code>, script 130). As in the 2025 B2 paper, each run was scaled to the run with the fewest reads and a copy counts as transcribed in a tissue at ≥ T scaled molecules (both replicates summed). From <code>data/flep_expr_de_paper_style.tsv</code> (script 131):</p>
<div class="tw"><table><thead><tr><th>Tissue</th><th>Copies, T ≥ 1</th><th>T ≥ 3</th><th>T ≥ 11</th><th>T ≥ 11, in this tissue only</th></tr></thead><tbody>{prow}</tbody></table></div>
<p>How much of "transcribed in one tissue only" is noise: the same threshold comparison was run on two libraries at a time, the two replicates of one tissue against two different tissues (replicate 1 vs replicate 1, replicate 2 vs replicate 2). Median share of transcribed copies seen in only one of the two libraries, from <code>data/flep_expr_de_venn_pairs.tsv</code>:</p>
<div class="tw narrow"><table><thead><tr><th>Pair</th><th>T ≥ 1</th><th>T ≥ 3</th><th>T ≥ 5</th><th>T ≥ 11</th><th>Pairs</th></tr></thead><tbody>{vrow}</tbody></table></div>
<p>Replicates of the same tissue already disagree on about half of their transcribed copies, so a single library cannot show which copies are tissue-specific; the difference between the two rows is the tissue signal. Copy by copy, two tests were run for each of the {len(ag)} tissue pairs on the {int(ag[0][ai['tested']]):,} copies with ≥ 5 molecules over all runs: DESeq2 with size factors fixed from the total reads of each run, and a strict check (both replicates of one tissue above both of the other after scaling by reads, a binomial test of the pooled counts, Benjamini-Hochberg &lt; 0.05, and ≥ 10 molecules in the pair). DESeq2 called {asum('deseq2'):,} copy differences, the strict check {asum('strict'):,}; {asum('both_same_direction'):,} of the DESeq2 calls are strict calls in the same direction, {asum('deseq2_only')} are DESeq2-only and {asum('opposite')} go the opposite way (<code>data/flep_expr_de_agreement.tsv</code>). With two replicates DESeq2 is the more cautious test here. The 2025 paper's own counting (MAPQ ≥ 25, ≥ 100 aligned bases, reads merged per copy with bedtools merge -d -20) applied to the same whole molecules gives per-copy counts with Spearman correlation {min(sp):.2f}-{max(sp):.2f} with ours per run (<code>data/flep_paperway_compare.tsv</code>, scripts 132, 133); applied to all reads of these total-RNA libraries it does not work, because long reads of pol II RNAs span several copies and merge into one cluster.</p></section>""")
