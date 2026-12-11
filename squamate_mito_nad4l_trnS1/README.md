# Squamate mitogenomes: nad4l and trnS1 windows (2026-12-11)

Alignments of the same window cut from 30 squamate mitogenomes (S01-S30, closed from HiFi reads) and from 25 GenBank mitogenomes
used as references (R01-R25), to show that genes the annotator MITOS2 2.1.9 did not call are present.

| file | window | open in ViewAlign |
|---|---|---|
| `nad4l_windows_aln.fa` | last 30 bp of trnR to the first 400 bp of nad4 (nad4l lies between them) | [nad4l](https://toki-bio.github.io/MSA-viewer/?url=https%3A%2F%2Fraw.githubusercontent.com%2FToki-bio%2Fprojects%2Fmain%2Fsquamate_mito_nad4l_trnS1%2Fnad4l_windows_aln.fa) |
| `trnS1_windows_aln.fa` | last 20 bp of trnH to the first 20 bp of trnL1 (trnS1 lies between them) | [trnS1](https://toki-bio.github.io/MSA-viewer/?url=https%3A%2F%2Fraw.githubusercontent.com%2FToki-bio%2Fprojects%2Fmain%2Fsquamate_mito_nad4l_trnS1%2FtrnS1_windows_aln.fa) |

Names are codes (key not public). `_MISSED` = MITOS2 called no gene in this window; `_calledL2` = MITOS2 called this tRNA trnL2,
but its anticodon loop (CT-GCT-AA) is that of trnS1. Windows in gene direction; aligned with MAFFT 7.525 (--localpair --maxiterate 1000).

Result: in each mitogenome without a nad4l call, one reading frame of the window matches a reference nad4l protein at 78-89 %
amino-acid identity (MITOS2 started nad4 over it); the trnS1 windows without a call align with the called trnS1 of the others,
anticodon loop included.
