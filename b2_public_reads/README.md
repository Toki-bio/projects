# B2 SINE molecules in public mouse long reads

Alignments of read pieces containing the mouse B2 SINE, with the B2A consensus (177 nt) as the first row.

Source: PacBio FLAM-seq run SRR16904342 (GEO GSM5685060, "Mouse Brain Fractionation Nuclei Rep 1", BioProject PRJNA779378; Alles et al. 2023 iScience, https://doi.org/10.1016/j.isci.2022.105878). Public data.

Each file holds the first 15 reads (by read number) of one read class. Each piece runs from 45 nt before the B2 hit to 60 nt after it, turned to B2 sense, and is aligned with `mafft --localpair --maxiterate 1000`.

- 5' class: `TSO_at_B2start` = the template-switch oligo (AAGCAGTGGTATCAACGCAGAGTACATGGG) ends right before B2 position 1; `TSO_upstream` = oligo, then other sequence before the B2; `no_TSO` = no oligo in the 60 nt before the B2.
- 3' class: `polyA` = at least 80 % A in the 20 nt after the B2; `other` = anything else.

Work folder: monsoon:/scratch/sk4386/b2_public/longread/tso/ (scripts 07_tso_b2.sh, 09_class_aln.sh).
