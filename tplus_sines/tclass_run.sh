#!/bin/bash
# T class of every SINE locus (verdict SINE = assigned, flanks tested unique) of one SINEderella run.
# Rule exactly as C:\work\rodents\b2_public\scripts\32_can_tclass_v2.sh (2026-11-29):
#   window = last 60 nt of the copy + 50 nt 3' flank (110 nt, element orientation).
#   For EVERY AATAAA in the window look 40 nt downstream: T+strong if any is followed by >= 4 T (TTTT);
#   else T+weak if any by TCTTT/TTT; else T-rudimentary if any by TCTT; else PAS_noterm;
#   no AATAAA: noPAS_ATTAAA if ATTAAA is in the window, else noPAS.
# Copy coordinates: the copy name chrom:start-end(strand) of loci_verdict.tsv, start 0-based (BED); checked at the end
# against the copy sequences of assigned.fasta (COORD_CHECK must say differ=0).
# usage (inside the SINEderella image): tclass_run.sh <RUN_DIR> <OUT_DIR>
set -euo pipefail
RUN="$1"; OUT="$2"; mkdir -p "$OUT"
S2="$RUN/step2/step2_output"
V="$S2/loci_verdict.tsv"; G="$RUN/genome.clean.fa"
[[ -s "$V" && -s "$G" ]] || { echo "missing $V or $G" >&2; exit 1; }
[[ -s "$G.fai" ]] || samtools faidx "$G"
# parse "chrom:start-end(strand)" -> c s e st   (chrom may contain ':'; the last ':' before digits-digits( is used)
PARSE='function parse(n,   m){ m=match(n,/:[0-9]+-[0-9]+\([^()]*\)$/); if(!m) return 0
   C=substr(n,1,RSTART-1); r=substr(n,RSTART+1); p=index(r,"-"); q=index(r,"(")
   S=substr(r,1,p-1)+0; E=substr(r,p+1,q-p-1)+0; ST=substr(r,q+1); sub(/\)$/,"",ST); return 1 }'
# 1) windows for SINE loci; strand + or - only (others counted in skipped_strand.tsv)
awk -F'\t' "$PARSE"'
  NR==FNR{len[$1]=$2; next}
  FNR==1{next}
  $4=="SINE"{ n=$1; sf=$2; if(!parse(n)){bad++; next}
    if(ST!="+" && ST!="-"){ amb[sf]++; next }
    if(ST=="+"){ ws=E-60; we=E+50 } else { ws=S-50; we=S+60 }
    if(ws<0) ws=0; if(we>len[C]) we=len[C]
    print C "\t" ws "\t" we "\t" n "|" sf "\t0\t" ST }
  END{ for(k in amb) print k "\t" amb[k] > "/dev/stderr"; if(bad) print "unparsed\t" bad > "/dev/stderr" }' "$G.fai" "$V" \
  > "$OUT/windows.bed" 2> "$OUT/skipped_strand.tsv"
bedtools getfasta -fi "$G" -bed "$OUT/windows.bed" -s -nameOnly -tab > "$OUT/windows.tab"
# 2) class per copy (the awk of 32_can_tclass_v2.sh, applied to the 110-nt window)
awk -F'\t' '{ h=$1; sub(/\([+-]\)$/,"",h); w=toupper($2)   # getfasta -s -nameOnly appends "(strand)"
   best=0; tmp=w; off=0
   while((k=index(tmp,"AATAAA"))>0){ pos=off+k; aft=substr(w,pos+6,40); r=1; if(aft ~ /TTTT/) r=4; else if(aft ~ /TCTTT|TTT/) r=3; else if(aft ~ /TCTT/) r=2; if(r>best) best=r; off=pos; tmp=substr(w,pos+1) }
   if(index(w,"AATAAA")){ cls=(best==4)?"T+strong":(best==3)?"T+weak":(best==2)?"T-rudimentary":"PAS_noterm" } else cls=(index(w,"ATTAAA")?"noPAS_ATTAAA":"noPAS")
   n=split(h,p,"|"); sf=p[n]; print h "\t" sf "\t" cls "\t" length(w) "\t" w }' "$OUT/windows.tab" > "$OUT/copies_tclass.tsv"
# 3) per subfamily: assigned copies, SINE loci (verdict SINE), class counts among SINE loci
{
printf "subfamily\tassigned\tSINE_loci\tT+strong\tT+weak\tT-rudimentary\tPAS_noterm\tnoPAS_ATTAAA\tnoPAS\tshare_strong\tshare_strong_or_weak\n"
awk -F'\t' 'FILENAME==ARGV[1]{ if(FNR>1 && $3=="assigned") asg[$2]++; next }
  { sf=$2; n[sf]++; c[sf,$3]++ }
  END{ for(sf in n){ s=c[sf,"T+strong"]+0; wk=c[sf,"T+weak"]+0
      printf "%s\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%d\t%.3f\t%.3f\n", sf, asg[sf]+0, n[sf], s, wk, c[sf,"T-rudimentary"]+0, c[sf,"PAS_noterm"]+0, c[sf,"noPAS_ATTAAA"]+0, c[sf,"noPAS"]+0, s/n[sf], (s+wk)/n[sf] } }' \
  "$V" "$OUT/copies_tclass.tsv" | sort -t$'\t' -k1,1
} > "$OUT/tclass_by_subfamily.tsv"
# 4) coordinate check: element sequence from the name coordinates vs assigned.fasta, first 50 SINE copies of each strand
awk -F'\t' 'NR>1 && $4=="SINE" && $1 ~ /\(\+\)$/ && k<50 {print $1; k++} NR>1 && $4=="SINE" && $1 ~ /\(-\)$/ && j<50 {print $1; j++}' "$V" > "$OUT/chk.names"
awk 'NR==FNR{w[$1]=1; next} /^>/{h=substr($1,2); sub(/\|.*$/,"",h); p=(h in w) && !(h in done); if(p){ done[h]=1; print ">" h }; next} p{print}' "$OUT/chk.names" "$S2/assigned.fasta" \
  | awk '/^>/{if(h!="")print h "\t" s; h=substr($0,2); s=""; next}{s=s toupper($0)} END{if(h!="")print h "\t" s}' > "$OUT/chk.assigned.tab"
awk -F'\t' "$PARSE"'{ if(parse($1)) print C "\t" S "\t" E "\t" $1 "\t0\t" ST }' "$OUT/chk.assigned.tab" > "$OUT/chk.bed"
bedtools getfasta -fi "$G" -bed "$OUT/chk.bed" -s -nameOnly -tab | awk -F'\t' 'NR==FNR{k=$1; sub(/\([+-]\)$/,"",k); g[k]=toupper($2); next}
  { if(g[$1]==$2) ok++; else bad++ } END{printf "COORD_CHECK equal=%d differ=%d\n", ok, bad}' - "$OUT/chk.assigned.tab" | tee "$OUT/coord_check.txt"
echo "done: $OUT/tclass_by_subfamily.tsv"
