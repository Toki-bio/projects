#!/bin/bash
# Position of the terminator (copy body vs 3' flank) and flank-swap controls for the T class of SINE loci.
# Input: <OUT>/copies_tclass.tsv from tclass_run.sh (window = last 60 nt of the copy + 50 nt 3' flank, element orientation).
# Only full 110-nt windows are used. Rule = 32_can_tclass_v2.sh (every AATAAA, 40 nt downstream: TTTT strong; TCTTT|TTT weak).
# Controls (3 replicates, seeds 1-3): the copy's own last 60 nt joined to
#   (a) the 50-nt 3' flank of a random copy of a DIFFERENT subfamily of the same run,
#   (b) a random 50-nt genome window (bedtools random, forward strand, windows with N dropped).
# usage (inside the image): tclass_swap.sh <RUN_DIR> <OUT_DIR>
set -euo pipefail
RUN="$1"; OUT="$2"; G="$RUN/genome.clean.fa"
for s in 1 2 3; do
  bedtools random -l 50 -n 200000 -seed $s -g "$G.fai" | bedtools getfasta -fi "$G" -bed - -s -tab \
    | awk -F'\t' '{w=toupper($2); if(length(w)==50 && w !~ /N/) print w}' > "$OUT/rnd50_seed$s.txt"
done
awk -F'\t' -v OUT="$OUT" '
function cls(w,   best,tmp,off,k,pos,aft,r){ best=0; tmp=w; off=0; TP=0; TL=0; PP=0
  while((k=index(tmp,"AATAAA"))>0){ pos=off+k; aft=substr(w,pos+6,40); r=1
    if(aft ~ /TTTT/) r=4; else if(aft ~ /TCTTT|TTT/) r=3; else if(aft ~ /TCTT/) r=2
    if(r>best){ best=r; PP=pos
      if(r==4){ TP=pos+6+index(aft,"TTTT")-1; TL=4 } else if(r==3){ match(aft,/TCTTT|TTT/); TP=pos+6+RSTART-1; TL=RLENGTH } else { TP=0; TL=0 } }
    off=pos; tmp=substr(w,pos+1) }
  return best }
function where(p,l){ return (p+l-1<=60) ? "body" : (p>60 ? "flank" : "span") }
FILENAME ~ /rnd50_seed/ { split(FILENAME,a,"seed"); sd=a[2]+0; R[sd,++nr[sd]]=$0; next }
length($5)==110 { n++; sf[n]=$2; B[n]=substr($5,1,60); F[n]=substr($5,61,50); fams[$2]++; OC[n]=$3 }
END{
  for(i=1;i<=n;i++){ f=sf[i]; b=cls(B[i] F[i]); tot[f]++; nm=(b==4)?"T+strong":(b==3)?"T+weak":""; if((OC[i]=="T+strong"||OC[i]=="T+weak"||nm!="") && OC[i]!=nm) mism++
    if(b==4){ os[f]++ } if(b>=3){ osw[f]++; loc[f, where(TP,TL)]++; ploc[f, (PP+5<=60)?"body":(PP>60?"flank":"span")]++ } }
  for(sd=1; sd<=3; sd++){ srand(sd)
    for(i=1;i<=n;i++){ f=sf[i]
      do { j=int(rand()*n)+1 } while(sf[j]==f && length(fams)>1)
      b=cls(B[i] F[j]); if(b==4) cs[f,sd]++; if(b>=3) csw[f,sd]++
      k=int(rand()*nr[sd])+1; b=cls(B[i] R[sd,k]); if(b==4) gs[f,sd]++; if(b>=3) gsw[f,sd]++ } }
  print "subfamily\tn_full110\tobs_strong\tobs_strong_or_weak\tswapOtherFam_strong_r1/r2/r3\tswapOtherFam_sw_r1/r2/r3\trandomGenome_strong_r1/r2/r3\trandomGenome_sw_r1/r2/r3\tterm_in_body\tterm_spanning\tterm_in_flank\tPAS_in_body\tPAS_spanning\tPAS_in_flank" > OUT "/tclass_swap_control.tsv"
  close(OUT "/tclass_swap_control.tsv"); print "OBS_RECHECK mismatches_vs_tclass_run=" mism+0 > "/dev/stderr"
  for(f in tot){ t=tot[f]
    printf "%s\t%d\t%.3f\t%.3f\t%.3f/%.3f/%.3f\t%.3f/%.3f/%.3f\t%.3f/%.3f/%.3f\t%.3f/%.3f/%.3f\t%d\t%d\t%d\t%d\t%d\t%d\n", f, t, os[f]/t, osw[f]/t,
      cs[f,1]/t, cs[f,2]/t, cs[f,3]/t, csw[f,1]/t, csw[f,2]/t, csw[f,3]/t, gs[f,1]/t, gs[f,2]/t, gs[f,3]/t, gsw[f,1]/t, gsw[f,2]/t, gsw[f,3]/t,
      loc[f,"body"], loc[f,"span"], loc[f,"flank"], ploc[f,"body"], ploc[f,"span"], ploc[f,"flank"] | "sort -t\"\t\" -k2,2nr >> " OUT "/tclass_swap_control.tsv" }
}' "$OUT/rnd50_seed1.txt" "$OUT/rnd50_seed2.txt" "$OUT/rnd50_seed3.txt" "$OUT/copies_tclass.tsv"
rm -f "$OUT/rnd50_seed1.txt" "$OUT/rnd50_seed2.txt" "$OUT/rnd50_seed3.txt"
echo "done: $OUT/tclass_swap_control.tsv"
