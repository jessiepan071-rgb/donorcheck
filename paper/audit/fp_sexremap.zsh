# Remap the sex-locus candidate reads of every fingerprinted sample to full GRCh38 no-alt and count reads per X/Y gametolog and XIST
# (MAPQ >= 20, inside the gene body). Args: SRC_DIR (with <gsm>.sex.fq.gz) SEXGENES_TSV. Output $OUT_DIR/sex_counts.tsv (gsm locus n).
set -e
SRC=$1; GT=$2; M=/Users/vv/Documents/Bioinformatics/envs/bio-ngs/bin
for f in $SRC/*.sex.fq.gz; do g=${f:t:r:r:r}; gzip -cd $f | awk -v g=$g 'NR%4==1{print "@" g "|" substr($0,2); next}{print}'; done > $OUT_DIR/all_sex.fq
awk '{print $2"\t"$3-1"\t"$4"\t"$1}' $GT > $OUT_DIR/loci.bed
$M/minimap2 -t 14 -ax sr $HOME/refs/grch38_noalt.sr.mmi $OUT_DIR/all_sex.fq 2>/dev/null | $M/samtools view -F 2308 -q 20 -L $OUT_DIR/loci.bed - \
 | awk -v OFS='\t' 'BEGIN{while((getline l < "'$OUT_DIR/loci.bed'")>0){split(l,a,"\t");n++;c[n]=a[1];s[n]=a[2];e[n]=a[3];nm[n]=a[4]}}
   {split($1,q,"|"); for(i=1;i<=n;i++) if($3==c[i] && $4>s[i] && $4<=e[i]) {k[q[1]"\t"nm[i]]++; break}} END{for(x in k) print x,k[x]}' > $OUT_DIR/sex_counts.tsv
rm $OUT_DIR/all_sex.fq; wc -l $OUT_DIR/sex_counts.tsv
