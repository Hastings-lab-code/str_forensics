#!/bin/bash
ftp://ftp.1000genomes.ebi.ac.uk/vol1/ftp/
https://www.internationalgenome.org/category/vcf/

#Step 1 List the STR from STRBase
#Step 2 -----------------------------Download the vcf files-------------------------------------#
#GRCh37
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr5.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/ALL.chr13.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz.tbi

#########DOWNLOAD THE VCF FILES###############GRCh38
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr10.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL/ALL.chr10.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz.tbi

BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL"
SUFFIX="shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"

> urls_needed.txt
for n in 1 2 3 4 5 7 8 10 11 12 13 16 18 19 21 22; do
  echo "${BASE}/ALL.chr${n}.${SUFFIX}"     >> urls_needed.txt
  echo "${BASE}/ALL.chr${n}.${SUFFIX}.tbi" >> urls_needed.txt
done

wc -l urls_needed.txt      # should be 30
head -n 4 urls_needed.txt  # spot-check
#Actual downloading
wget --input-file=urls_needed.txt \
     --continue \
     --no-clobber \
     --tries=3 \
     --timeout=60 \
     --background \
     --output-file=download.log

#Step 3 Extract Variants Within ±500 bp of Each STR
#Example: bcftools view -r 1:230769116-230770183 ALL.chr1.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz -Oz -o D1S1656_flank2.vcf.gz
#Create a table str_flanks.tsv
#Extract
while IFS=$'\t' read -r name chrom start end; do
  vcf="ALL.chr${chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
  if [ ! -f "$vcf" ]; then
    echo "MISSING: $vcf — skipping $name" >&2
    continue
  fi
  bcftools view -r ${chrom}:${start}-${end} "$vcf" -Oz -o ${name}_flank500.vcf.gz
  bcftools index -t ${name}_flank500.vcf.gz
  echo "done: $name"
done < str_flanks.tsv

#Step 4 -----------------------------Calculate African Population Allele Frequencies--------------#
#Download the sample population panel
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel
#Build per population sample list
for pop in YRI ESN GWD MSL LWK ACB ASW; do
  awk -v p=$pop '$2==p {print $1}' integrated_call_samples_v3.20130502.ALL.panel > ${pop}.samples.txt
done

#Subset samples from your GRCh38 VCF and calculate AF
POPS="YRI ESN GWD MSL LWK ACB ASW"

for vcf in *_flank500.vcf.gz; do
  locus="${vcf%_flank500.vcf.gz}"
  echo "=== $locus ==="

  for pop in $POPS; do
    bcftools view -S ${pop}.samples.txt "$vcf" -Oz -o ${locus}_${pop}.vcf.gz
    bcftools index -t ${locus}_${pop}.vcf.gz
    bcftools +fill-tags ${locus}_${pop}.vcf.gz -- -t AF \
      | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF\n' \
      > ${locus}_${pop}.af.tsv
    rm -f ${locus}_${pop}.vcf.gz ${locus}_${pop}.vcf.gz.tbi
  done
done

echo "Done."
#Merge
> merged_af.tsv
for vcf in *_flank500.vcf.gz; do
  locus="${vcf%_flank500.vcf.gz}"
  for pop in $POPS; do
    f="${locus}_${pop}.af.tsv"
    [ -f "$f" ] || continue
    awk -v loc="$locus" -v pop="$pop" 'BEGIN{OFS="\t"}
      {print loc, pop, $0}' "$f" >> merged_af.tsv
  done
done
#Another merged file
awk -F'\t' '
BEGIN {
  OFS="\t";
  pops="YRI ESN GWD MSL LWK ACB ASW";
  n=split(pops, P, " ");
  print "Locus","CHROM","POS","REF","ALT","rsID", pops;
}
{
  key = $1 SUBSEP $3 SUBSEP $4 SUBSEP $6 SUBSEP $7 SUBSEP $5;
  if (!(key in seen)) { seen[key]=1; order[++k]=key; }
  af[key, $2] = $8;
}
END {
  for (i=1; i<=k; i++) {
    split(order[i], f, SUBSEP);
    printf "%s\t%s\t%s\t%s\t%s\t%s", f[1], f[2], f[3], f[4], f[5], f[6];
    for (j=1; j<=n; j++) {
      printf "\t%s", ((order[i], P[j]) in af ? af[order[i], P[j]] : "");
    }
    printf "\n";
  }
}' merged_af.tsv > merged_af_wide.tsv

head -n 3 merged_af_wide.tsv
#-------------------------------------------------------
#Compute the non-African comparison AF
awk '$3!="AFR" {print $1}' integrated_call_samples_v3.20130502.ALL.panel > nonafrican.samples.txt
wc -l nonafrican.samples.txt

for vcf in *_flank500.vcf.gz; do
  locus="${vcf%_flank500.vcf.gz}"
  bcftools view -S nonafrican.samples.txt "$vcf" -Oz -o ${locus}_nonAFR.vcf.gz
  bcftools index -t ${locus}_nonAFR.vcf.gz
  bcftools +fill-tags ${locus}_nonAFR.vcf.gz -- -t AF \
    | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF\n' \
    > ${locus}_nonAFR.af.tsv
  rm -f ${locus}_nonAFR.vcf.gz ${locus}_nonAFR.vcf.gz.tbi
done

> merged_nonafr.tsv
printf "Locus\tCHROM\tPOS\trsID\tREF\tALT\tAF\n" > merged_nonafr.tsv
for f in *_nonAFR.af.tsv; do
  locus="${f%_nonAFR.af.tsv}"
  awk -v l="$locus" 'BEGIN{OFS="\t"}{print l, $1, $2, $3, $4, $5, $6}' "$f" >> merged_nonafr.tsv
done
wc -l merged_nonafr.tsv

#Screen
# Key fields in merged_af.tsv: 1=Locus 3=CHROM 4=POS 5=rsID 6=REF 7=ALT 8=AF
# Key fields in merged_nonafr.tsv: 1=Locus 2=CHROM 3=POS 5=rsID 6=REF 7=ALT

awk -F'\t' 'BEGIN{OFS="\t"; print "Locus","CHROM","POS","rsID","REF","ALT","max_AFR","max_pops","nonAFR","dAF"}
NR==FNR {
  # merged_nonafr.tsv first
  key=$1 SUBSEP $2 SUBSEP $3 SUBSEP $6 SUBSEP $7;
  non[key]=$7+0;
  next;
}
{
  # merged_af.tsv second
  key=$1 SUBSEP $3 SUBSEP $4 SUBSEP $6 SUBSEP $7;
  af=$8+0;
  if (!(key in maxaf) || af > maxaf[key]) {
    maxaf[key]=af;
    maxpop[key]=$2;
  }
  if (!(key in seen)) { seen[key]=1; order[++k]=key; info[key]=$1"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7 }
}
END {
  for (i=1;i<=k;i++) {
    kk=order[i];
    m = (kk in maxaf ? maxaf[kk] : 0);
    p = (kk in maxpop ? maxpop[kk] : "");
    n = (kk in non ? non[kk] : "");
    d = (n!="" ? m - n : "");
    printf "%s\t%.4f\t%s\t%s\t%s\n", info[kk], m, p, (n==""?"":sprintf("%.4f",n)), (d==""?"":sprintf("%.4f",d));
  }
}' merged_nonafr.tsv merged_af.tsv > afr_screen.tsv

# Apply the criterion: max African AF >= 0.05 and nonAFR < 0.01
awk -F'\t' 'NR==1 || ($7>=0.05 && $9<0.01)' afr_screen.tsv > afr_enriched_candidates.tsv
wc -l afr_enriched_candidates.tsv
head -n 10 afr_enriched_candidates.tsv

#------------------------------------------------------

#Filter merged_af.tsv to SNPs only
awk -F'\t' 'NR==1 || (length($6)==1 && length($7)==1)' merged_af.tsv \
  > merged_af_snps.tsv
wc -l merged_af_snps.tsv
#filter the individual per-population to snps only

####Phenotype/LD Region 250 kb
#Build a +/-250kb coordinate table
cat > str_250kb.tsv << 'EOF'
D1S1656	1	230769616	230769683
TPOX	2	1489653	1489684
D2S441	2	68011947	68011994
D2S1338	2	218014859	218014950
D3S1358	3	45540739	45540802
FGA	4	154587736	154587823
CSF1PO	5	150076324	150076375
D5S818	5	123775556	123775599
D7S820	7	84160226	84160277
D8S1179	8	124894865	124894916
D10S1248	10	129294244	129294295
TH01	11	2171088	2171115
VWA	12	5983977	5984044
D12S391	12	12297020	12297095
D13S317	13	82148025	82148068
D16S539	16	86352702	86352745
D18S51	18	63281667	63281738
D19S433	19	29926235	29926298
D21S11	21	19181973	19182099
D22S1045	22	37140287	37140337
EOF


#Extract from 250kb window
while IFS=$'\t' read -r name chrom start end; do
  vcf="ALL.chr${chrom}.shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
  if [ ! -f "$vcf" ]; then
    echo "MISSING: $vcf — skipping $name" >&2
    continue
  fi
  bcftools view -r ${chrom}:${start}-${end} "$vcf" -Oz -o ${name}_flank250kb.vcf.gz
  bcftools index -t ${name}_flank250kb.vcf.gz
  echo "done: $name"
done < str_250kb.tsv

#Subset samples from your GRCh38 VCF and calculate AF
#the .txt files were already produced
POPS="YRI ESN GWD MSL LWK ACB ASW"

for vcf in *_flank250kb.vcf.gz; do
  locus="${vcf%_flank250kb.vcf.gz}"
  echo "=== $locus ==="

  for pop in $POPS; do
    bcftools view -S ${pop}.samples.txt "$vcf" -Oz -o ${locus}_${pop}.vcf.gz
    bcftools index -t ${locus}_${pop}.vcf.gz
    bcftools +fill-tags ${locus}_${pop}.vcf.gz -- -t AF \
      | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF\n' \
      > ${locus}_${pop}.af.tsv
    rm -f ${locus}_${pop}.vcf.gz ${locus}_${pop}.vcf.gz.tbi
  done
done

echo "Done."

#Merge
> merged_af.tsv
for vcf in *_flank250kb.vcf.gz; do
  locus="${vcf%_flank250kb.vcf.gz}"
  for pop in $POPS; do
    f="${locus}_${pop}.af.tsv"
    [ -f "$f" ] || continue
    awk -v loc="$locus" -v pop="$pop" 'BEGIN{OFS="\t"}
      {print loc, pop, $0}' "$f" >> merged_af.tsv
  done
done
#Another merged file
awk -F'\t' '
BEGIN {
  OFS="\t";
  pops="YRI ESN GWD MSL LWK ACB ASW";
  n=split(pops, P, " ");
  print "Locus","CHROM","POS","REF","ALT","rsID", pops;
}
{
  key = $1 SUBSEP $3 SUBSEP $4 SUBSEP $6 SUBSEP $7 SUBSEP $5;
  if (!(key in seen)) { seen[key]=1; order[++k]=key; }
  af[key, $2] = $8;
}
END {
  for (i=1; i<=k; i++) {
    split(order[i], f, SUBSEP);
    printf "%s\t%s\t%s\t%s\t%s\t%s", f[1], f[2], f[3], f[4], f[5], f[6];
    for (j=1; j<=n; j++) {
      printf "\t%s", ((order[i], P[j]) in af ? af[order[i], P[j]] : "");
    }
    printf "\n";
  }
}' merged_af.tsv > merged_af_wide.tsv

head -n 3 merged_af_wide.tsv

#Filter merged_af.tsv to SNPs only
awk -F'\t' 'NR==1 || (length($6)==1 && length($7)==1)' merged_af.tsv \
  > merged_af_snps.tsv
wc -l merged_af_snps.tsv

#Build african summery from snps only data
awk -F'\t' 'BEGIN{OFS="\t";
  print "Locus","CHROM","POS","rsID","REF","ALT","max_AF","max_pop","min_AF","range_AF"}
{
  key=$1 SUBSEP $3 SUBSEP $4 SUBSEP $6 SUBSEP $7;
  af=$8+0;
  if (!(key in seen)) {
    seen[key]=1; order[++k]=key;
    maxaf[key]=af; minaf[key]=af; maxpop[key]=$2;
    info[key]=$1"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7;
  } else {
    if (af>maxaf[key]) { maxaf[key]=af; maxpop[key]=$2 }
    if (af<minaf[key]) { minaf[key]=af }
  }
}
END {
  for (i=1;i<=k;i++) {
    kk=order[i];
    printf "%s\t%.4f\t%s\t%.4f\t%.4f\n",
      info[kk], maxaf[kk], maxpop[kk], minaf[kk], maxaf[kk]-minaf[kk];
  }
}' merged_af_snps.tsv > afr_summary_snps.tsv

wc -l afr_summary_snps.tsv
head -n 5 afr_summary_snps.tsv

##Apply the African-common screen on SNPs
# Common in at least one African population (AF >= 5%)
awk -F'\t' 'NR==1 || $7>=0.05' afr_summary_snps.tsv > afr_common_snps.tsv
wc -l afr_common_snps.tsv
head -n 10 afr_common_snps.tsv
# Differentiated between African populations
awk -F'\t' 'NR==1 || ($7>=0.05 && $10>=0.05)' afr_summary_snps.tsv \
  > afr_differentiated_snps.tsv
wc -l afr_differentiated_snps.tsv

#Build summery from snps_indel data
awk -F'\t' 'BEGIN{OFS="\t";
  print "Locus","CHROM","POS","rsID","REF","ALT","max_AF","max_pop","min_AF","range_AF"}
{
  key=$1 SUBSEP $3 SUBSEP $4 SUBSEP $6 SUBSEP $7;
  af=$8+0;
  if (!(key in seen)) {
    seen[key]=1; order[++k]=key;
    maxaf[key]=af; minaf[key]=af; maxpop[key]=$2;
    info[key]=$1"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7;
  } else {
    if (af>maxaf[key]) { maxaf[key]=af; maxpop[key]=$2 }
    if (af<minaf[key]) { minaf[key]=af }
  }
}
END {
  for (i=1;i<=k;i++) {
    kk=order[i];
    printf "%s\t%.4f\t%s\t%.4f\t%.4f\n",
      info[kk], maxaf[kk], maxpop[kk], minaf[kk], maxaf[kk]-minaf[kk];
  }
}' merged_af.tsv > afr_summary.tsv

wc -l afr_summary.tsv
head -n 5 afr_summary.tsv


# Common in at least one African population (AF >= 5%)-snp_indel
awk -F'\t' 'NR==1 || $7>=0.05' afr_summary.tsv > afr_common.tsv
wc -l afr_common.tsv
head -n 10 afr_common.tsv
# Differentiated between African populations-snp_indel
awk -F'\t' 'NR==1 || ($7>=0.05 && $10>=0.05)' afr_summary.tsv \
  > afr_differentiated.tsv
wc -l afr_differentiated.tsv


#Annotation
# Build a VEP input file: CHROM POS REF ALT
awk -F'\t' 'NR>1 {print $2"\t"$3"\t"$5"\t"$6}' afr_summary_snps.tsv > afr_summary_snps_vep_input.txt

{
  printf "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
  awk '{printf "%s\t%s\t.\t%s\t%s\t.\t.\t.\n", $1,$2,$3,$4}' afr_summary_snps_vep_input.txt
} > afr_summary_snps_vep_input.vcf