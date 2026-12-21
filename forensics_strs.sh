#!/bin/bash
# ============================================================
# STEP 0 — Modules and coordinate files
# ============================================================
module bcftools

# Required files in this directory:
#   str_flanks.tsv  — STR core ±500 bp (already expanded), 4 cols, no header
#   str_250kb.tsv   — STR core coordinates only,            4 cols, no header

# ============================================================
# STEP 1 — Download GRCh38 chromosome VCFs
# ============================================================
BASE="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/release/20190312_biallelic_SNV_and_INDEL"
SUFFIX="shapeit2_integrated_snvindels_v2a_27022019.GRCh38.phased.vcf.gz"
CHROMS="1 2 3 4 5 7 8 10 11 12 13 16 18 19 21 22"

if [ ! -f urls_needed.txt ]; then
  > urls_needed.txt
  for n in $CHROMS; do
    echo "${BASE}/ALL.chr${n}.${SUFFIX}"     >> urls_needed.txt
    echo "${BASE}/ALL.chr${n}.${SUFFIX}.tbi" >> urls_needed.txt
  done
fi

missing=0
for n in $CHROMS; do
  f="ALL.chr${n}.${SUFFIX}"
  if [ ! -f "$f" ] || [ ! -f "${f}.tbi" ]; then
    echo "MISSING: $f or ${f}.tbi"
    missing=1
  fi
done

if [ "$missing" -eq 1 ]; then
  wget --input-file=urls_needed.txt --continue --no-clobber \
       --tries=3 --timeout=60 --output-file=download.log
fi

# ============================================================
# STEP 2 — Sample panel and per-population sample lists
# ============================================================
PANEL="integrated_call_samples_v3.20130502.ALL.panel"
[ -f "$PANEL" ] || wget "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/${PANEL}"
[ -s "$PANEL" ] || { echo "Panel download failed" >&2; exit 1; }

POPS="YRI ESN GWD MSL LWK ACB ASW"
for pop in $POPS; do
  awk -v p=$pop '$2==p {print $1}' "$PANEL" > ${pop}.samples.txt
done
awk '$3!="AFR" {print $1}' "$PANEL" > nonafrican.samples.txt

# ============================================================
# STEP 3 — ±500 bp forensic-flanking extraction
# ============================================================
mkdir -p 500bp_analysis

while IFS=$'\t' read -r name chrom start end; do
  [[ "$name" == "name" || -z "$name" ]] && continue
  vcf="ALL.chr${chrom}.${SUFFIX}"
  [ -f "$vcf" ] || { echo "MISSING: $vcf — skipping $name" >&2; continue; }
  bcftools view -r ${chrom}:${start}-${end} "$vcf" \
    -Oz -o 500bp_analysis/${name}_flank500.vcf.gz
  bcftools index -t 500bp_analysis/${name}_flank500.vcf.gz
  n=$(bcftools view -H 500bp_analysis/${name}_flank500.vcf.gz | wc -l)
  echo "done: $name ($n records)"
done < str_flanks.tsv

if [ -z "$(ls -A 500bp_analysis/*_flank500.vcf.gz 2>/dev/null)" ]; then
  echo "ERROR: no flank500 files produced — aborting" >&2
  exit 1
fi

# ============================================================
# STEP 4 — ±500 bp per-population AF
# ============================================================
for vcf in 500bp_analysis/*_flank500.vcf.gz; do
  locus="$(basename "${vcf%_flank500.vcf.gz}")"
  echo "=== $locus ==="
  for pop in $POPS; do
    bcftools view -S ${pop}.samples.txt "$vcf" \
      -Oz -o 500bp_analysis/${locus}_${pop}.vcf.gz
    bcftools index -t 500bp_analysis/${locus}_${pop}.vcf.gz
    bcftools +fill-tags 500bp_analysis/${locus}_${pop}.vcf.gz -- -t AF \
      | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF\n' \
      > 500bp_analysis/${locus}_${pop}.af.tsv
    rm -f 500bp_analysis/${locus}_${pop}.vcf.gz 500bp_analysis/${locus}_${pop}.vcf.gz.tbi
  done
done

# ============================================================
# STEP 5 — Merge ±500 bp per-population AF files
# ============================================================
printf "Locus\tPopulation\tCHROM\tPOS\trsID\tREF\tALT\tAF\n" \
  > 500bp_analysis/merged_af.tsv
for vcf in 500bp_analysis/*_flank500.vcf.gz; do
  locus="$(basename "${vcf%_flank500.vcf.gz}")"
  for pop in $POPS; do
    f="500bp_analysis/${locus}_${pop}.af.tsv"
    [ -f "$f" ] || continue
    awk -v loc="$locus" -v pop="$pop" 'BEGIN{OFS="\t"}{print loc, pop, $0}' "$f" \
      >> 500bp_analysis/merged_af.tsv
  done
done

# ============================================================
# STEP 6 — ±500 bp SNP-only subset
# ============================================================
printf "Locus\tPopulation\tCHROM\tPOS\trsID\tREF\tALT\tAF\n" \
  > 500bp_analysis/merged_af_snps.tsv
awk -F'\t' 'length($6)==1 && length($7)==1' 500bp_analysis/merged_af.tsv \
  >> 500bp_analysis/merged_af_snps.tsv

# ============================================================
# STEP 7 — ±500 bp African summary
# ============================================================
awk -F'\t' 'BEGIN{OFS="\t";
  print "Locus","CHROM","POS","rsID","REF","ALT","max_AF","max_pop","min_AF","range_AF"}
NR==1 { next }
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
}' 500bp_analysis/merged_af_snps.tsv > 500bp_analysis/afr_summary_snps.tsv

awk -F'\t' 'NR==1 || $7>=0.05' 500bp_analysis/afr_summary_snps.tsv \
  > 500bp_analysis/afr_common_snps.tsv

awk -F'\t' 'NR==1 || ($7>=0.05 && $10>=0.05)' 500bp_analysis/afr_summary_snps.tsv \
  > 500bp_analysis/afr_differentiated_snps.tsv

# ============================================================
# STEP 8 — ±250 kb phenotype/LD extraction
# ============================================================
mkdir -p 250kb_analysis

while IFS=$'\t' read -r name chrom start end; do
  [[ "$name" == "name" || -z "$name" ]] && continue
  vcf="ALL.chr${chrom}.${SUFFIX}"
  [ -f "$vcf" ] || { echo "MISSING: $vcf — skipping $name" >&2; continue; }
  bcftools view -r ${chrom}:${start}-${end} "$vcf" \
    -Oz -o 250kb_analysis/${name}_flank250kb.vcf.gz
  bcftools index -t 250kb_analysis/${name}_flank250kb.vcf.gz
  n=$(bcftools view -H 250kb_analysis/${name}_flank250kb.vcf.gz | wc -l)
  echo "done: $name ($n records)"
done < str_250kb.tsv

if [ -z "$(ls -A 250kb_analysis/*_flank250kb.vcf.gz 2>/dev/null)" ]; then
  echo "ERROR: no flank250kb files produced — aborting" >&2
  exit 1
fi

# ============================================================
# STEP 9 — ±250 kb per-population AF
# ============================================================
for vcf in 250kb_analysis/*_flank250kb.vcf.gz; do
  locus="$(basename "${vcf%_flank250kb.vcf.gz}")"
  echo "=== $locus ==="
  for pop in $POPS; do
    bcftools view -S ${pop}.samples.txt "$vcf" \
      -Oz -o 250kb_analysis/${locus}_${pop}.vcf.gz
    bcftools index -t 250kb_analysis/${locus}_${pop}.vcf.gz
    bcftools +fill-tags 250kb_analysis/${locus}_${pop}.vcf.gz -- -t AF \
      | bcftools query -f '%CHROM\t%POS\t%ID\t%REF\t%ALT\t%INFO/AF\n' \
      > 250kb_analysis/${locus}_${pop}.af.tsv
    rm -f 250kb_analysis/${locus}_${pop}.vcf.gz 250kb_analysis/${locus}_${pop}.vcf.gz.tbi
  done
done

# ============================================================
# STEP 10 — Merge ±250 kb per-population AF files
# ============================================================
printf "Locus\tPopulation\tCHROM\tPOS\trsID\tREF\tALT\tAF\n" \
  > 250kb_analysis/merged_250_af.tsv
for vcf in 250kb_analysis/*_flank250kb.vcf.gz; do
  locus="$(basename "${vcf%_flank250kb.vcf.gz}")"
  for pop in $POPS; do
    f="250kb_analysis/${locus}_${pop}.af.tsv"
    [ -f "$f" ] || continue
    awk -v loc="$locus" -v pop="$pop" 'BEGIN{OFS="\t"}{print loc, pop, $0}' "$f" \
      >> 250kb_analysis/merged_250_af.tsv
  done
done

# ============================================================
# STEP 11 — ±250 kb SNP-only subset
# ============================================================
printf "Locus\tPopulation\tCHROM\tPOS\trsID\tREF\tALT\tAF\n" \
  > 250kb_analysis/merged_250_af_snps.tsv
awk -F'\t' 'length($6)==1 && length($7)==1' 250kb_analysis/merged_250_af.tsv \
  >> 250kb_analysis/merged_250_af_snps.tsv

# ============================================================
# STEP 12 — ±250 kb African summary + screens
# ============================================================
awk -F'\t' 'BEGIN{OFS="\t";
  print "Locus","CHROM","POS","rsID","REF","ALT","max_AF","max_pop","min_AF","range_AF"}
NR==1 { next }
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
}' 250kb_analysis/merged_250_af_snps.tsv > 250kb_analysis/afr_summary_250_snps.tsv

awk -F'\t' 'NR==1 || $7>=0.05' 250kb_analysis/afr_summary_250_snps.tsv \
  > 250kb_analysis/afr_common_250_snps.tsv

awk -F'\t' 'NR==1 || ($7>=0.05 && $10>=0.05)' 250kb_analysis/afr_summary_250_snps.tsv \
  > 250kb_analysis/afr_differentiated_250_snps.tsv

echo "All steps complete."