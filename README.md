<div align="center">

**Forensic single tandem repeats (STR) Pipeline**
</div>

A bash pipeline for identifying African-enriched SNPs flanking forensic STR loci using 1000 Genomes Project data.

**Overview** \
This pipeline extracts SNPs in two windows around forensic STR loci — ±500 bp (forensic-flanking) and ±250 kb (phenotype/LD context) — computes per-population allele frequencies, and screens for variants that are common in African populations but rare/near-absent in non-African superpopulations.

**Requirements** \
1.bcftools

2.The two coordinate files described below

Input files \
Place these in the working directory before running:

File	Description \
str_flanks.tsv	STR core ±500 bp coordinates, 4 columns, no header: name chrom start end \
str_250kb.tsv	STR core ±250 kb coordinates, 4 columns, no header: name chrom start end \
Example line: \
D1S1656	1	230769116	230770183

**What the pipeline does** \
Step 1 — Download VCFs \
Downloads GRCh38 phased biallelic SNV/INDEL VCFs (plus .tbi indexes) for chromosomes 1, 2, 3, 4, 5, 7, 8, 10, 11, 12, 13, 16, 18, 19, 21, 22 from the 1000 Genomes FTP. Skips any chromosome already present.

Step 2 — Sample lists \
Downloads the 1000 Genomes sample panel and builds per-population sample files:

African populations: YRI ESN GWD MSL LWK ACB ASW

Non-African superpopulations: EUR EAS SAS AMR

Steps 3–7d — ±500 bp analysis

<ol>
  <li>Extracts ±500 bp windows around each STR</li>

  <li>Computes per-population AF via bcftools +fill-tags</li>

  <li>Merges into merged_af.tsv (with Group = AFR / nonAFR)</li>

  <li>Filters to SNPs only (merged_af_snps.tsv)</li>


Produces:
  <ol>
    <li>afr_summary_snps.tsv — max/min AF, max population, AF range per SNP</li>
    <li>afr_common_snps.tsv — max_AF ≥ 0.05 in ≥1 African pop</li>
    <li>afr_differentiated_snps.tsv — max_AF ≥ 0.05 and range ≥ 0.05</li>
    <li>nonafr_summary_snps.tsv — max AF across non-African superpops</li>
    <li>afr_enriched_screen.tsv — joined table with dAF (AFR max − nonAFR max) and distance_from_STR</li>
    <li>afr_enriched_candidates.tsv — candidates: AFR max_AF ≥ 0.05 AND nonAFR_maxAF < 0.01</li>
  </ol>
</ol>

Steps 8–12d — ±250 kb analysis
Same logic as above but with ±250 kb windows, output in 250kb_analysis/.

Output structure
text
**500bp_analysis/**
<ol>
  <li><locus>_flank500.vcf.gz(.tbi)</li>
  <li><locus>_<pop>.af.tsv</li>
  <li>merged_af.tsv</li>
  <li>merged_af_snps.tsv</li>
  <li>afr_summary_snps.tsv</li>
  <li>afr_common_snps.tsv</li>
  <li>afr_differentiated_snps.tsv</li>
  <li>nonafr_summary_snps.tsv</li>
  <li>afr_enriched_screen.tsv</li>
  <li>afr_enriched_candidates.tsv</li>
</ol>

**250kb_analysis/**
<ol>
  <li><locus>_flank250kb.vcf.gz(.tbi)</li>
  <li><locus>_<pop>.af.tsv</li>
  <li>merged_250_af.tsv</li>
  <li>merged_250_af_snps.tsv</li>
  <li>afr_summary_250_snps.tsv</li>
  <li>afr_common_250_snps.tsv</li>
  <li>afr_differentiated_250_snps.tsv</li>
  <li>nonafr_summary_250_snps.tsv</li>
  <li>afr_enriched_screen_250.tsv</li>
  <li>afr_enriched_candidates_250.tsv</li>
</ol>
Key output columns
afr_enriched_screen.tsv / afr_enriched_screen_250.tsv:

Column	Meaning
Locus	STR name
STR_start, STR_end	STR core coordinates
CHROM, POS, rsID, REF, ALT	Variant identity
max_AF, max_pop	Highest AF among African populations and which pop
min_AF, range_AF	Lowest African AF and (max − min)
nonAFR_maxAF	Highest AF among EUR/EAS/SAS/AMR
dAF	max_AF − nonAFR_maxAF
distance_from_STR	SNP position − STR start
Running

bash forensics_strs.sh
The script is restartable — already-downloaded VCFs and existing output directories are reused. Log output goes to stdout and download.log.

Notes & caveats
str_flanks.tsv / str_250kb.tsv must have no header.

"SNP-only" filtering is done by length($7)==1 && length($8)==1 on REF/ALT — this also removes multi-allelic sites and indels.

Citation
If you use this pipeline, please cite 

License
