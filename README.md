# WES — Somatic Whole-Exome Sequencing Pipeline (Nextflow)

A Nextflow DSL2 pipeline for **somatic variant detection from whole-exome sequencing (WES)** data, from raw paired-end FASTQ files to an annotated, per-sample variant report.
It runs several variant callers in parallel and merges their calls with an ensemble step (SomaticSeq) to improve sensitivity and reduce caller-specific false positives.

Originally developed for cancer genomics work in a clinical research setting.

---

## Workflow overview

```
FASTQ (paired-end)
   │
   ├─ Trimmomatic ............ adapter / quality trimming
   ├─ PEAR ................... merge overlapping read pairs
   ├─ BWA-MEM ................ alignment to reference genome
   │
   ├─ SAMtools ............... convert, sort, index
   ├─ Picard MarkDuplicates .. duplicate marking
   ├─ GATK 3.8 ............... indel realignment + base quality recalibration (BQSR)
   ├─ ABRA2 .................. assembly-based realignment
   ├─ Mosdepth ............... coverage statistics
   │
   ├─ Variant calling (in parallel)
   │     FreeBayes · GATK HaplotypeCaller · Strelka · Platypus
   │     VarScan · LoFreq · Pindel
   │
   ├─ SomaticSeq ............. ensemble of caller outputs
   ├─ VEP + CAVA ............. functional annotation
   └─ Excel report ........... one annotated report per sample
```

## Requirements

- [Nextflow](https://www.nextflow.io/) ≥ <!-- TODO: version you used, e.g. 22.10 -->
- Java <!-- TODO: version -->
- Tools listed above available on `PATH` <!-- TODO: or "via the containers defined in nextflow.config" once added -->
- Reference files:
  - Reference genome FASTA + BWA index <!-- TODO: GRCh37 or GRCh38? -->
  - Known sites for BQSR (dbSNP, Mills & 1000G indels)
  - Exome target BED file
  - VEP cache <!-- TODO: version -->

## Usage

```bash
nextflow run wes.nf \
    --reads 'data/*_R{1,2}.fastq.gz' \
    --genome /path/to/reference.fa \
    --bed /path/to/targets.bed \
    --outdir results
```

<!-- TODO: replace the parameter names above with the real ones from wes.nf -->

## Output

| Folder / file | Content |
|---|---|
| `results/<sample>/bam/` | Processed, recalibrated BAM files |
| `results/<sample>/coverage/` | Mosdepth coverage summaries |
| `results/<sample>/vcf/` | Raw VCFs from each caller |
| `results/<sample>/somaticseq/` | Ensemble (consensus) variant calls |
| `results/<sample>/<sample>_report.xlsx` | Annotated variant report |

<!-- TODO: adjust to the real output structure -->

## Roadmap

- [ ] Containerise each process (Docker / Singularity)
- [ ] Move parameters to `nextflow.config` and add a `-profile test` with a small dataset
- [ ] Migrate to GATK4 (remove indel realignment, add Mutect2)
- [ ] Continuous integration with GitHub Actions
- [ ] Benchmark against the SEQC2 somatic reference (HCC1395) and report precision / recall
- [ ] Split processes into `modules/`

## Author

**Akshara Tekam** — [LinkedIn](https://www.linkedin.com/in/akshara-tekam/)
