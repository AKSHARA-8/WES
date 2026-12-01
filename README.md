# WES — Tumour-only Whole-Exome Sequencing Pipeline (Nextflow)

A Nextflow DSL2 pipeline for **somatic variant detection from tumour-only whole-exome sequencing (WES)** data. It takes raw paired-end FASTQ files and produces an annotated variant report for each sample.

It runs seven variant callers in parallel, then combines their calls with **SomaticSeq** (XGBoost ensemble, single-sample mode). Combining callers improves sensitivity and removes calls that only one caller makes by mistake. Pindel is run separately to detect large insertions/duplications.

I first built it for clinical cancer genomics research (haematological malignancies) on the **hg19 / GRCh37** reference.

---

## Workflow overview

```
Sample list (CSV) + FASTQ directory
   │
   ├─ Trimmomatic ............ adapter & quality trimming (PE)
   ├─ PEAR ................... merge overlapping read pairs
   ├─ BWA-MEM ................ alignment to hg19 (with read groups)
   ├─ SAMtools ............... SAM → BAM, sort, index
   ├─ Picard MarkDuplicates .. duplicate marking
   ├─ GATK 3.8 ............... RealignerTargetCreator → IndelRealigner
   │                           → BaseRecalibrator → PrintReads (BQSR)
   ├─ ABRA2 (v2.23) .......... assembly-based realignment → final BAM
   ├─ Mosdepth ............... coverage statistics over the target BED
   │
   ├─ Variant calling (in parallel, on the final BAM)
   │     FreeBayes · GATK HaplotypeCaller · Strelka2 · Platypus · VarScan2
   │     LoFreq (on the pre-ABRA2 BAM)
   │     Pindel (chr13 only — large indels / ITDs)
   │
   ├─ SomaticSeq ............. ensemble of VarScan2, LoFreq, Strelka2
   │                           + FreeBayes, Platypus, HaplotypeCaller
   ├─ VEP + CAVA ............. functional annotation
   ├─ Pharmacogenomic markers  lookup against a marker list
   └─ Excel report ........... one <Sample>.xlsx per sample
```

## Requirements

- [Nextflow](https://www.nextflow.io/) <!-- TODO: version used, e.g. 22.10 --> (DSL2)
- Java (for Picard, GATK 3.8, VarScan2, ABRA2)
- Python 3 and Python 2.7 (Platypus)
- Tools: Trimmomatic, PEAR, BWA, SAMtools, BCFtools, bgzip (htslib), Picard, GATK 3.8, ABRA2 2.23, Mosdepth, FreeBayes, Strelka2, Platypus, VarScan2, LoFreq, Pindel, SomaticSeq, VEP, CAVA
- `bwa`, `bgzip` and `somaticseq_parallel.py` must be on `PATH`. The other tool locations are set in `nextflow.config` (see below).

### Reference files

| Parameter | Description |
|---|---|
| `genome` | hg19 reference FASTA, with BWA index, `.fai` and `.dict` |
| `site1` | Known indels for indel realignment (e.g. Mills & 1000G gold standard) |
| `site2` | dbSNP VCF (BQSR and HaplotypeCaller `--dbsnp`) |
| `site3` | Additional known sites for BQSR (e.g. 1000G indels) |
| `adaptors` | Adapter FASTA for Trimmomatic |
| `bedfile` | Exome target BED file, **given without the `.bed` extension** |

SomaticSeq uses a hard-coded dbSNP file in `main.nf` (`/home/reference_genomes/dbSNPGATK/dbsnp_138.hg19.somatic.vcf`). Change it to match your system.

## Input

1. **Sample list** (`--input`): a CSV file of sample names, one per line, with no header.
   ```
   SAMPLE01
   SAMPLE02
   ```
2. **FASTQ directory** (`--sequences`): paired-end, gzipped FASTQs whose names start with the sample name:
   ```
   SAMPLE01_S1_L001_R1_001.fastq.gz
   SAMPLE01_S1_L001_R2_001.fastq.gz
   ```
   The pipeline finds them with the patterns `<Sample>_*R1_*.fastq.gz` and `<Sample>_*R2_*.fastq.gz`.

## Configuration

All tool paths and reference files are defined as `params` in `nextflow.config`, for example:

```groovy
params {
    input      = "/path/to/samples.csv"
    sequences  = "/path/to/fastq_dir"
    genome     = "/path/to/hg19/ucsc.hg19.fasta"
    bedfile    = "/path/to/bedfiles/Exome_hg19_sorted"   // no .bed extension
    adaptors   = "/path/to/TruSeq3-PE.fa"
    site1      = "/path/to/Mills_and_1000G_gold_standard.indels.hg19.vcf"
    site2      = "/path/to/dbsnp_138.hg19.vcf"
    site3      = "/path/to/1000G_phase1.indels.hg19.vcf"

    // tool paths
    trimmomatic_path = "..."
    pear_path        = "..."
    samtools         = "..."
    bcftools_path    = "..."
    java_path        = "..."
    picard_path      = "..."
    GATK38_path      = "..."
    abra2_path       = "..."
    freebayes_path   = "..."
    strelka_path     = "..."
    platypus_path    = "..."
    varscan_path     = "..."
    lofreq_path      = "..."
    pindel           = "..."
    cava_path        = "..."

    // helper scripts (in scripts/)
    mosdepth_script      = "..."
    pindel_config_script = "..."
    vep_script_path      = "..."
    vcf_sorter_path      = "..."
    splitvcf_path        = "..."
    cava_script_path     = "..."
    pharma_marker_script = "..."
    pharma_input_xlxs    = "..."
    merge_csvs_script    = "..."
}
```

## Usage

```bash
nextflow -c /path/to/WholeExomePipeline/nextflow.config \
    run main.nf -entry WES \
    --bedfile /path/to/WholeExomePipeline/bedfiles/Exome_hg19_sorted \
    --output  /path/to/WholeExomePipeline/Final_Output/ \
    -resume -bg
```

- `-entry WES`: name of the workflow in `main.nf`
- `--bedfile`: target BED, without the `.bed` extension
- `-resume`: reuse cached results from a previous run
- `-bg`: run in the background (progress goes to `.nextflow.log`)

Any `params` value in `nextflow.config` can be overridden on the command line, for example `--input` and `--sequences`.

## Output

Results are written to `Final_Output/<Sample>/` in the launch directory:

| File | Content |
|---|---|
| `<Sample>.final.bam` / `.bai` | Final processed BAM (after BQSR and ABRA2 realignment) |
| `<Sample>_cov*` | Mosdepth coverage files (summary, per-region BED) |
| `<Sample>.somaticseq.vcf` | SomaticSeq ensemble SNVs + indels (VEP-annotated) |
| `<Sample>_pindel_SI.vcf` | Pindel insertion calls (chr13) |
| `<Sample>_vep_delheaders.txt` | VEP annotation table |
| `<Sample>.xlsx` | Final annotated report: variants (CAVA + VEP), coverage, Pindel and pharmacogenomic markers |

In the SomaticSeq VCF, the `VLSFPH` INFO field holds the call decision of each caller, in this order: **V**arScan2, **L**oFreq, **S**trelka2, **F**reeBayes, **P**latypus, **H**aplotypeCaller.

## Notes and known limitations

- The reference is **hg19** (Pindel is run with `-R hg19`).
- **Pindel is restricted to chr13** (`-c chr13`), for detecting FLT3-ITDs.
- **LoFreq runs on the BAM before ABRA2** (`*.old_final.bam`). All other callers use the ABRA2-realigned BAM.
- **Strelka2 runs in germline mode** (`--exome --targeted`), because there is no matched normal.
- **VarDict** is defined in `main.nf` but switched off in the workflow.
- Thread counts (`-t 20`, `--threads 25`, etc.) are hard-coded in the processes.
- **Duplicates are only marked, not removed.** In `mark_duplicates`, the line before `REMOVE_DUPLICATES=true` has no trailing `\`, so Picard never receives this option.

## Roadmap

- [ ] Containerise each process (Docker / Singularity)
- [ ] Remove hard-coded paths and thread counts, and set CPUs/memory through process labels
- [ ] Add a `-profile test` with a small dataset
- [ ] Migrate to GATK4 (remove indel realignment, add Mutect2 tumour-only mode)
- [ ] Support GRCh38
- [ ] Continuous integration with GitHub Actions
- [ ] Benchmark against the SEQC2 somatic reference (HCC1395) and report precision / recall
- [ ] Split processes into `modules/`

## Author

**Akshara Tekam** — [LinkedIn](https://www.linkedin.com/in/akshara-tekam/)
