# WholeExomePipeline

## Description

A Nextflow pipeline for **whole-exome sequencing (WES)** variant detection, from raw paired-end FASTQ files to an annotated variant report per sample.

The pipeline trims adapters, merges overlapping read pairs, aligns reads to the human genome and produces analysis-ready BAM files following GATK Best Practices. Variants are called with several callers in parallel, and **SomaticSeq**, a machine-learning-based ensemble method, combines their calls into a consensus VCF. **Mosdepth** calculates coverage for each exome capture region, and **Get-ITD** detects FLT3 internal tandem duplications (FLT3-ITD) from Illumina data. Variants are annotated with **VEP** and **CAVA**, and the results are merged into a final report.

## Pipeline summary

1. Adapter trimming (fastq-mcf)
2. Merging of paired-end reads (PEAR)
3. Alignment (BWA-MEM)
4. SAM to BAM conversion (SAMtools)
5. Final BAM files following GATK Best Practices
   - RealignerTargetCreator / IndelRealigner
   - BaseRecalibrator
   - PrintReads
   - Sorting and indexing of the recalibrated BAM files (SAMtools)
6. Coverage per capture region (Mosdepth)
7. Variant calling
   - FreeBayes
   - Platypus
   - GATK HaplotypeCaller
   - VarScan
   - LoFreq
   - Strelka
   - Pindel
8. Consensus calling with SomaticSeq (inputs: LoFreq, Strelka, VarScan, HaplotypeCaller, Platypus, FreeBayes)
9. FLT3-ITD detection (Get-ITD)
10. Annotation (VEP)
11. Annotation (CAVA)
12. Final merge (`Merge_csv`, inputs: Pindel, SomaticSeq, CAVA)

## Requirements

- Nextflow <!-- TODO: version -->
- Tools listed above installed and available on `PATH`
- Reference genome <!-- TODO: GRCh37 or GRCh38 --> with BWA index
- Exome capture BED file
- Known sites for base recalibration (dbSNP, Mills & 1000G indels)
- VEP cache <!-- TODO: version -->

## Running the pipeline

Set the input and reference paths in `run_nextflow.sh` <!-- TODO: or say where they are set -->, then run:

```bash
./run_nextflow.sh > script.log
```

## Output

Results are written to `Final_Output/`, with one folder per sample.
<!-- TODO: list the main files in each sample folder, e.g. BAM, VCFs, coverage, final report -->

## Planned improvements

- [ ] Containerise each process (Docker / Singularity)
- [ ] Move parameters to `nextflow.config` and add a small test dataset
- [ ] Migrate to GATK4
- [ ] Continuous integration with GitHub Actions
- [ ] Benchmark against a public reference sample (e.g. GIAB / SEQC2)

## Author

**Akshara Tekam** · [LinkedIn](https://www.linkedin.com/in/akshara-tekam/)
