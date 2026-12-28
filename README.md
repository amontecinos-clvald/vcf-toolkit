# VCF Toolkit

## Demonstrated results

3/10 input records retained; four diploid samples, two groups; allele counts recalculated after masking.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.0.** Server validation: 34/34 unit tests passed. Synthetic filtering demo passed. BGZF/CSI adapter and P02-to-P03 combined integration remain untested. See [validation evidence](docs/VALIDATION.md).


**Development preview · v0.1.0**

Streaming, reproducible genotype and site quality filtering for reference-based diploid SNP datasets. Designed as the third component of a sequencing-to-genomics portfolio, downstream of `fastq-to-vcf`.

## Quick start

Requirements: Linux, Bash, Python 3.10+, GNU coreutils for checksum verification. No third-party Python packages are required. Optional BCFtools 1.21 for BGZF compression, CSI indexing and interoperability checks.

```bash
python3 -m unittest discover -s tests -v
bash scripts/run_demo.sh ./demo-results
(cd demo-results && sha256sum -c outputs.sha256)
```

The deterministic demo has ten VCF records, four diploid samples and two groups. Six sites are genotype-filtering candidates, three sites remain (positions 10, 20, 90), and seven of 24 candidate genotypes are masked or missing. `verify_demo.py` tests retained positions, exact allele counts, masked calls, phase removal and exclusion counts. This is an actual synthetic test, not a validation against biological truth.

## Input and scope

- **Sorted, already normalized VCF 4.2 or 4.3**, plain text, gzip or BGZF-compressed text. BCF is not accepted directly. Input records must occur in contiguous contig blocks with nondecreasing positions. Eligible SNP positions must be unique. The reference alleles are not compared with a reference FASTA by this tool.
- One or more diploid samples; only single-base A/C/G/T biallelic SNPs with differing REF and ALT are evaluated. Indels, multiallelic sites, ambiguous bases and symbolic alleles are listed as excluded, not split or normalized. Non-diploid called genotypes at candidate sites in selected samples are fatal; partial missing genotypes are fully masked. A single `.` is treated as missing, not proof of ploidy.
- Candidate records must have unique FORMAT keys starting with GT. DP and GQ are integer-valued fields; AD is a two-element REF,ALT depth vector. Missing DP/GQ under enabled thresholds or missing AD for heterozygotes under enabled balance filtering cause masking. This is a targeted parser, not a general VCF specification validator; excluded records and unselected genotype columns are not deeply validated.
- An optional tab-separated sample sheet has exactly `sample` or `sample<TAB>group` as its header. IDs must match the VCF header, be unique, and are emitted in sheet order. Without a sheet all samples are included in header order. Groups are user-defined, not inferred. A sample sheet is required for a group threshold. A sample-only sheet assigns all selected samples to one group.

Example input selection:

```text
sample	group
A1	population_A
A2	population_A
B1	population_B
```

## Run

```bash
bash scripts/vcf-toolkit \
  --input /path/to/pass.vcf.gz \
  --samples /path/to/samples.tsv \
  --out ./filtered-results \
  --min-dp 8 --max-dp 100 --min-gq 20 --min-ab 0.25 \
  --min-qual 30 --min-call-rate 0.8 \
  --min-group-call-rate 0.7 --min-mac 2 --min-maf 0.05
```

The numbers above are examples, not universally appropriate thresholds. The output directory must not exist and its parent must exist. Input data are not modified. Output is first written to a temporary sibling directory and published on success or empty-result warning; failures remove temporary output. Input hashes are checked before and after processing. Avoid modifying inputs or running competing jobs against the same output path.

| Option | Default | Interpretation |
|---|---:|---|
| `--min-dp` | 8 | Minimum per-genotype DP; 0 disables minimum and missing DP requirement unless max DP enabled |
| `--max-dp` | none | Maximum per-genotype DP (inclusive) |
| `--min-gq` | 20 | Minimum per-genotype GQ; 0 disables requirement |
| `--min-ab` | 0.25 | Heterozygote ALT fraction AD_alt/(AD_ref+AD_alt) in [x,1-x]; 0 disables |
| `--min-qual` | 30 | Minimum input site QUAL; 0 disables threshold |
| `--min-call-rate` | 0.8 | Minimum fraction of selected samples with complete calls after masking |
| `--min-group-call-rate` | none | Minimum post-mask call rate in every selected group |
| `--min-mac` | 1 | Minimum minor allele count; 0 allows monomorphic called sites |
| `--min-maf` | 0 | Minimum post-mask minor allele frequency |
| `--allow-unfiltered` | false | Permit FILTER `.` in addition to PASS; never relabel `.` as PASS |

## Algorithm and interpretation

1. Check site coordinates/order, SNP type, upstream FILTER and input QUAL. Exclusion reasons have fixed priority, and every input record has one site audit row.
2. Select samples; mask missing or failing genotypes using DP, GQ and heterozygote allele balance in that order (maximum DP after minimum DP). Masked fields are set to `./.:.:.:.`. Each candidate genotype has exactly one disposition; counts are not counts of all simultaneous causes.
3. Recompute AC (ALT alleles), AN (twice the number of fully called diploid samples), NS (called samples), P03_AF (AC/AN), MAC (min(AC,AN-AC)), P03_MAF (MAC/AN) and call rates. No-call sites are always excluded.
4. Apply post-mask site call rate, minimum group call rate, MAC and MAF, in that order. This avoids stale statistics from the original sample set. Group metrics are not group-specific frequency filters.
5. Emit a deliberately reduced VCF v4.2 with GT:DP:GQ:AD, recomputed INFO only and original site QUAL, FILTER, ID, contig and reference metadata. GTs are unphased; phase set metadata and all other INFO/FORMAT annotations are dropped deliberately to prevent misleading stale annotations. QUAL is still the upstream site quality, not a newly estimated cohort quality. P03_AF is a called-genotype frequency, not the caller's estimated AF. Keep the original VCF for other uses.

## Outputs

| File | Description |
|---|---|
| `filtered.vcf` | Retained SNPs and masked calls (plain-text VCF) |
| `site_audit.tsv` | Every input record, first exclusion reason and post-mask statistics when evaluated |
| `sample_qc.tsv` | Per-sample counts, candidate and retained call rate, first mask reason counts |
| `group_qc.tsv` | Per-group counts, AC/AN and call rates at each candidate site |
| `summary.json` | Parameters, inputs and SHA-256, software version, sample selection and counts |
| `report.html` | Human-readable run report |
| `outputs.sha256` | SHA-256 for the six output files |

Exit codes: 0 = at least one SNP retained (execution succeeded); 1 = no SNPs retained (outputs exist; review thresholds/data); 2 = invalid arguments, input or runtime failure (no new final results for core tool). These are execution statuses, not evidence of scientific adequacy. Candidate call rates use sites passing the type, upstream FILTER and QUAL checks; retained call rates use the final site set. The second denominator can conceal earlier poor quality; inspect both.

## Optional HTSlib interoperability

Install BCFtools with the optional environment:

```bash
conda env create -f environment.yml
conda activate vcf-toolkit
bash scripts/compress_index.sh filtered-results/filtered.vcf ./indexed-results
```

This creates `filtered.vcf.gz`, `filtered.vcf.gz.csi`, BCFtools statistics and version, and a separate checksum manifest. The main command does not require this environment. The optional module must be tested on a machine with BCFtools; if it fails it leaves an explicitly incomplete directory. To normalize and check REF alleles upstream (requires exact matching reference FASTA):

```bash
bcftools norm -f reference.fa -c e -Ou input.vcf.gz | bcftools sort -Oz -o normalized.vcf.gz
bcftools index -c normalized.vcf.gz
```

Use `set -o pipefail` in Bash to detect either command failing. Multiallelic splitting is deliberately not prescribed here: its consequences for genotypes and annotations require a separate policy. To convert a BCF file to input text use `bcftools view -Ov -o input.vcf input.bcf` and ensure the result is normalized and sorted.

## Limitations and next steps

Not a clinical pipeline, comprehensive VCF parser, variant caller, reference normalizer, LD pruning tool, HWE filter, genotype imputer, VCF merger, or mixed-ploidy solution. No test for cohort ascertainment, differential missingness, relatedness or mapping bias. No invariant callable sites are emitted; do not use this SNP-only result alone for absolute nucleotide diversity, dXY or demographic inference requiring callable sequence lengths. MAF/MAC filters can bias rare-variant analyses and allele-frequency spectra. Use independently chosen thresholds, compare missingness across groups, and validate biological suitability with a public dataset. Input and output hashing require extra sequential reads; memory scales mainly with sample count, contig bookkeeping and one VCF record, but I/O and runtime at WGS scale are not benchmarked. No concurrency/resume in this version. Keep unfiltered source data and reports.

See `docs/PROVENANCE.md` and `validation/LOCAL_VALIDATION.md` for development history and evidence. License and attribution require rights-holder approval before public release.

## References

- HTS specifications: https://github.com/samtools/hts-specs/blob/master/VCFv4.2.tex
- BCFtools manual: https://samtools.github.io/bcftools/bcftools.html
- BCFtools fill-tags: https://samtools.github.io/bcftools/howtos/plugin.fill-tags.html
