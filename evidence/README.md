# Demonstration results — P03

**Observed result:** 3/10 input records retained; four diploid samples, two groups; allele counts recalculated after masking.

**Validation:** 34/34 unit tests passed on a Linux research server, 8 December 2026.

**Scope:** Synthetic filtering demo passed. BGZF/CSI adapter and P02-to-P03 combined integration remain untested.

## Output files

- [filtered.vcf](filtered.vcf)
- [group_qc.tsv](group_qc.tsv)
- [report.html](report.html)
- [sample_qc.tsv](sample_qc.tsv)
- [site_audit.tsv](site_audit.tsv)
- [summary.json](summary.json)

These are selected outputs of the synthetic demonstration, not unpublished biological results. Internal paths have been replaced with `PORTFOLIO_ROOT/` where present. The outputs are a curated public evidence snapshot, not the original full execution archive. Download HTML to view in a browser; tabular and sequence files can be inspected directly on GitHub. See the repository README for reproduction commands.
