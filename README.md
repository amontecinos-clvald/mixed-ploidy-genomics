# Mixed Ploidy Genomics

## Demonstrated results

2/5 input records retained; two haploids and two diploids; first retained SNP AC=2, AN=6, AF=0.3333333333.

**[Browse actual demonstration outputs](evidence/README.md)** · [Technical validation](docs/VALIDATION.md) · [Source code and examples](#quick-start)


> **Development preview — v0.1.0.** Server validation: 26/26 unit tests passed. Synthetic mixed-ploidy demo passed. Public or real biological dataset benchmarking remains pending. See [validation evidence](docs/VALIDATION.md).


Development preview v0.1.0. Reproducible quality control of native haploid and diploid genotypes in a single VCF. Designed for non-model organisms with haploid–diploid life cycles. No pseudodiploid conversion, genotype imputation or allele-copy weighting by individual.

## Quick start
Python 3.10+ and Bash; no third-party Python dependencies.

```bash
python3 -m unittest discover -s tests -v
bash scripts/run_demo.sh /path/to/new_demo_output
```

```bash
bash scripts/mixed-ploidy-genomics --input merged.vcf.gz --samples samples.tsv --out results --min-dp 8 --min-gq 20 --min-call-rate 0.8 --min-stratum-call-rate 0.5 --min-mac 1
```

Input must be a sorted VCF 4.1–4.3 with sample names exactly matching the tab-separated metadata (`sample`, `ploidy`, `group`). Native GT encodes haploids as `0` or `1` and diploids as `0/0`, `0/1`, `1/1` or phased equivalents. Only biallelic A/C/G/T SNPs and PASS sites are processed by default. Use `--allow-unfiltered` deliberately for sites marked `.`. DP and GQ filters are disabled by default; when enabled, missing/noninteger values are masked. Partial genotypes are fully masked. Incompatible nonmissing genotype ploidy aborts; a single dot is accepted as missing for either ploidy. Ploidy is constant per individual across all analyzed loci. Phasing is intentionally removed. Input annotations other than fixed fields and contig headers are discarded; output GT-only genotypes and AC/AN/AF/NS are rebuilt. The input QUAL is retained as the original site quality, not recalculated. Global call rate counts individuals, allele call rate counts copies, and the optional stratum filter operates within each group × ploidy combination. AC/AN count actual chromosome copies; mixed-ploidy allele frequency therefore weights copies, not individuals. No correction for sampling imbalance or life-stage effects is implied.

Outputs: filtered.vcf, site_audit.tsv, stratum_qc.tsv, sample_qc.tsv (candidate sites only), summary.json, report.html and outputs.sha256. Output directory must not exist. A successful run with zero retained sites is possible; inspect counts. Plain VCF or gzip input; BGZF compatibility and BCFtools indexing not yet independently tested. No merging, reference normalization, variant calling, LD pruning or population-genetic inference. Do not feed the mixed-ploidy output directly into diploid-only tools. Use appropriate downstream methods and assess differential missingness. Not a clinical tool.

See [VCF specification](https://github.com/samtools/hts-specs/blob/master/VCFv4.3.tex) for genotype and allele-count definitions. Development status: synthetic tests only; external server validation pending. See docs/PROVENANCE.md and CONTRIBUTORS.md. Distribution license pending authorization.
