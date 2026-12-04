# MalariGEM

Genomic data explorer for human malaria parasites: a REST API and web UI that
serve population-scale variant data for six *Plasmodium* species, read directly
from Zarr stores with [`malariagen_data`](https://github.com/malariagen/malariagen-data-python).

Developed together with **Orbit**, the AI research agent of
[BRC Analytics](https://brc-analytics.org).

## Datasets

| Dataset | Species | Reference | Samples | Variants |
|---|---|---|---:|---:|
| Pf8 | *P. falciparum* | Pf3D7 | 33,325 | 12,493,205 |
| Pv5 | *P. vivax* | PvP01 | 3,295 | 4,580,102 |
| Pk1 | *P. knowlesi* | PKNH | 143 | 4,552,778 |
| Pmb1 | *P. malariae* † | PbrasilianumBolivianI | 223 | 1,567,049 |
| Poc1 | *P. ovale curtisi* | PovalecurtisiGH01 | 81 | 541,464 |
| Pow1 | *P. ovale wallikeri* | PovalewallikeriPowCR01 | 46 | 377,409 |
| **Total** | **6 species** | | **37,113** | **24,112,007** |

Pf8 is MalariaGEN's public release, read from the cloud or a local mirror. The
other five were built from call sets produced with
[plasmodium-variant-calling](https://github.com/asgiraldoc/plasmodium-variant-calling)
on public SRA data; Pv5 keeps only samples with metadata. † *P. brasilianum* used as
proxy reference.

## What it does

- **Extraction**: multi-FASTA and VCF slicing by region or gene list, with variant
  filters (SNP / biallelic / MAF / missingness / LD pruning) and CDS extraction.
- **Population-genetics workflows**: PLINK2 PCA, PCoA, Fws, NJ tree, Fst, nucleotide
  diversity, selection scan, haplotype network, allele-frequency heatmaps and maps.
- **Metadata**: filterable sample dashboard with CSV / ID export.
- **Gene search**: gene name / PlasmoDB ID resolution.
- **Genome browser**: IGV.js tracks built with a PLINK2 filtering pipeline.

## Building a dataset from VCFs

`malariagen_data` is a reader: it expects a fixed on-disk layout described by a
JSON data config. [`release/`](release/) builds that layout from per-chromosome
VCFs, and [`configs/`](configs/) holds the data config of each species.

```
local-release/
├── metadata/<Dataset>_samples.txt       sample metadata (TSV)
├── reference/<genome>.genome.zarr/      one array per core contig
├── annotations/<genome>.gff.gz          gene models
└── <Dataset>.zarr/                      variant calls (variants/*, calldata/*, samples)
```

```bash
python release/build_reference_zarr.py --config configs/pk1.json --fasta genome.fasta --release local-release
python release/build_metadata.py      --config configs/pk1.json --release local-release \
                                      --source samples.tsv --vcf vcf/Chr16_PKNH_MIT_v2.annotated.vcf.gz
bgzip -c genome.gff > local-release/annotations/PknowlesiH.gff.gz
python release/build_variant_zarr.py  --config configs/pk1.json --vcf-dir vcf/ --release local-release --ploidy 2 --jobs 16
python release/validate_release.py    --config configs/pk1.json --release local-release
```

VCFs are converted per contig in parallel with scikit-allel, concatenated into one
flat Zarr and consolidated. Genotypes are kept diploid, so heterozygous calls mark
polyclonal infections.

## Running the explorer

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
conda install -c bioconda -c conda-forge plink2 bcftools htslib   # analysis + browser
mkdir -p cache && cp .env.example .env
bash run.sh                     # http://localhost:9000, API docs at /docs
```

| Variable | Default | Purpose |
|---|---|---|
| `PF8_HOST` / `PF8_PORT` | `0.0.0.0` / `9000` | bind address |
| `PF8_DATA_MODE` | `local` | `local` reads `PF8_LOCAL_URL`; falls back to `cloud` (public Sanger S3) if absent |
| `PF8_LOCAL_URL` | `~/Pf8/local-release` | local release directory |
| `PF8_CACHE_DIR` | `./cache` | generated artefacts |

The app in this repository serves Pf8. Each additional species runs as its own
instance pointed at that species' release; [`deploy/manage_all.sh`](deploy/)
starts, stops and checks all instances from a `services.conf` list.

## Citation

If you use Pf8 data, cite MalariaGEN, *Pf8: an open dataset of Plasmodium falciparum
genome variation in 33,325 worldwide samples*, Wellcome Open Research, and follow
MalariaGEN's [terms of use](https://www.malariagen.net/).

## License

Code under the [MIT License](LICENSE). Data remain under the terms of their
providers (MalariaGEN, NCBI SRA, PlasmoDB).
