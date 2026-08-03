
## 1. What it does

REST API + interactive single-page explorer over the **MalariaGEN Pf8**
*Plasmodium falciparum* dataset (~33k samples, 12.5M variants, Zarr on the cloud):

- **Extraction** — multi-FASTA and VCF slicing, advanced variant filters
  (SNP/biallelic/MAF/missing/LD-pruning), CDS extraction, and **gene lists**
  (FASTA → `.zip` one-per-gene; VCF → a single coordinate-sorted file).
- **Analysis** — 10 population-genetics workflows (PCoA, Fws, NJ tree, PLINK2 PCA,
  Fst, diversity, selection scan, haplotype network, …).
- **Metadata** — dynamic dashboard, multi-value filtering, CSV / ID export.
- **Gene search** — name / PlasmoDB ID resolution.
- **Genome browser** — IGV.js + a PLINK2 filtering pipeline.

---

## 2. Project structure

```
pf8-proxy/
├── app/                      # the modular backend package
│   ├── main.py               # app factory: mounts static, includes routers, wires
│   │                         #   the analysis + browser packages (DI), runs browser
│   │                         #   static-file generation in a background thread
│   ├── config.py             # env/.env-driven settings (host, port, cache, version)
│   ├── data.py               # SINGLE data-access layer: loads pf8 client, metadata,
│   │                         #   gene dictionary and summary aggregates ONCE on import
│   ├── frontend.py           # builds the Jinja2 context (dropdown options, stats)
│   ├── services/             # pure logic, no FastAPI
│   │   ├── regions.py        #   region/gene parsing, CDS resolution, variant slicing
│   │   ├── filters.py        #   sample + metadata filtering
│   │   └── extraction.py     #   variant masks + FASTA/VCF response builders
│   └── routers/              # thin HTTP layer
│       ├── extraction.py     #   /api/v1/fasta, /api/v1/vcf
│       ├── metadata.py       #   /api/v1/metadata*, /countries, /populations, /regions, /contigs
│       ├── genes.py          #   /api/v1/genes/*
│       └── pages.py          #   GET / (renders templates/index.html)
├── analysis/                 # pop-gen workflow package (copied from monolith, unchanged)
├── browser/                  # IGV.js + PLINK2 package (copied from monolith, unchanged)
├── templates/
│   └── index.html            # the explorer UI (Jinja2; data blocks are placeholders)
├── static/
│   ├── css/styles.css        # extracted from the former inline <style>
│   └── js/app.js             # extracted from the former inline <script>
├── cache -> ../cache         # SYMLINK to the shared heavy artefacts (not duplicated)
├── requirements.txt
├── .env.example
├── run.sh
└── README.md
```

### How this differs from the monolith
| Monolith (`app.py`) | This fork |
|---|---|
| One 2,500-line file | `app/` package, one concern per module |
| HTML/CSS/JS as a giant f-string | `templates/` + `static/`, edited like normal web files |
| Globals defined inline at import | single `app/data.py` data layer, imported everywhere |
| Hard-coded host/port in `run.sh` | `.env` / env-var config (`PF8_HOST`, `PF8_PORT`, …) |
| Routes + logic interleaved | `routers/` (HTTP) call `services/` (pure logic) |

Behaviour is identical: the frontend is the exact rendered markup, and every
endpoint was ported one-to-one.

---

## 3. Quick start

```bash
cd pf8-proxy
cp .env.example .env          # optional — defaults are fine
bash run.sh                   # detached background on :9000, logs to api_malariagen.log
# open http://localhost:9000
# stop:  pkill -f 'app.main:app'   (run.sh also prints the PID)
```

Run in the **foreground** instead (for systemd / docker / Ctrl-C):

```bash
PF8_FOREGROUND=1 bash run.sh
# or directly:
python -m uvicorn app.main:app --host 0.0.0.0 --port 9000
```

> Run from **this directory** (`pf8-proxy/`) so that `app`, `analysis` and
> `browser` are all importable.

---

## 4. Configuration

All settings come from environment variables (optionally a `.env` file in the
project root — a tiny built-in loader reads it, no extra dependency):

| Variable | Default | Purpose |
|---|---|---|
| `PF8_HOST` | `0.0.0.0` | bind interface |
| `PF8_PORT` | `9000` | bind port |
| `PF8_VERSION` | `9.0.0-fork` | version string in UI / docs |
| `PF8_CACHE_DIR` | `<root>/cache` | heavy artefact cache path (informational; see below) |
| `PF8_DATA_URL` | _(empty)_ | override the Pf8 data location. Empty = the public Sanger S3 cloud bucket. Set to a **local mirror dir** (containing `metadata/ reference/ annotations/ zarr/`) to run fully offline. |
| `PF8_PYTHON` | _(unset → `python` on `PATH`)_ | absolute path to the interpreter `run.sh` should launch (e.g. a conda env's `bin/python`). |

---

## 5. The cache / heavy artefacts

> **This repo does not ship a `cache/` directory** — those artefacts are large
> (multi-GB) generated/downloaded data, not source code, so they're excluded from
> version control (see `.gitignore`). Create an empty `cache/` directory before
> first run: `mkdir -p cache`.

The core REST API (extraction, metadata, gene search) works with just that empty
directory — it downloads what it needs on the fly. The **analysis** and
**browser** features additionally need:

- `cache/Pf8_fws.tsv` — downloaded automatically on first use from the public
  Sanger bucket (`FWS_URL` in `analysis/common.py`).
- `cache/Pf8_mean_genotype_distance.npy` (~4.4 GB) — a precomputed pairwise
  genotype-distance matrix used by the PCoA workflow. Not auto-fetched; generate
  it yourself (see `analysis/precompute_pcoa.py`) or obtain a copy separately,
  and place it at that path.
- `cache/browser/` — generated automatically in the background on first use of
  the genome browser (reference FASTA ~20–60 s, gene GFF3 ~30 s).

If you're moving artefacts from another deployment instead of regenerating them,
just copy them into `cache/` at the paths above (or point `PF8_CACHE_DIR` — see
§4 — at wherever you keep them).

### Running against a LOCAL data mirror (offline)
By default the app reads the variant data live from the public Sanger S3 bucket
(`s3://pf8-release/`, anonymous, endpoint `https://cog.sanger.ac.uk`). To run
fully offline, mirror that bucket to local disk and point `PF8_DATA_URL` at the
directory (it must contain `metadata/ reference/ annotations/ zarr/`):

```bash
# in .env
PF8_DATA_URL=/data/pf8-release
```

The wiring is already in place (`app/data.py` passes `url=` to `Pf8` when set);
no code change is needed once the mirror exists.

> Heads-up on size: the full `zarr/` is multi-terabyte, dominated by the
> `call_AD` (allele-depth) array (~5.8 TB logical) which this app does **not**
> use. A lean mirror that keeps `call_genotype` + the variant arrays and skips
> `call_AD`/`call_DP` is far smaller and fully sufficient.

If you already have a `Pf8.zarr.zip` archive to unpack into that mirror,
`scripts/build_local_zarr.sh` automates the unzip + metadata-consolidation step:

```bash
PF8_ZARR_ZIP=/path/to/Pf8.zarr.zip PF8_LOCAL_DIR=/data/pf8-release \
  bash scripts/build_local_zarr.sh
```

---

## 6. Deploying elsewhere

```bash
# 1. Get the code (this folder) onto the target host.
# 2. Create the env and install deps:
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
# (plus conda/bioconda: plink2, bcftools, htslib — see requirements.txt note)
# 3. Create cache/ and populate the artefacts you need (see §5).
# 4. Configure and run:
cp .env.example .env   # set PF8_PORT etc.
bash run.sh
```

---

## 7. Endpoints (unchanged from the monolith)

- `GET /` — the explorer UI
- `GET /docs`, `/redoc` — OpenAPI
- `GET /api/v1/fasta`, `/api/v1/vcf` — extraction (gene lists supported)
- `GET /api/v1/metadata`, `/metadata/export`, `/metadata/summary`
- `GET /api/v1/countries`, `/populations`, `/regions`, `/contigs`
- `GET /api/v1/genes/search`, `/api/v1/genes/{gene_id}`
- `GET /api/v1/analysis/workflows`, `POST /api/v1/analysis/run/{name}`
- `GET /api/v1/browser/status`, `POST /api/v1/browser/prepare`, `GET /api/v1/browser/tracks/{file}`

---

## 8. Data & attribution

This app is a client over the **MalariaGEN Pf8** *Plasmodium falciparum* genetic
diversity dataset. It contains no genomic data of its own — at runtime it reads
either the public Sanger S3 bucket or a local mirror you provide (§4–5). If you
publish results generated with this tool, cite the Pf8 resource itself:

> MalariaGEN, Pf8: an open dataset of Plasmodium falciparum genome variation in
> 33,325 worldwide samples. Wellcome Open Research. https://www.malariagen.net/

Check MalariaGEN's data terms of use (linked from https://www.malariagen.net/)
before redistributing extracted data.

## 9. License

The code in this repository is released under the [MIT License](LICENSE). The
underlying Pf8 dataset is governed separately by MalariaGEN's own terms (§8).
