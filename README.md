# macse_align

A Nextflow DSL2 pipeline for codon-aware alignment of barcode sequences against a reference alignment using [MACSE](https://bioweb.supagro.inra.fr/macse/). Adapted from https://github.com/ranwez/MACSE_V2_PIPELINES/tree/master/MACSE_BARCODE.

---

## Requirements

- [Conda](https://docs.conda.io/en/latest/)
- [Nextflow](https://www.nextflow.io/) (installed via conda below)
- [MACSE](https://bioweb.supagro.inra.fr/macse/) (installed via conda below)
- A SLURM-based HPC cluster

---

## Installation

```bash
# Create and activate a new conda environment
conda create -n macse
conda activate macse

# Install Nextflow and MACSE
conda install bioconda::nextflow
conda install bioconda::macse
```

---

## Usage

### 1. Download the pipeline files

Download the following files and place them in the same directory:

- `P_enrichAlignment_dsl2.nf`
- `nextflow.config`
- `run_macse.sh`

### 2. Configure the pipeline

Edit `run_macse.sh` and update the following:

| Setting | Description |
|---|---|
| `--refAlign` | Path to your reference alignment FASTA |
| `--seqToAlign` | Path to your input barcode sequences FASTA |
| `--outPrefix` | Prefix for all output files |
| `--geneticCode` | NCBI genetic code number (e.g. `2` = vertebrate mitochondrial, `5` = invertebrate mitochondrial) |

> **Note:** Make sure memory settings (`--mem` in `run_macse.sh` and `memory` in `nextflow.config`) and CPU/concurrency settings (`--cpus-per-task` in `run_macse.sh` and `queueSize` in `nextflow.config`) are consistent with each other and your HPC allocation.

### 3. Submit the job

```bash
sbatch run_macse.sh
```

---

## Output

Results are written to `RESULTS_ENRICH_<outPrefix>/` and include:

| File | Description |
|---|---|
| `*_alignAll_NT.aln` | Full nucleotide alignment |
| `*_alignAll_AA.aln` | Full amino acid alignment |
| `*_alignAll_NT_exp_noFS.aln` | NT alignment with frameshifts masked |
| `*_alignAll_AA_exp_noFS.aln` | AA alignment with frameshifts masked |
| `*_enrich_info.csv` | Per-sequence alignment statistics |
| `*_preTrimingStat.csv` | Per-sequence pre-trimming statistics |

---

## Genetic code reference

| Code | Translation table |
|---|---|
| 1 | Standard |
| 2 | Vertebrate mitochondrial |
| 4 | Mold / Protozoan / Coelenterate mitochondrial |
| 5 | Invertebrate mitochondrial |
| 9 | Echinoderm / Flatworm mitochondrial |
| 11 | Bacterial / Archaeal / Plant plastid |

For a full list see the [NCBI genetic codes page](https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi).
