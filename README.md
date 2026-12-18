# *Leptospira* Species Identification Using ANI

This repository documents a SLURM workflow for identifying *Leptospira* isolates by comparing assembled query genomes with publicly available NCBI *Leptospira* assemblies using **skani** average nucleotide identity (ANI).

## Purpose

The workflow downloads a taxon-wide reference genome collection, calculates ANI between **two query genome FASTA files** and all downloaded reference assemblies, joins the results with NCBI organism names, and reports the highest-scoring reference matches.

**ANI ≥95% is a screening guideline, not an automatic definitive species call.** Interpret it alongside aligned fractions, reference quality, taxonomy, and separation from alternative species.

## Software

- NCBI Datasets CLI (`datasets`, `dataformat`): reference genome acquisition and metadata.
- `skani`: fast ANI estimation.
- Python 3 with `pandas`: reference metadata join and ranking.
- `unzip`, `find`, Bash: file handling.
- SLURM: HPC scheduling.

The supplied script suggests installing dependencies with:

```bash
conda install -y -c conda-forge -c bioconda ncbi-datasets-cli skani pandas
```

Record actual versions with `datasets version`, `skani --version`, and `python -c 'import pandas; print(pandas.__version__)'` before running. Exact versions were not provided in the script.

## HPC resources

| Setting | Requested value |
|---|---|
| Job name | `lepto_ani` |
| CPUs per task | **8** |
| Memory | **16 GB** |
| Wall time | **4 hours** |
| QOS | `general` |
| Standard output | `lepto_ani_%j.out` |

These are SLURM **requests**, not measured resource usage. Reference download size, disk usage and execution time vary with the number of assemblies available at NCBI. The script uses **10 NCBI rehydration workers** independently of the 8 requested CPUs; consider limiting workers to the allocation and site network policy.

For completed jobs:

```bash
sacct -j JOB_ID --format=JobID,JobName,Elapsed,AllocCPUS,ReqMem,MaxRSS,State
```

## Input

Two assembled genome FASTA files, ideally already assessed for completeness, contamination, and assembly accuracy. Example submission:

```bash
sbatch leptospira_ani.sh /path/to/query1.fasta /path/to/query2.fasta
```

The script reads positional arguments as `Q1` and `Q2`. The original script uses **relative output paths**, so launch it from a dedicated writable working directory to avoid mixing runs or overwriting previous results.

## Workflow

### 1. Download NCBI *Leptospira* reference assemblies

The script requests all available *Leptospira* genome assemblies using NCBI Datasets:

```bash
datasets download genome taxon Leptospira --include genome \
  --dehydrated --filename lepto.zip
unzip -q -o lepto.zip -d lepto_db
datasets rehydrate --directory lepto_db --max-workers 10
```

The script skips downloading if `lepto_db/ncbi_dataset` already exists. **Directory existence alone does not establish that a previous download finished successfully.** Verify that the assembly metadata and genome FASTA files exist and are nonempty before reusing the database. Record the download date and accession versions because NCBI collections change over time.

### 2. Prepare reference metadata and FASTA list

The script extracts accession and organism names from:

```text
lepto_db/ncbi_dataset/data/assembly_data_report.jsonl
```

It writes `lepto_species.tsv`, then finds reference genome files matching `*_genomic.fna` and writes their paths to `ref_list.txt`.

Some metadata fields may be unavailable in particular versions of the NCBI Datasets CLI; the supplied script falls back to accession and organism name. Verify column names before the pandas merge.

### 3. Estimate ANI using skani

```bash
printf '%s\n%s\n' "$Q1" "$Q2" > query_list.txt
skani dist --ql query_list.txt --rl ref_list.txt -t "$THREADS" -n 10 -o ani_raw.tsv
```

This compares both query assemblies against the reference genome collection and writes ANI and alignment-fraction statistics. Confirm the meaning of `-n 10` against the installed `skani dist --help`; retain this setting in the run metadata.

### 4. Join species names and rank matches

The embedded Python/pandas code:

1. Reads `ani_raw.tsv` and `lepto_species.tsv`.
2. Extracts `GCA_` or `GCF_` assembly accessions from reference file paths.
3. Joins ANI results to NCBI organism names.
4. Sorts hits by query and descending ANI.
5. Saves `ani_results_named.tsv`.
6. Prints the five highest-ANI matches for each query.

**Compatibility check:** The script expects `Ref_file`, `Query_file`, `ANI`, `Align_fraction_query`, and `Align_fraction_ref` in skani output. Check the actual header with `head -n 2 ani_raw.tsv` because names can vary across versions. Verify the metadata join did not produce missing species names.

## Output files

| Output | Contents |
|---|---|
| `lepto_db/` | Downloaded NCBI genome dataset |
| `lepto_species.tsv` | Assembly accessions and organism names |
| `ref_list.txt` | Reference genome FASTA paths |
| `query_list.txt` | Two query FASTA paths |
| `ani_raw.tsv` | Raw skani comparison results |
| `ani_results_named.tsv` | ANI results annotated with organism names |
| `lepto_ani_JOBID.out` | SLURM log and printed top matches |

## Interpreting species identification

- **ANI ≥95%** with substantial bidirectional aligned fraction supports a same-species assignment to a well-identified reference, but the threshold is approximate.
- Inspect both query and reference aligned fractions, not ANI alone. A short shared region can give a misleadingly high identity.
- Compare the top several reference matches. Conflicting high matches may indicate closely related species, taxonomic inconsistencies, or assembly issues.
- Below 95% ANI does **not** automatically demonstrate a novel species. It may indicate incomplete reference coverage, poor assembly, contamination, or a genuinely divergent taxon requiring additional evidence.
- Check assembly completeness, contamination, sequencing errors, and taxonomic provenance before final reporting.
- Where necessary, corroborate with type-strain comparisons, genome-based taxonomy and phylogenetic analysis.

## Important implementation notes

The supplied script is a working draft and should be reviewed before claiming fully automated, validated species identification:

1. Validate both query FASTA paths and reference count before invoking skani.
2. Ensure `lepto_db/` is complete, not just present.
3. Inspect `skani` output column names and confirm accession extraction.
4. Handle queries with no reported matches; the current Python code only prints groups present in the result table.
5. Do not interpret the highest ANI match without aligned fractions and taxonomic context.
6. Use a run-specific output directory to prevent overwriting `ani_raw.tsv` and other files.
7. Record the NCBI retrieval date, accession versions, database size, command lines, and tool versions.
8. Avoid stating that the entire NCBI collection was downloaded if the rehydration was incomplete or filtered.

## Reproducibility checklist

- [ ] Query FASTA provenance and QC recorded
- [ ] Reference retrieval date and accession versions recorded
- [ ] Dataset download and rehydration verified
- [ ] Tool versions recorded
- [ ] Raw and annotated ANI tables archived
- [ ] Aligned fractions reviewed for top hits
- [ ] Species calls independently assessed where ambiguous
- [ ] SLURM job ID, runtime and resource use recorded

## Author

**Rosemary Moyo** · University of Connecticut · GitHub: [Makiki69](https://github.com/Makiki69)
