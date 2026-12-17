#!/bin/bash
#SBATCH --job-name=lepto_ani
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=lepto_ani_%j.out
#SBATCH --qos=general


# Species ID for two genomes by ANI against every Leptospira assembly in NCBI.
# Usage:  sbatch leptospira_ani.sh query1.fasta query2.fasta
# Rule of thumb: ANI >= 95% (with decent aligned fraction) = same species.

set -euo pipefail
Q1=${1:?give query1.fasta}
Q2=${2:?give query2.fasta}
THREADS=${SLURM_CPUS_PER_TASK:-8}

# One-time setup in your Python/conda env (skip if already installed):
#   conda install -y -c conda-forge -c bioconda ncbi-datasets-cli skani pandas

# 1. Download all Leptospira genomes (dehydrated = fast, then fetch sequences)
if [ ! -d lepto_db/ncbi_dataset ]; then
  datasets download genome taxon Leptospira --include genome \
      --dehydrated --filename lepto.zip
  unzip -q -o lepto.zip -d lepto_db
  datasets rehydrate --directory lepto_db --max-workers 10
fi

# 2. Accession -> species table, and list of reference FASTAs
dataformat tsv genome --inputfile lepto_db/ncbi_dataset/data/assembly_data_report.jsonl \
    --fields accession,organism-name,assminfo-type-material-display-text 2>/dev/null \
    > lepto_species.tsv || \
dataformat tsv genome --inputfile lepto_db/ncbi_dataset/data/assembly_data_report.jsonl \
    --fields accession,organism-name > lepto_species.tsv
find lepto_db/ncbi_dataset/data -name "*_genomic.fna" > ref_list.txt
echo "Reference genomes: $(wc -l < ref_list.txt)"

# 3. ANI with skani (much faster than fastANI, same accuracy range)
printf "%s\n%s\n" "$Q1" "$Q2" > query_list.txt
skani dist --ql query_list.txt --rl ref_list.txt -t "$THREADS" -n 10 -o ani_raw.tsv

# 4. Add species names and print top hits per query
python - <<'EOF'
import pandas as pd, re
ani = pd.read_csv("ani_raw.tsv", sep="\t")
sp  = pd.read_csv("lepto_species.tsv", sep="\t")
sp.columns = ["accession", "species"] + list(sp.columns[2:])
ani["accession"] = ani["Ref_file"].str.extract(r"(GC[AF]_\d+\.\d+)")
out = ani.merge(sp, on="accession", how="left")
cols = ["Query_file", "accession", "species", "ANI",
        "Align_fraction_query", "Align_fraction_ref"] + list(sp.columns[2:])
out = out[cols].sort_values(["Query_file", "ANI"], ascending=[True, False])
out.to_csv("ani_results_named.tsv", sep="\t", index=False)
for q, g in out.groupby("Query_file"):
    best = g.iloc[0]
    call = best["species"] if best["ANI"] >= 95 else "no species >=95% ANI (possible new species)"
    print(f"\n=== {q} ===\nCall: {call}  (ANI {best['ANI']:.2f}%)")
    print(g.head(5).to_string(index=False))
EOF
