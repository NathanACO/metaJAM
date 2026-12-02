#!/bin/bash
# Usage: ./kraken2_parallele_memory_mapping.sh <list_fq> <outdir> <k2_db> <label> [old_label] [threads] [parallel_jobs]

# --- Argument parsing ---
list_fq="${1:?Error: list_fq not provided}"
outdir="${2:?Error: outdir not provided}"
k2_db="${3:?Error: k2_db not provided}"
label="${4:?Error: label not provided}"
old_label="${5:-}"          # optional, default empty
threads="${6:-1}"           # optional, default 1
parallel_jobs="${7:-4}"     # optional, default 4

export outdir k2_db label old_label threads

# --- Validate inputs ---
if [[ ! -r "$list_fq" ]]; then
    echo "Error: $list_fq not found or not readable." >&2
    exit 1
fi
if [[ ! -d "$k2_db" ]]; then
    echo "Error: database path $k2_db not found." >&2
    exit 1
fi

# --- Function ---
run_kraken2() {
    local reads="$1"
    local data_from
    data_from=$(dirname "$reads")
    local name
    name=$(basename "$reads" \
    | sed 's/\.fastq\.gz$//' \
    | sed "s/_${old_label}$//" \
    | sed 's/_unclas$//' \
    | sed 's/\.merged$//')

    # local tmp_db="/tmp/$(basename "$k2_db")"

    local pre="$outdir/${name}_${label}"

    # A missing input is an error (likely a wrong path), not an empty sample
    if [[ ! -e "$reads" ]]; then
        echo "Error: input fastq not found: $reads" >&2
        return 1
    fi

    # Skip empty samples (0-byte file, or gzip that decompresses to nothing)
    # and write empty placeholders for every output the KRAKEN2 process expects
    if [[ ! -s "$reads" ]] || [[ -z "$(gzip -dcf "$reads" 2>/dev/null | head -c 1)" ]]; then
        echo "SKIPPING empty sample, writing empty kraken2 outputs: $reads" >&2
        local f
        for f in clas.fastq unclas.fastq output.txt report.txt; do
            : | gzip -c > "${pre}_${f}.gz"
        done
        return 0
    fi

    kraken2 \
        --db "$k2_db" \
        --report "${pre}_report.txt" \
        --report-minimizer-data \
        --gzip-compressed \
        --threads "$threads" \
        --output "${pre}_output.txt" \
        --classified-out "${pre}_clas.fastq" \
        --unclassified-out "${pre}_unclas.fastq" \
        --memory-mapping \
        "$reads" \
        || { echo "Error: kraken2 failed on $reads" >&2; return 1; }

    # -f: overwrite existing .gz on reruns; -p: don't oversubscribe CPUs
    pigz -f -p "$threads" \
        "${pre}_clas.fastq" "${pre}_unclas.fastq" \
        "${pre}_output.txt" "${pre}_report.txt" \
        || { echo "Error: pigz failed for $reads" >&2; return 1; }
}
export -f run_kraken2

# --- Copy DB to /tmp (once, before parallel jobs) ---
# tmp_db="/tmp/$(basename "$k2_db")"
# mkdir -p "$tmp_db"
# cp -r "$k2_db"/*.k2d "$tmp_db/"

mkdir -p "$outdir"

# --- Run in parallel ---
# pass the path as an argument ($1) rather than splicing it into the code;
# xargs exits 123 if any sample failed, which fails the script
xargs -P "$parallel_jobs" -I {} bash -c 'run_kraken2 "$1"' _ {} < "$list_fq"
