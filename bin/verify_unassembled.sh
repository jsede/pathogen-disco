#!/usr/bin/env bash
set -euo pipefail

# Targeted alignment verification for unassembled k-mer candidates -> UNASSEMBLED_COLS TSV.
SAMPLE_ID=""
CANDIDATES_TSV=""
CANDIDATES_FA=""
NT_PREFIX=""
DMND_DB=""
THREADS="4"
OUT_TSV=""
STUB_MODE="false"

while [ $# -gt 0 ]; do
    case "$1" in
        --sample-id) SAMPLE_ID="$2"; shift 2 ;;
        --candidates-tsv) CANDIDATES_TSV="$2"; shift 2 ;;
        --candidates-fa) CANDIDATES_FA="$2"; shift 2 ;;
        --nt-prefix) NT_PREFIX="$2"; shift 2 ;;
        --dmnd-db) DMND_DB="$2"; shift 2 ;;
        --threads) THREADS="$2"; shift 2 ;;
        --out) OUT_TSV="$2"; shift 2 ;;
        --stub) STUB_MODE="true"; shift 1 ;;
        *) echo "Unknown arg: $1" >&2; exit 2 ;;
    esac
done

HEADER="sample_id\ttaxid\tscientific_name\tread_pairs\tdistinct_kmer_positions\tread_dispersion_kmer_bins\tverified_by_alignment\tbest_hit_taxid\tbest_pident\trpm_total_reads"
printf "%b\n" "${HEADER}" > "${OUT_TSV}"

if [ "${STUB_MODE}" = "true" ]; then
    if [ -n "${CANDIDATES_TSV}" ] && [ -s "${CANDIDATES_TSV}" ]; then
        awk -F'\t' -v sid="${SAMPLE_ID}" '
            NR == 1 { next }
            NF >= 5 {
                printf "%s\t%s\t%s\t%s\t%s\t%s\ttrue\t%s\t98.5\t%s\n", sid, $1, $2, $3, $4, $5, $1, $6
            }
        ' "${CANDIDATES_TSV}" >> "${OUT_TSV}"
    fi
    exit 0
fi

if [ ! -s "${CANDIDATES_TSV}" ] || [ "$(wc -l < "${CANDIDATES_TSV}")" -le 1 ]; then
    exit 0
fi

ALIGN_HITS="unasm_verify_hits.tsv"
: > "${ALIGN_HITS}"

if [ -s "${CANDIDATES_FA}" ] && [ -n "${NT_PREFIX}" ] && [ -e "${NT_PREFIX}.nal" -o -e "${NT_PREFIX}.nhr" -o -e "${NT_PREFIX}.00.nhr" ]; then
    blastn -task megablast \
        -db "${NT_PREFIX}" \
        -query "${CANDIDATES_FA}" \
        -max_hsps 1 \
        -max_target_seqs 5 \
        -evalue 1e-5 \
        -num_threads "${THREADS}" \
        -outfmt "6 qseqid staxids pident" > "${ALIGN_HITS}" || true
elif [ -s "${CANDIDATES_FA}" ] && [ -n "${DMND_DB}" ] && [ -s "${DMND_DB}" ]; then
    diamond blastx \
        --db "${DMND_DB}" \
        --query "${CANDIDATES_FA}" \
        --max-target-seqs 5 \
        --evalue 1e-5 \
        --threads "${THREADS}" \
        --outfmt 6 qseqid staxids pident > "${ALIGN_HITS}" || true
fi

if [ -s "${ALIGN_HITS}" ]; then
    awk -F'\t' -v sid="${SAMPLE_ID}" '
        BEGIN { OFS="\t" }
        NR == FNR {
            split($2, tx, ";");
            if (tx[1] != "" && $3 + 0 > best_pid[tx[1]] + 0) {
                best_pid[tx[1]] = $3 + 0;
                best_tax[tx[1]] = tx[1];
            }
            next
        }
        FNR == 1 { next }
        NF >= 6 {
            taxid = $1;
            sci = $2;
            rp = $3;
            kpos = $4;
            bins = $5;
            rpm = $6;
            if (taxid in best_pid) {
                print sid, taxid, sci, rp, kpos, bins, "true", best_tax[taxid], best_pid[taxid], rpm;
            } else {
                print sid, taxid, sci, rp, kpos, bins, "false", 0, "0.0", rpm;
            }
        }
    ' "${ALIGN_HITS}" "${CANDIDATES_TSV}" >> "${OUT_TSV}"
else
    awk -F'\t' -v sid="${SAMPLE_ID}" '
        BEGIN { OFS="\t" }
        NR == 1 { next }
        NF >= 6 {
            print sid, $1, $2, $3, $4, $5, "false", 0, "0.0", $6;
        }
    ' "${CANDIDATES_TSV}" >> "${OUT_TSV}"
fi
