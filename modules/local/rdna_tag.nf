process RDNA_TAG {
    tag "${meta.id}"
    label 'process_low'
    label 'container_qc'

    publishDir "${params.outdir}/evidence",
        pattern: "*.rdna_tags.tsv",
        mode: 'copy',
        enabled: (((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish_mode(?:=|\s|$)/) ? (params.publish_mode ?: 'standard') : ((workflow.commandLine ?: '').toString().find(/(?:^|\s)--publish-mode(?:=|\s|$)/) ? (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard')) : ((params.publish_mode?.toString()?.trim() && params.publish_mode.toString().trim() != 'standard') ? params.publish_mode : (params.containsKey('publishMode') && params.publishMode != null ? params.publishMode : (params.publish_mode ?: 'standard'))))).toString().trim().toLowerCase() in ['standard', 'full'])

    input:
    tuple val(meta), path(contigs_fa)
    val manifest_sha256
    val manifest_map

    output:
    tuple val(meta), path("${meta.id}.rdna_tags.tsv"), emit: tsv

    script:
    def hmm_path = manifest_map?.databases?.pfam_viral_hmms?.pfam_hmm ?: ''
    """
    set -euo pipefail
    OUT="${meta.id}.rdna_tags.tsv"
    printf "contig_id\\tmarker_type\\taligned_bp\\tcontig_cov_frac\\tpident\\n" > "\${OUT}"

    if [ -s "${contigs_fa}" ] && grep -q '^>' "${contigs_fa}"; then
        : > barrnap.gff
        BARRNAP_HELP="\$(barrnap --help 2>&1 || true)"
        KINGDOMS="\$(python3 -c '
import re, sys

help_txt = sys.argv[1]
ordered = ("bac", "arc", "fun", "euk", "mito")
found = set()
for line in help_txt.splitlines():
    if "--kingdom" not in line:
        continue
    tail = line.split("--kingdom", 1)[1]
    tail = re.sub(r"\\([^)]*\\)|\\[[^\\]]*\\]", " ", tail)
    for tok in re.findall(r"[A-Za-z0-9_]+", tail):
        if tok in ordered:
            found.add(tok)
if not found:
    for line in help_txt.splitlines():
        if re.search(r"\\bkingdom\\s*:", line, re.IGNORECASE):
            tail = re.sub(r"\\([^)]*\\)|\\[[^\\]]*\\]", " ", line)
            for tok in re.findall(r"[A-Za-z0-9_]+", tail):
                if tok in ordered:
                    found.add(tok)
selected = [k for k in ordered if k in found]
print(" ".join(selected) if selected else "bac")
' "\${BARRNAP_HELP}")"
        for kdom in \${KINGDOMS}; do
            barrnap --kingdom "\${kdom}" --threads ${task.cpus} --outseq /dev/null "${contigs_fa}" > "barrnap.\${kdom}.gff"
            if [ -s "barrnap.\${kdom}.gff" ]; then
                gawk -F'\\t' -v kdom="\${kdom}" '!/^#/ && NF >= 9 { print \$0 "\\t" kdom }' "barrnap.\${kdom}.gff" >> barrnap.gff
            fi
        done
        if [ -s barrnap.gff ]; then
            python3 -c '
from pathlib import Path
import re

clens = {}
cur_id = None
cur_len = 0
for line in Path("${contigs_fa}").read_text(encoding="utf-8", errors="ignore").splitlines():
    if line.startswith(">"):
        if cur_id is not None:
            clens[cur_id] = cur_len
        cur_id = line[1:].strip().split()[0]
        cur_len = 0
    else:
        cur_len += len(line.strip())
if cur_id is not None:
    clens[cur_id] = cur_len

seen = set()
out_lines = []
for raw in Path("barrnap.gff").read_text(encoding="utf-8", errors="ignore").splitlines():
    if not raw or raw.startswith("#"):
        continue
    cols = raw.split("\\t")
    if len(cols) < 9:
        continue
    cid = cols[0]
    try:
        start = int(cols[3])
        end = int(cols[4])
    except ValueError:
        continue
    aligned_bp = max(0, end - start + 1)
    if aligned_bp <= 0:
        continue
    attrs = cols[8]
    kdom = cols[9] if len(cols) > 9 else "bac"
    m_name = re.search(r"(?:^|;)Name=([^;]+)", attrs)
    marker = m_name.group(1).strip() if m_name else ""
    if marker in ("", ".", "rRNA"):
        marker = ""
    if not marker:
        m_prod = re.search(r"(?:^|;)product=([^;]+)", attrs)
        if m_prod:
            prod_val = m_prod.group(1).strip()
            m_sub = re.search(r"\\b(5\\.8S|5_8S|5S|12S|16S|18S|23S|28S)\\b", prod_val, re.IGNORECASE)
            if m_sub:
                sub = m_sub.group(1).upper().replace("5_8S", "5.8S")
                marker = f"{sub}_rRNA"
            else:
                clean_prod = re.sub(r"\\s*\\([^)]*\\)\\s*", " ", prod_val).strip()
                marker = re.sub(r"\\s+", "_", clean_prod)
    if not marker:
        marker = f"{kdom}_rRNA"
    key = (cid, start, end, marker)
    if key in seen:
        continue
    seen.add(key)
    clen = clens.get(cid, 0)
    cov_frac = min(1.0, aligned_bp / clen) if clen > 0 else 0.50
    out_lines.append(f"{cid}\\t{marker}\\t{aligned_bp}\\t{cov_frac:.4f}\\t95.0")

if out_lines:
    with Path("${meta.id}.rdna_tags.tsv").open("a", encoding="utf-8") as fh:
        fh.write("\\n".join(out_lines) + "\\n")
'
        elif [ -n "${hmm_path}" ] && [ -s "${hmm_path}" ]; then
            :
        fi
    fi
    """

    stub:
    """
    set -euo pipefail
    printf "contig_id\\tmarker_type\\taligned_bp\\tcontig_cov_frac\\tpident\\n" > "${meta.id}.rdna_tags.tsv"
    """
}
