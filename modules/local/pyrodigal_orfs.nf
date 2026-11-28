process PYRODIGAL_ORFS {
    tag "${meta.id}"
    label 'process_low'
    label 'container_align'

    input:
    tuple val(meta), path(contigs_fa)

    output:
    tuple val(meta), path(contigs_fa), path("${meta.id}.pyrodigal.gff"), path("${meta.id}.pyrodigal.faa"), emit: orfs

    script:
    """
    set -euo pipefail
    if [ -s "${contigs_fa}" ]; then
        pyrodigal-gv \\
            -i "${contigs_fa}" \\
            -f gff \\
            -o "${meta.id}.pyrodigal.gff" \\
            -a "${meta.id}.pyrodigal.faa" \\
            -p meta \\
            -j ${task.cpus}
    else
        printf "##gff-version 3\\n" > "${meta.id}.pyrodigal.gff"
        : > "${meta.id}.pyrodigal.faa"
    fi
    """

    stub:
    """
    set -euo pipefail
    python3 -c '
from pathlib import Path

contigs = []
cid = None
clen = 0
for raw in Path("${contigs_fa}").read_text(encoding="utf-8").splitlines():
    s = raw.strip()
    if not s:
        continue
    if s.startswith(">"):
        if cid is not None:
            contigs.append((cid, clen))
        cid = s[1:].split()[0]
        clen = 0
    else:
        clen += len(s)
if cid is not None:
    contigs.append((cid, clen))

gff_lines = ["##gff-version 3"]
faa_lines = []
# Emit coding ORFs on the first 2 contigs and leave contig >= 3 without ORFs for low-coding blastx rescue
for idx, (c_id, c_len) in enumerate(contigs):
    if idx >= 2 or c_len < 120:
        continue
    end_nt = min(c_len - (c_len % 3), 903 if idx == 0 else 603)
    start_nt = 4
    if end_nt - start_nt + 1 < 90:
        continue
    aa_len = (end_nt - start_nt + 1) // 3
    aa_seq = ("MASTKVLGDR" * ((aa_len // 10) + 1))[:aa_len]
    attr_id = f"{idx + 1}_1"
    gff_lines.append(f"{c_id}\\tpyrodigal-gv\\tCDS\\t{start_nt}\\t{end_nt}\\t120.5\\t+\\t0\\tID={attr_id};partial=00;start_type=ATG")
    faa_lines.append(f">{c_id}_1 # {start_nt} # {end_nt} # 1 # ID={attr_id};partial=00;start_type=ATG")
    faa_lines.append(aa_seq)

Path("${meta.id}.pyrodigal.gff").write_text("\\n".join(gff_lines) + "\\n", encoding="utf-8")
Path("${meta.id}.pyrodigal.faa").write_text(("\\n".join(faa_lines) + "\\n") if faa_lines else "", encoding="utf-8")
'
    """
}
