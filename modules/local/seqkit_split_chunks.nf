process SEQKIT_SPLIT_CHUNKS {
    tag "${meta.id}"
    label 'process_tiny'
    label 'container_align'

    input:
    tuple val(meta), path(contigs_fa), path(orfs_aa_fa), path(low_coding_fa)

    output:
    tuple val(meta), path("chunks_contigs/*.fa"), path("chunks_blastp/*.fa"), path("chunks_blastx/*.fa"), path("chunks_cdd/*.fa"), emit: chunks

    script:
    """
    set -euo pipefail
    mkdir -p chunks_contigs chunks_blastp chunks_blastx chunks_cdd

    if [ -s "${contigs_fa}" ]; then
        seqkit split2 -s ${params.blast_chunk_size} -O chunks_contigs -e .fa "${contigs_fa}"
    else
        : > chunks_contigs/empty.part_001.fa
    fi

    if [ -s "${orfs_aa_fa}" ]; then
        seqkit split2 -s ${params.diamond_blastp_chunk_size} -O chunks_blastp -e .fa "${orfs_aa_fa}"
        seqkit split2 -s ${params.cdd_chunk_size} -O chunks_cdd -e .fa "${orfs_aa_fa}"
    else
        : > chunks_blastp/empty.part_001.fa
        : > chunks_cdd/empty.part_001.fa
    fi

    if [ -s "${low_coding_fa}" ]; then
        seqkit split2 -s ${params.diamond_blastx_chunk_size} -O chunks_blastx -e .fa "${low_coding_fa}"
    else
        : > chunks_blastx/empty.part_001.fa
    fi
    """

    stub:
    """
    set -euo pipefail
    mkdir -p chunks_contigs chunks_blastp chunks_blastx chunks_cdd
    python3 -c '
from pathlib import Path

def split_fa(src: Path, out_dir: Path, chunk_size: int) -> None:
    if not src.exists() or src.stat().st_size == 0:
        (out_dir / "empty.part_001.fa").write_text("", encoding="utf-8")
        return
    records = []
    hdr = None
    buf = []
    for raw in src.read_text(encoding="utf-8").splitlines():
        s = raw.strip()
        if not s:
            continue
        if s.startswith(">"):
            if hdr is not None:
                records.append(hdr + "\\n" + "\\n".join(buf) + "\\n")
            hdr = s
            buf = []
        else:
            buf.append(s)
    if hdr is not None:
        records.append(hdr + "\\n" + "\\n".join(buf) + "\\n")
    if not records:
        (out_dir / "empty.part_001.fa").write_text("", encoding="utf-8")
        return
    for i in range(0, len(records), max(1, chunk_size)):
        part_idx = (i // max(1, chunk_size)) + 1
        (out_dir / f"{src.stem}.part_{part_idx:03d}.fa").write_text("".join(records[i:i+chunk_size]), encoding="utf-8")

split_fa(Path("${contigs_fa}"), Path("chunks_contigs"), ${params.blast_chunk_size})
split_fa(Path("${orfs_aa_fa}"), Path("chunks_blastp"), ${params.diamond_blastp_chunk_size})
split_fa(Path("${low_coding_fa}"), Path("chunks_blastx"), ${params.diamond_blastx_chunk_size})
split_fa(Path("${orfs_aa_fa}"), Path("chunks_cdd"), ${params.cdd_chunk_size})
'
    """
}
