"""Optional Native Zero-Reference Protein / Ortholog Annotation Bridge via PARALLAX."""
from __future__ import annotations
from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple
import csv
import os
import tempfile


@dataclass
class ProteinAnnotation:
    transcript_id: str
    protein_id: str
    pident: float
    aln_len: int
    qstart: int
    qend: int
    sstart: int
    send: int
    evalue: float
    bitscore: float
    transcript_len: int
    qcov: float
    phasing_certified: bool = True


def _parse_fasta_metadata(fasta_path: str) -> Dict[str, Tuple[int, bool]]:
    meta: Dict[str, Tuple[int, bool]] = {}
    cur_id = None
    cur_len = 0
    cur_cert = True
    with open(fasta_path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if cur_id is not None:
                    meta[cur_id] = (cur_len, cur_cert)
                parts = line[1:].split()
                cur_id = parts[0]
                cur_len = 0
                cur_cert = True
                for tok in parts[1:]:
                    if tok.startswith("unphased_bridges="):
                        try:
                            cur_cert = int(tok.split("=")[1]) == 0
                        except ValueError:
                            cur_cert = True
            else:
                cur_len += len(line)
    if cur_id is not None:
        meta[cur_id] = (cur_len, cur_cert)
    return meta


def annotate_with_parallax(
    transcripts_fasta: str,
    protein_db_fasta: str,
    out_tsv: Optional[str] = None,
    evalue_cutoff: float = 1e-5,
    top_k: int = 1,
    device: str = "auto",
) -> List[ProteinAnnotation]:
    """Annotate assembled transcripts directly against a protein FASTA via `parallax-align`."""
    try:
        import parallax
    except ImportError as exc:
        raise ImportError(
            "Optional dependency `parallax-align` is not installed. "
            "Install with: `pip install parallax-align` (or `pip install weft-asm[annotate]`)."
        ) from exc

    if not os.path.exists(transcripts_fasta):
        raise FileNotFoundError(f"Transcript FASTA not found: {transcripts_fasta}")
    if not os.path.exists(protein_db_fasta):
        raise FileNotFoundError(f"Protein database FASTA not found: {protein_db_fasta}")

    tx_meta = _parse_fasta_metadata(transcripts_fasta)
    if not tx_meta:
        return []

    annotations: List[ProteinAnnotation] = []
    with tempfile.TemporaryDirectory(prefix="weft_parallax_") as td:
        idx_dir = os.path.join(td, "plx_idx")
        raw_out = os.path.join(td, "hits.tsv")
        idx = parallax.index(protein_db_fasta, idx_dir, device=device)
        parallax.blastx(
            query_fasta=transcripts_fasta,
            db=idx,
            out_tsv=raw_out,
            device=device,
            evalue=evalue_cutoff,
            max_target_seqs=max(top_k, 5),
        )
        per_tx: Dict[str, List[ProteinAnnotation]] = {}
        if os.path.exists(raw_out):
            with open(raw_out) as f:
                for line in f:
                    if not line.strip() or line.startswith("#"):
                        continue
                    cols = line.strip().split("\t")
                    if len(cols) < 12:
                        continue
                    qseqid, sseqid = cols[0], cols[1]
                    pident = float(cols[2])
                    aln_len = int(cols[3])
                    qstart, qend = int(cols[6]), int(cols[7])
                    sstart, send = int(cols[8]), int(cols[9])
                    evalue = float(cols[10])
                    bitscore = float(cols[11])
                    if evalue > evalue_cutoff:
                        continue
                    tlen, cert = tx_meta.get(qseqid, (max(qstart, qend), True))
                    # 1-based inclusive BLAST coordinates: span is abs(qend - qstart) + 1
                    qcov = min(1.0, (abs(qend - qstart) + 1.0) / max(float(tlen), 1.0))
                    ann = ProteinAnnotation(
                        transcript_id=qseqid,
                        protein_id=sseqid,
                        pident=pident,
                        aln_len=aln_len,
                        qstart=qstart,
                        qend=qend,
                        sstart=sstart,
                        send=send,
                        evalue=evalue,
                        bitscore=bitscore,
                        transcript_len=tlen,
                        qcov=qcov,
                        phasing_certified=cert,
                    )
                    per_tx.setdefault(qseqid, []).append(ann)

        for qid in sorted(per_tx.keys()):
            hits = sorted(per_tx[qid], key=lambda h: (-h.bitscore, h.evalue))
            annotations.extend(hits[:top_k])

    if out_tsv:
        os.makedirs(os.path.dirname(os.path.abspath(out_tsv)), exist_ok=True)
        with open(out_tsv, "w", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow([
                "transcript_id", "protein_id", "pident", "aln_len",
                "qstart", "qend", "sstart", "send", "evalue", "bitscore",
                "transcript_len", "qcov", "phasing_certified",
            ])
            for a in annotations:
                w.writerow([
                    a.transcript_id, a.protein_id, f"{a.pident:.2f}", a.aln_len,
                    a.qstart, a.qend, a.sstart, a.send, f"{a.evalue:.3e}", f"{a.bitscore:.1f}",
                    a.transcript_len, f"{a.qcov:.4f}", int(a.phasing_certified),
                ])

    return annotations
