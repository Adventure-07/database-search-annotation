#!/usr/bin/env python3
"""Run NCBI BLAST via the EMBL-EBI REST API and export raw hits + annotation table."""

import argparse
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request

EBI_BLAST_BASE = "https://www.ebi.ac.uk/Tools/services/rest/ncbiblast"


def read_single_fasta(path: Path) -> tuple[str, str]:
    """Read the first FASTA record and return (header, sequence)."""
    header = ""
    seq_lines = []
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header:
                break
            header = line[1:].strip()
        else:
            if not header:
                raise ValueError(f"Sequence data found before FASTA header in {path}")
            seq_lines.append("".join(line.split()))
    if not header or not seq_lines:
        raise ValueError(f"No valid FASTA record found in {path}")
    return header, "".join(seq_lines)


def submit_ebi_blast(
    fasta_text: str,
    email: str,
    program: str,
    database: str,
    evalue: str,
    max_hits: int,
    matrix: str = "BLOSUM62",
) -> str:
    """Submit a BLAST job to EMBL-EBI and return the job ID."""
    payload = urllib.parse.urlencode(
        {
            "email": email,
            "program": program,
            "stype": "protein",
            "database": database,
            "matrix": matrix,
            "exp": evalue,
            "alignments": str(max_hits),
            "scores": str(max_hits),
            "sequence": fasta_text,
        }
    ).encode("utf-8")
    req = urllib.request.Request(f"{EBI_BLAST_BASE}/run", data=payload, method="POST")
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            return resp.read().decode("utf-8").strip()
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"EBI BLAST submission failed ({exc.code}): {body}") from exc


def wait_for_ebi_job(job_id: str, timeout_sec: int = 120) -> None:
    """Poll EBI BLAST job status until FINISHED or error."""
    deadline = time.monotonic() + timeout_sec
    while time.monotonic() < deadline:
        with urllib.request.urlopen(f"{EBI_BLAST_BASE}/status/{job_id}", timeout=20) as resp:
            status = resp.read().decode("utf-8").strip()
        print(f"  status: {status}", flush=True)
        if status == "FINISHED":
            return
        if status in {"ERROR", "FAILURE", "NOT_FOUND"}:
            raise RuntimeError(f"EBI BLAST job {job_id} ended with status: {status}")
        time.sleep(3)
    raise TimeoutError(f"EBI BLAST job {job_id} did not finish within {timeout_sec}s.")


def fetch_ebi_json(job_id: str) -> dict:
    """Download parsed JSON result for a finished EBI BLAST job."""
    with urllib.request.urlopen(f"{EBI_BLAST_BASE}/result/{job_id}/json", timeout=30) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _clean_ebi_description(desc: str) -> tuple[str, str]:
    """Split UniProt description into (protein_name, gene_name)."""
    gene_match = re.search(r"\bGN=([^\s]+)", desc)
    gene = gene_match.group(1) if gene_match else ""
    protein = re.split(r"\s+OS=", desc, maxsplit=1)[0].strip()
    return protein, gene


def parse_ebi_hits(blast_json: dict) -> tuple[dict, list[dict]]:
    """Extract search metadata and hit summary rows from EBI BLAST JSON."""
    query_len = int(blast_json.get("query_len", 0))
    meta = {
        "program": blast_json.get("program", ""),
        "version": blast_json.get("version", ""),
        "command": blast_json.get("command", ""),
        "database": blast_json.get("dbs", []),
        "query_def": blast_json.get("query_def", ""),
        "query_len": query_len,
    }

    rows = []
    for idx, hit in enumerate(blast_json.get("hits", []), start=1):
        hsps = hit.get("hit_hsps", [])
        if not hsps:
            continue
        top = hsps[0]
        align_len = int(top["hsp_align_len"])
        q_start = int(top["hsp_query_from"])
        q_end = int(top["hsp_query_to"])
        query_cover = (abs(q_end - q_start) + 1) / query_len * 100.0 if query_len else 0.0
        ident_pct = float(top["hsp_identity"])
        pos_pct = float(top.get("hsp_positives", ident_pct))
        protein_name, gene_name = _clean_ebi_description(hit.get("hit_desc", ""))

        rows.append(
            {
                "rank": idx,
                "accession": hit.get("hit_acc", ""),
                "entry_id": hit.get("hit_id", ""),
                "gene": gene_name,
                "organism": hit.get("hit_os", ""),
                "description": protein_name,
                "hit_len": int(hit.get("hit_len", 0)),
                "query_cover_pct": round(query_cover, 2),
                "identity_pct": round(ident_pct, 2),
                "positives_pct": round(pos_pct, 2),
                "align_len": align_len,
                "gaps": int(top.get("hsp_gaps", 0)),
                "bit_score": round(float(top["hsp_bit_score"]), 1),
                "evalue": float(top["hsp_expect"]),
            }
        )

    return meta, rows


def write_annotation_csv(rows: list[dict], out_path: Path) -> None:
    """Save parsed hits to a CSV annotation table."""
    if not rows:
        raise ValueError("No hits found to write.")
    fieldnames = [
        "rank",
        "accession",
        "entry_id",
        "gene",
        "organism",
        "description",
        "hit_len",
        "query_cover_pct",
        "identity_pct",
        "positives_pct",
        "align_len",
        "gaps",
        "bit_score",
        "evalue",
    ]
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with out_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row[k] for k in fieldnames})


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Search UniProtKB/Swiss-Prot with NCBI BLAST (via EMBL-EBI REST) and export an annotation CSV."
    )
    parser.add_argument(
        "query_fasta",
        type=Path,
        nargs="?",
        default=Path("data/query_hbb.fasta"),
        help="Input FASTA query file (default: data/query_hbb.fasta).",
    )
    parser.add_argument("--email", default="jaghannathan04092006@gmail.com", help="Email required by EBI REST API.")
    parser.add_argument("--program", default="blastp", help="BLAST program (default: blastp).")
    parser.add_argument("--database", default="uniprotkb_swissprot", help="Target database (default: uniprotkb_swissprot).")
    parser.add_argument("--evalue", default="1e-5", help="E-value threshold (default: 1e-5).")
    parser.add_argument("--max-hits", type=int, default=20, help="Max alignments/scores (default: 20).")
    parser.add_argument("--matrix", default="BLOSUM62", help="Substitution matrix (default: BLOSUM62).")
    parser.add_argument(
        "--from-json",
        type=Path,
        default=None,
        help="Re-generate annotation CSV from a saved blast_raw.json without re-running the remote search.",
    )
    parser.add_argument(
        "--out-dir",
        type=Path,
        default=Path("results"),
        help="Output directory (default: results).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw_json_path = args.out_dir / "blast_raw.json"
    params_path = args.out_dir / "search_params.json"
    table_path = args.out_dir / "annotation_table.csv"

    if args.from_json is not None:
        blast_json = json.loads(args.from_json.read_text(encoding="utf-8"))
        job_id = "offline-reparse"
    else:
        if not args.query_fasta.is_file():
            print(f"Error: query file not found: {args.query_fasta}", file=sys.stderr)
            return 1
        header, seq = read_single_fasta(args.query_fasta)
        fasta_payload = f">{header}\n{seq}\n"
        print(f"Submitting {args.program} against {args.database} for: {header}", flush=True)
        job_id = submit_ebi_blast(
            fasta_text=fasta_payload,
            email=args.email,
            program=args.program,
            database=args.database,
            evalue=args.evalue,
            max_hits=args.max_hits,
            matrix=args.matrix,
        )
        print(f"Job ID: {job_id}. Waiting for results...", flush=True)
        wait_for_ebi_job(job_id)
        blast_json = fetch_ebi_json(job_id)
        raw_json_path.write_text(json.dumps(blast_json, indent=2), encoding="utf-8")

    meta, rows = parse_ebi_hits(blast_json)
    write_annotation_csv(rows, table_path)

    recorded = {
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "service": "EMBL-EBI NCBI BLAST REST API",
        "job_id": job_id,
        "query_file": str(args.query_fasta),
        "parameters": {
            "program": args.program,
            "stype": "protein",
            "database": args.database,
            "matrix": args.matrix,
            "evalue_threshold": args.evalue,
            "max_hits": args.max_hits,
        },
        "result_metadata": meta,
    }
    params_path.write_text(json.dumps(recorded, indent=2), encoding="utf-8")

    print(f"Saved {len(rows)} hits to {table_path}")
    print(f"Saved search parameters to {params_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
