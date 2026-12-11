import csv
from pathlib import Path
import tempfile
import unittest

from blast_search import parse_ebi_hits, read_single_fasta, write_annotation_csv


SAMPLE_EBI_JSON = {
    "program": "blastp",
    "version": "BLASTP 2.16.0+",
    "command": "blastp -db uniprotkb_swissprot -matrix BLOSUM62",
    "dbs": [{"name": "uniprotkb_swissprot", "stype": "protein"}],
    "query_def": "NP_000509.1 hemoglobin subunit beta [Homo sapiens]",
    "query_len": 147,
    "hits": [
        {
            "hit_acc": "P68871",
            "hit_id": "HBB_HUMAN",
            "hit_os": "Homo sapiens",
            "hit_desc": "Hemoglobin subunit beta OS=Homo sapiens OX=9606 GN=HBB PE=1 SV=2",
            "hit_len": 147,
            "hit_hsps": [
                {
                    "hsp_bit_score": 305.1,
                    "hsp_expect": 2e-107,
                    "hsp_identity": 100.0,
                    "hsp_positives": 100.0,
                    "hsp_align_len": 147,
                    "hsp_gaps": 0,
                    "hsp_query_from": 1,
                    "hsp_query_to": 147,
                }
            ],
        },
        {
            "hit_acc": "B3EWC8",
            "hit_id": "HBB_TAMMR",
            "hit_os": "Tamias merriami",
            "hit_desc": "Hemoglobin subunit beta OS=Tamias merriami OX=12345 PE=1 SV=1",
            "hit_len": 146,
            "hit_hsps": [
                {
                    "hsp_bit_score": 260.8,
                    "hsp_expect": 6.8e-90,
                    "hsp_identity": 85.6,
                    "hsp_positives": 85.6,
                    "hsp_align_len": 146,
                    "hsp_gaps": 0,
                    "hsp_query_from": 2,
                    "hsp_query_to": 147,
                }
            ],
        },
    ],
}


class TestBlastSearch(unittest.TestCase):
    def test_read_single_fasta(self) -> None:
        with tempfile.TemporaryDirectory() as tmpdir:
            fasta = Path(tmpdir) / "q.fasta"
            fasta.write_text(">seq1 test\nMVHLT\nPEEKS\n", encoding="utf-8")
            header, seq = read_single_fasta(fasta)
            self.assertEqual(header, "seq1 test")
            self.assertEqual(seq, "MVHLTPEEKS")

    def test_parse_ebi_hits_and_write_csv(self) -> None:
        meta, rows = parse_ebi_hits(SAMPLE_EBI_JSON)
        self.assertEqual(meta["program"], "blastp")
        self.assertEqual(len(rows), 2)

        self.assertEqual(rows[0]["accession"], "P68871")
        self.assertEqual(rows[0]["gene"], "HBB")
        self.assertEqual(rows[0]["description"], "Hemoglobin subunit beta")
        self.assertEqual(rows[0]["query_cover_pct"], 100.0)

        self.assertEqual(rows[1]["gene"], "")
        self.assertEqual(rows[1]["query_cover_pct"], 99.32)

        with tempfile.TemporaryDirectory() as tmpdir:
            out_csv = Path(tmpdir) / "table.csv"
            write_annotation_csv(rows, out_csv)
            with out_csv.open("r", encoding="utf-8") as handle:
                parsed = list(csv.DictReader(handle))
            self.assertEqual(len(parsed), 2)
            self.assertEqual(parsed[0]["entry_id"], "HBB_HUMAN")
            self.assertEqual(parsed[1]["organism"], "Tamias merriami")


if __name__ == "__main__":
    unittest.main()
