# Database Search and Annotation

This project runs a `blastp` search on a public protein query sequence, logs the exact search parameters, saves the raw hit data, builds a clean annotation table, and interprets what the matches actually mean biologically.

## Query & Search Setup

- **Query sequence:** [`data/query_hbb.fasta`](data/query_hbb.fasta) — `NP_000509.1` (*Homo sapiens* hemoglobin subunit beta, 147 aa), downloaded from NCBI Protein.
- **Database:** `uniprotkb_swissprot` (curated UniProtKB/Swiss-Prot release dated `2026-11-02` in job metadata), queried via the EMBL-EBI NCBI BLAST REST API (`BLASTP 2.16.0+`).
- **Recorded parameters:** saved in [`results/search_params.json`](results/search_params.json):
  - Program: `blastp` (`stype=protein`)
  - Matrix: `BLOSUM62`
  - E-value threshold: `1e-5`
  - Max hits / alignments: `100`
  - Low-complexity filter / composition stats (server command): `-seg no -comp_based_stats F`
  - Job ID: `ncbiblast-R20261211-180409-0120-12789552-p1m`

### Why these choices?

I switched from NCBI's web CGI endpoint to EMBL-EBI's `ncbiblast` REST API after NCBI's queue sat in `WAITING` for over 15 minutes; EBI runs the same `BLASTP 2.16.0+` engine against Swiss-Prot and returns full JSON in ~10 seconds.

I chose **Swiss-Prot** instead of `nr` because `nr` floods the top 100 hits with redundant partial/predicted primate entries and identical isoforms. Swiss-Prot gives reviewed protein entries with reliable gene symbols and organism tags. I also bumped `--max-hits` from `20` to `100` after noticing that the top 20 hits were exclusively primate `HBB` sequences — expanding to 100 brought in non-primate mammals and human `HBD` paralogs, which makes the biological comparison much more informative.

## Best Matches (Annotation Table)

The full 100-hit table is in [`results/annotation_table.csv`](results/annotation_table.csv) (and raw server JSON in [`results/blast_raw.json`](results/blast_raw.json)). Below is a representative subset of the strongest hits across great apes, monkeys, paralogs, and other mammals:

| Rank | Accession | Entry | Gene | Organism | Length | Cover | Identity | Bit Score | E-value |
|---:|---|---|---|---|---:|---:|---:|---:|---:|
| 1 | `P68873` | `HBB_PANTR` | `HBB` | *Pan troglodytes* | 147 | 100.00% | 100.0% | 305.1 | `2e-107` |
| 2 | `P68872` | `HBB_PANPA` | `HBB` | *Pan paniscus* | 147 | 100.00% | 100.0% | 305.1 | `2e-107` |
| 3 | `P68871` | `HBB_HUMAN` | `HBB` | *Homo sapiens* | 147 | 100.00% | 100.0% | 305.1 | `2e-107` |
| 4 | `P02024` | `HBB_GORGO` | `HBB` | *Gorilla gorilla gorilla* | 147 | 100.00% | 99.3% | 303.9 | `5.9e-107` |
| 5 | `P02025` | `HBB_HYLLA` | `HBB` | *Hylobates lar* | 146 | 99.32% | 98.6% | 297.7 | `1.6e-104` |
| 25 | `P02026` | `HBB_MACMU` | `HBB` | *Macaca mulatta* | 146 | 99.32% | 94.5% | 288.9 | `5e-101` |
| 39 | `P61775` | `HBD_PONPY` | `HBD` | *Pongo pygmaeus* | 147 | 100.00% | 93.9% | 285.8 | `8.7e-100` |
| 43 | `P02042` | `HBD_HUMAN` | `HBD` | *Homo sapiens* | 147 | 100.00% | 93.2% | 284.6 | `2.5e-99` |
| 47 | `P68046` | `HBB_ODORO` | `HBB` | *Odobenus rosmarus divergens* | 146 | 99.32% | 91.8% | 280.4 | `1.1e-97` |
| 72 | `P02057` | `HBB_RABIT` | `HBB1` | *Oryctolagus cuniculus* | 147 | 100.00% | 90.5% | 274.6 | `2.3e-95` |
| 86 | `P18984` | `HBB_BALAC` | `HBB` | *Balaenoptera acutorostrata* | 146 | 99.32% | 90.4% | 270.4 | `1.1e-93` |
| 95 | `B3EWC8` | `HBB_TAMMR` | — | *Tamias merriami* | 146 | 99.32% | 85.6% | 260.8 | `6.8e-90` |

## Interpretation of the Hits

1. **Identity confirmation and ape conservation:** Ranks 1–3 (`HBB_PANTR`, `HBB_PANPA`, `HBB_HUMAN`) are all tied at `100.0%` identity, bit score `305.1`, and `E = 2e-107`. Chimpanzee and bonobo appear before human purely because of accession tie-breaking order in the database — biologically, the amino acid sequence of beta-globin is completely unchanged across *Homo* and *Pan*, and differs by only a single residue in gorilla (`99.3%` identity).
2. **Why many hits are 146 aa (`99.32%` coverage) instead of 147 aa:** Great apes and several translated cDNA entries are 147 aa, whereas many Old World monkeys, carnivores, and rodents are 146 aa (`query_from = 2` to `147`). In mature hemoglobin beta chains, the N-terminal initiator methionine (`M1`) is post-translationally cleaved, so older Swiss-Prot entries sequenced directly from purified protein start at valine-2 rather than methionine-1. It is a database curation difference, not a real deletion in those species.
3. **Paralogs outscoring distant orthologs (`HBD` vs. non-primate `HBB`):** Rank 43 is human hemoglobin subunit delta (`HBD_HUMAN`, `93.2%` identity, `E = 2.5e-99`), and orangutan/chimpanzee `HBD` appear at ranks 39–42 (`93.9%`). Those primate `HBD` paralogs score higher against human `HBB` than true `HBB` orthologs from walrus (`91.8%`), rabbit (`90.5%`), or minke whale (`90.4%`). Taking only the top hit or sorting blindly by E-value without checking the `gene` column (`HBB` vs `HBD`) would mix paralogs with orthologs.
4. **Strong purifying selection and metadata quirks:** Across all 100 placental mammals in the result set, alignments have `0` gaps (`align_len` 144–147 aa) and stay above `84.7%` identity (`E <= 2.8e-89`), reflecting tight structural constraints around heme binding and the alpha/beta tetramer interface. On the technical side, two valid squirrel hits (`B3EWC8` and `B3EWD0`) have an empty `gene` column because their Swiss-Prot description lines omit the `GN=` tag, which is a reminder to handle missing metadata fields gracefully when parsing public records.

## How to Run

Requires Python 3.10+ (standard library only).

Run a live search on the query FASTA:

```bash
python blast_search.py data/query_hbb.fasta --max-hits 100
```

Or rebuild [`results/annotation_table.csv`](results/annotation_table.csv) offline from the saved raw JSON:

```bash
python blast_search.py --from-json results/blast_raw.json
```

Run the unit tests:

```bash
python -m unittest discover -s tests -v
```
