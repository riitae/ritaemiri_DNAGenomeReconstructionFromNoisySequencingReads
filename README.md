# DNA GENOME RECONSTRUCTION FROM NOISY SEQUENCING READS

Projekt për lëndën **Dizajni dhe Analiza e Algoritmeve (DAA)**.

Programi merr shumë copa të shkurtra ADN-je (reads), të përziera, me gabime,
nga të dy zinxhirët dhe me duplikate, dhe:

1. rindërton sekuencën origjinale të ADN-së (contigs),
2. korrigjon gabimet e sekuencimit me votim (consensus),
3. gjen mutacionet (SNP, insertime, delecione) kundrejt një genomi referencë,
4. raporton statistikat: reads të përdorura, mbivendosjet, cilësinë mesatare,
   gjatësinë e rindërtimit, kohën dhe memorien.

## Instalimi

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
pytest                      # 36 teste
```

## Përdorimi

```bash
# 1. krijo të dhëna testuese (me të vërtetën e njohur)
python scripts/simulate.py --preset small --out data/small

# 2. ekzekuto gjithë programin
python scripts/assemble.py --reads data/small/reads.fastq \
                           --reference data/small/reference.fasta \
                           --out results/small

# 3. krahaso me të vërtetën
python scripts/evaluate.py --data data/small --results results/small

# 4. eksperimentet e shkallëzueshmërisë dhe të parametrave (grafikët)
python scripts/scalability.py
```

Parametrat (k, w, min_overlap, max_error_rate etj.) janë te `config.yaml`
dhe mund të ndryshohen edhe nga komanda: `--k 17 --min-overlap 60 --max-error-rate 0.1`.

Reads mund të jenë FASTQ (me quality scores) ose FASTA (pa quality).

## Rezultatet që krijon `assemble.py`

| File | Përmbajtja |
|---|---|
| `assembly.fasta` | ADN-ja e rindërtuar (contigs pas korrigjimit) |
| `variants.csv` | mutacionet e gjetura (pozicioni, lloji, depth, support, PASS/LOW) |
| `report.txt` | raport i lexueshëm: statistikat, koha dhe memoria për çdo hap, mutacionet |
| `stats.json` | të njëjtat statistika për programe të tjera |

## Struktura

```
src/assembler/
  seq_utils.py      reverse complement, k-mer me rolling hash
  io_utils.py       FASTA / FASTQ / CSV / JSON
  simulator.py      të dhëna testuese me mutacione dhe gabime të njohura
  preprocess.py     heqja e duplikateve
  index.py          indeksi me minimizers
  candidates.py     çiftet kandidate me diagonal voting
  alignment.py      banded edit distance për mbivendosjet
  overlap_graph.py  grafi i mbivendosjeve
  simplify.py       transitive reduction, weak edges, tips, bubbles
  assembly.py       ndërtimi i contigs (greedy, ndalon te repeats)
  consensus.py      korrigjimi i gabimeve me votim të peshuar me quality
  variants.py       gjetja e mutacioneve
  evaluation.py     krahasimi me genomin e vërtetë
  stats.py          koha dhe memoria
  pipeline.py       i gjithë programi në një funksion
scripts/            simulate, assemble, evaluate, scalability, check_*
tests/              36 teste automatike
docs/               verifikimi, kompleksiteti, eksperimentet
```

## Dokumentimi

- `docs/verification.md`: çdo kërkesë e projektit, si u realizua dhe dëshmia
- `docs/complexity.md`: kompleksiteti kohor dhe hapësinor i çdo algoritmi
- `docs/experiments/`: tabelat dhe grafikët e shkallëzueshmërisë dhe parametrave
- `PROGRESS.md`: çfarë u bë në secilin stage

## Përdorimi i AI

Gjatë zhvillimit kam përdorur Claude (AI) si asistent për dizajnin dhe kodin.
Çdo pjesë e kam ekzekutuar, testuar dhe analizuar vetë.