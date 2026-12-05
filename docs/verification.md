# Verifikimi i kërkesave

Çdo kërkesë e projektit, ku është realizuar dhe dëshmia që punon.
Numrat janë nga ekzekutimi në MacBook (Apple Silicon), dataset-et e simuluara
me seed 42 (`small` = 20 kb genom, `large` = 500 kb genom, eksperimentet deri në 1 Mb).

## Kërkesat kryesore

| # | Kërkesa | Si u realizua | Dëshmia |
|---|---|---|---|
| 1 | Zbulimi efikas i mbivendosjeve | Minimizers + diagonal voting → banded alignment (`candidates.py`, `alignment.py`) | `test_index_candidates.py`, `test_alignment.py`; recall i mbivendosjeve 97.1%, precision 95–98% |
| 2 | Indeksim për të shmangur krahasimet e panevojshme | Inverted index me (w,k)-minimizers canonical (`index.py`) | Krahasohen vetëm 0.027% e çifteve te 133,331 reads (2.25 mln nga 8.36 mld) |
| 3 | Grafi i mbivendosjeve | Dy nyje për read (dy zinxhirët), brinjë të drejtuara me peshë = gjatësi × identitet (`overlap_graph.py`) | `test_graph.py`; 99.3% e nyjeve lineare, 99.8% e brinjëve në përputhje me genomin (large) |
| 4 | Rindërtimi i sekuencës | Thjeshtimi i grafit + ecje greedy "mutual best", ndalim te repeats (`simplify.py`, `assembly.py`) | `test_assembly.py` (reads pa gabime → genomi i saktë); large: 97.4% e genomit, 0 contigs kimerike |
| 5 | Trajtimi i gabimeve me edit distance | Banded edit distance (overlap dhe semi-global) (`alignment.py`, `consensus.py`) | `test_alignment.py` (sub+ins+del); identiteti pas korrigjimit 99.98–100% |
| 6 | Zbulimi dhe raportimi i mutacioneve | Consensus kundrejt referencës, SNP/INS/DEL, PASS/LOW (`variants.py`) | `test_consensus.py`; large: 399/410 mutacione, precision 97.1%, recall 97.3% |
| 7 | Vlerësimi i shkallëzueshmërisë | 6 madhësi (1,333 → 133,331 reads) + parametrat (`scalability.py`) | `docs/experiments/scalability.png`, `scalability.csv`: koha rritet pothuajse lineare (1 s → 92 s) |

## Algoritmi (a–e)

| Pika | Realizimi | Dëshmia |
|---|---|---|
| a. Indeksimi dhe kandidatët | Minimizers (deque monotone, O(n)), inverted index, filtri i minimizers shumë të shpeshtë | `check_candidates.py`: orientimi 100% i saktë, diagonalja 100% e saktë |
| b. Mbivendosja e përafërt | Banded edit distance, fillim/fund pa kosto, O(L·w) | gjatësia e mbivendosjes 100% e saktë (±5%) |
| c. Grafi me peshë | pesha = gjatësi × identitet | `overlap_graph.py`, `test_graph.py` |
| d. Rindërtimi | transitive reduction, weak edges, tips, bubbles, greedy | `test_graph.py`, `test_assembly.py` |
| e. Korrigjimi dhe variantet | votim i peshuar me quality (2 raunde), krahasim me referencën | `test_consensus.py`; 5,272 baza të korrigjuara te large |

## Input-i

| Kërkesa | Realizimi | Dëshmia |
|---|---|---|
| Reads me gjatësi të ndryshme | simulatori: 80–300 bp | `test_simulator.py` |
| Quality scores opsionale | FASTQ me Phred; FASTA pa quality funksionon | `test_io_utils.py`, `test_pipeline.py::...without_quality...` |
| Parametra (min overlap, error rate, k) | `config.yaml` + `--k`, `--min-overlap`, `--max-error-rate` | `scalability.py` (eksperimentet me k dhe min_overlap) |
| Gabime sekuencimi | 1% (60% sub, 20% ins, 20% del), quality e ulët | `test_simulator.py::test_errors_and_low_quality` |
| Reads të dyfishta | 3% kopje; hiqen edhe ato në zinxhirin tjetër | `test_preprocess_removes_duplicates...` |
| Insertime / delecione | si gabime dhe si mutacione | `test_alignment.py`, `test_consensus.py` |
| Mutacione | SNP, INS, DEL në pozicione të njohura | `mutations.csv`, `test_simulator.py` |
| Reverse complement | ~50% e reads; canonical k-mers + dy nyje për read | `test_error_free_reads_and_orientation`, `test_minimizers_same_for_both_strands` |
| Mbulim i pabarabartë | peshë log-normale për çdo 1 kb | `test_uneven_coverage` |

## Output-i

| Kërkesa | File | Dëshmia |
|---|---|---|
| a. Sekuenca e rindërtuar | `assembly.fasta` | `test_command_line_writes_all_files` |
| b. Raporti i mutacioneve | `variants.csv`, `report.txt` | po aty |
| c. Statistikat: reads të përdorura, mbivendosjet, cilësia mesatare, gjatësia, koha, memoria | `stats.json`, `report.txt` | `test_pipeline_gives_all_statistics` |

## Metrikat

| Metrika | small | large | 133k reads |
|---|---|---|---|
| Saktësia (identiteti me genomin e vërtetë) | 100.0% | 99.986% | 99.985% |
| Edit distance | 0 | 71 | – |
| Mutacione të gjetura saktë | 24 / 25 | 399 / 410 | recall 94.8% |
| Reads të përdorura | 88.7% | 96.2% | 93.7% |
| Koha | 2.4 s | 44 s | 92 s |
| Memoria maksimale | 198 MB | 1.36 GB | 1.58 GB |
| Çifte të krahasuara | 1.46% | 0.053% | 0.027% |

## Sfidat (a–g)

| Sfida | Si u trajtua | Dëshmia |
|---|---|---|
| a. Shmangia e O(n²) | minimizers + inverted index | 0.027% e çifteve te 133k reads |
| b. Gabim kundrejt mutacionit | gabimi është në pakicë → humbet votimin; mutacioni në shumicë → mbetet; PASS kërkon support ≥ 60%, depth ≥ 3 | identiteti 99.98–100%, precision 97–100% |
| c. Graf i madh | lista fqinjësie, transitive reduction (−40% brinjë), heqja e contained reads | large: 182k → 38k brinjë |
| d. Zgjedhja e k dhe pragjeve | eksperimenti me k = 11–21 dhe min_overlap = 30–120 | `parameters.png`, `parameters.csv` |
| e. Repeats | filtri i minimizers, refuzimi i mbivendosjeve vetëm në mes, weak edges, ndalim te repeats | 0 contigs kimerike te small, large dhe 133k |
| f. Saktësia kundrejt kohës/memories | min_overlap 120: 23% më shpejt, por vetëm 84.5% e genomit (kundrejt 96.6%); mbrojtja nga repeats: më pak N50, por 0 gabime | `parameters.csv` |
| g. Nga mijëra në qindra mijëra reads | 1,333 → 133,331 reads; koha pothuajse lineare | `scalability.png` |

## Kufizimet e njohura

- Repeats më të gjata se reads nuk mund të zgjidhen me siguri; programi ndalon atje,
  prandaj genomi ndahet në disa contigs (N50 rreth 6–7 kb).
- Zbulimi i repeats bazohet te numri i mbivendosjeve. Te genomet shumë të vegjël
  (p.sh. 5 kb, preset `tiny`) me mbulim shumë të pabarabartë mund të dalë 1 contig kimerik.
- Mutacionet në regjione pa mbulim ose brenda repeats nuk gjenden (recall ~95–97%).
- Të dhënat janë të simuluara; genomi nuk është i një organizmi real.