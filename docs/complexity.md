# Analiza e kompleksitetit

Shënimet:
N = numri i reads, L = gjatësia mesatare e read (~150), G = gjatësia e genomit,
k = madhësia e k-mer (15), w = dritarja e minimizers (10), b = gjerësia e brezit (30),
H = numri i "hits" në indeks, C = numri i çifteve kandidate, E = numri i brinjëve,
d = shkalla mesatare e një nyjeje në graf.

| Hapi | Algoritmi | Koha | Hapësira |
|---|---|---|---|
| K-mer kodet | rolling hash (shift + mask) | O(L) për read | O(L) |
| Heqja e duplikateve | hash set me min(seq, reverse complement) | O(N·L) | O(N·L) |
| Minimizers | sliding window minimum me deque monotone | O(L) për read | O(L / w) |
| Indeksi | inverted index (dict) + filtri i frekuencës | O(N·L) | O(N·L / w) |
| Kandidatët | diagonal voting, two pointers | O(H + Σ h log h) | O(C) |
| Mbivendosjet | banded overlap edit distance | O(C·L·b) | O(b) për çift |
| Grafi | lista fqinjësie, 2 nyje për read | O(N + E) | O(N + E) |
| Transitive reduction | për çdo u→v→w | O(Σ deg(u)·deg(v)) ≈ O(E·d) | O(E) |
| Weak edges, tips, bubbles | një kalim mbi nyjet | O(N + E) | O(N + E) |
| Contigs | ecje greedy, çdo read një herë | O(N + E) + O(G) për spelling | O(G) |
| Vendosja e reads | minimizers + semi-global me traceback | O(N·L·b) | O(L·b) për read |
| Consensus | pileup me numërim | O(N·L + G) | O(G) |
| Mutacionet | semi-global contig–referencë | O(G·b) | O(G·b) |
| Vlerësimi | banded global edit distance | O(G·b) | O(G) |

## Totali

Koha: O(N·L·b + C·L·b + E·d + G·b). Meqë C rritet afërsisht lineare me N
(çdo read ka ~mbulim × 2 fqinjë), koha totale është afërsisht **O(N·L·b)**, pra lineare me
numrin e reads, në vend të **O(N²·L²)** për krahasimin naiv të të gjitha çifteve me DP të plotë.

Hapësira: O(N·L + C + E + G), gjithashtu lineare.

## Krahasimi me qasjen naive (133,331 reads)

| | Naive | Ky program |
|---|---|---|
| Çifte për krahasim | 8,362,283,826 | 2,252,551 (0.027%) |
| Qeliza DP për çift | L² ≈ 22,500 | L·(2b+1) ≈ 9,150 |
| Koha e matur | e pamundur në praktikë | 92 s |

## Konfirmimi eksperimental

Te `docs/experiments/scalability.csv`, kur reads dyfishohen (66,666 → 133,331),
koha rritet nga 43.9 s në 91.9 s (×2.1) dhe memoria nga 1.36 GB në 1.58 GB.
Te O(N²) koha do të rritej ×4.