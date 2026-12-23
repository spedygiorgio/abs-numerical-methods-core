# Metodi ABS dentro un algoritmo a punto interno per la programmazione lineare

Codice: `cpp/include/absla/linear_programming.hpp` (algoritmo) e `mps.hpp` (lettura dei file MPS).
Test: `cpp/tests/test_lp.cpp` (30 controlli). Esperimenti: `cpp/examples/benchmark_lp.cpp`; risultati completi in
`docs/results/benchmark_lp.txt`.

Spedicato e Bonomi (2007) hanno proposto i metodi ABS per i sistemi lineari del punto interno, ma li hanno
provati solo su matrici isolate. Qui lo **stesso** algoritmo (predittore-correttore di Mehrotra) gira con cinque
risolutori lineari diversi, così si vede solo l'effetto dell'algebra lineare.

## I risolutori

A ogni passo si risolve A D² Aᵀ dy = rp + A D² h, con D diagonale sempre più squilibrata.

| Nome | Che cosa fa |
|---|---|
| Cholesky | fattorizza A D² Aᵀ, si ferma se un pivot non è positivo |
| Chol. patched | come sopra, ma salta i pivot minuscoli (rimedio classico, LIPSOL e PCx) |
| Chol. refined | patched, più due passi di raffinamento iterativo: è il concorrente giusto |
| ABS normal | Huang su A D, poi le equazioni normali come in `NORMAL_EQUATIONS.md` |
| **ABS Huang** | Huang su A D **partendo da −v** invece che da zero, con v = D h |

L'ultimo non viene dall'articolo, è una nostra estensione. La direzione cercata è la soluzione di (A D) q = rp più
vicina a −v, cioè proprio quella che Huang calcola se parte da −v: q = −Hv + Qt, dove H è l'Abaffiano finale. Così
non si forma mai un prodotto che eleva al quadrato il condizionamento. In termini classici equivale a usare
una fattorizzazione QR di D Aᵀ nel punto interno, idea nota in algebra lineare numerica.

## Risultati su 14 problemi Netlib

Tolleranza 1e-8. I problemi sono quelli distribuiti con HiGHS; tutti i valori ottimi trovati coincidono con quelli
di HiGHS.

| Risolutore | Risolti | Note |
|---|---|---|
| Cholesky | 9 su 14 | si blocca su etamacro, standgub, shell, 25fv47 (subito) e perold (iterazione 25) |
| Chol. patched | 13 su 14 | manca perold |
| Chol. refined | 13 su 14 | manca perold |
| ABS normal | 13 su 14 | manca perold |
| **ABS Huang** | **14 su 14** | perold in 28 iterazioni |

* **Sui 13 problemi "facili" non c'è vantaggio**: stesse iterazioni, stesso risultato. Spingendo al limite
  della precisione, Cholesky con raffinamento e ABS Huang scendono entrambi sotto 1e-12, senza un vincitore fisso.
* **perold è il caso interessante.** Con le impostazioni di base le altre versioni si fermano a un errore di
  4e-5. Abbiamo provato Cholesky patched con altre 10 combinazioni di soglia, passo e scalatura: converge in 2
  casi su 10, entrambi con un passo più corto (0.9 invece di 0.995). ABS Huang converge in tutte le 3 varianti provate.
  Quindi Cholesky può farcela, ma va messo a punto; ABS Huang no.

## Vincoli quasi dipendenti

LP casuali 30 × 80 con soluzione nota, in cui metà dei vincoli differisce dal precedente solo per una quantità
relativa δ. Peggiore di 9 casi: errore minimo raggiunto (e, fra parentesi, errore relativo su x).

| δ | Chol. refined | ABS normal | ABS Huang |
|---|---|---|---|
| 1 | 2e-16 (1e-13) | 2e-13 (2e-13) | 3e-16 (4e-14) |
| 1e-4 | 6e-15 (1e-8) | 5e-10 (5e-10) | 6e-16 (2e-10) |
| 1e-6 | **9e-3 (5e-1)** | 1e-7 (7e-8) | 8e-16 (3e-8) |
| 1e-8 | **1 (3e4)** | 1e-6 (1e-5) | 9e-16 (6e-7) |
| 1e-10 | **6e-4 (4)** | 3e-4 (9e-4) | 7e-16 (2e-4) |
| 1e-12 | 8e-8 (8) | 5e-3 (2e-2) | 2e-4 (5e-1) |

Qui il vantaggio è netto: da δ = 1e-6 in giù Cholesky perde la soluzione anche con il raffinamento, ABS Huang la
trova fino a 1e-10. A 1e-12 anche ABS non basta più.

## Limiti

* **Tempo**: ABS costa 2-3 volte Cholesky per iterazione (25fv47: 1.75 s contro 0.65 s), con codice denso in
  entrambi i casi.
* **Codice denso**: i risolutori veri sfruttano la sparsità e sono enormemente più veloci. Huang riempie Q,
  quindi il metodo non si estende bene ai problemi grandi e sparsi.
* **Un solo problema reale** distingue i metodi: è un'indicazione, non una prova. Altri Netlib difficili (pilot,
  greenbea, d2q06c) andrebbero provati con un codice più veloce.
* Le variabili libere sono spezzate in due non negative, scelta semplice che peggiora il condizionamento e può
  pesare proprio su perold.
* I problemi inammissibili o illimitati si riconoscono solo dopo lo stallo del metodo, risolvendo un sistema di
  disuguaglianze (`linear_inequalities.hpp`), che dà anche la prova. È codice denso: sui problemi grandi può costare
  più delle iterazioni; si disattiva con `LpOptions::diagnose = false`.

## Uso possibile

Non come sostituto di Cholesky, ma come **riserva**: si usa Cholesky finché l'errore scende e si passa ad ABS Huang
nelle ultime iterazioni, se Cholesky si blocca. Vale per problemi piccoli o medi, o con vincoli quasi dipendenti.
