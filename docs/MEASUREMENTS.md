# Misure: tempi ripetuti e matrici pubbliche

Dicembre 2026, versione 2.1.0. Fino a qui i tempi erano "il migliore di tre" e le matrici erano casuali. Questo
documento spiega come si misura ora e che cosa danno le matrici vere.

**Attenzione:** tutte le misure qui sotto sono della 2.1.0. La 2.2.0 ha reso `dlstsq` e `dminnorm` più veloci (dal 25% al 50% di tempo
in meno, vedi `CHANGELOG.md`): i tempi di quelle due funzioni e le conclusioni che ne seguono vanno rifatti. La tabella aggiornata
dei tempi su matrici casuali è in `docs/C_API.md`.
La precisione sulle matrici pubbliche è stata ricontrollata con il codice della 2.2.0: le conclusioni non cambiano.

## 1. Come si misurano i tempi

Il codice è in `cpp/examples/benchmark_timing.hpp`.

- **Turni.** I metodi da confrontare girano a turno, in ordine casuale. Un momento lento della macchina tocca così tutti.
- **Mediana e quartili**, non il tempo migliore.
- **Rapporto nello stesso turno**, con un intervallo di confidenza al 95% che non fa ipotesi sulla distribuzione dei tempi.
- **Più processi.** Due esecuzioni del programma differiscono più dei turni di una sola, perché la memoria è
  disposta in modo diverso. L'intervallo dato qui sotto è quindi quello fra i processi.
- **La copia dei dati non conta.** LAPACK sovrascrive la matrice: il tempo per copiarla è escluso, a favore di LAPACK.
- La libreria e LAPACK usano la stessa copia di OpenBLAS.

## 2. Matrici casuali

Rapporto fra il tempo della libreria e quello di LAPACK: mediana dei processi (minimo e massimo fra i processi). Sono 5
processi di 11 turni, 3 di 7 per n = 3000. I minimi quadrati hanno 2n equazioni. Macchina virtuale con 4 core
Xeon a 2,1 GHz, OpenBLAS 0.3.26.

| n | thread | `dsolve` / `dgesv` | `dminnorm` / `dgesv` | `dlstsq` / `dgels` |
|---|---|---|---|---|
| 500 | 1 | 1,21 (1,20-1,71) | 5,64 (5,46-6,60) | 2,13 (2,03-2,34) |
| 500 | 4 | 1,29 (1,23-1,49) | 3,88 (3,44-4,26) | 1,63 (1,50-1,73) |
| 1000 | 1 | 1,43 (1,37-1,48) | 6,24 (5,98-6,85) | 2,36 (2,28-2,39) |
| 1000 | 4 | 1,13 (1,11-1,19) | 3,45 (3,18-3,83) | 2,19 (2,14-2,36) |
| 2000 | 1 | 1,44 (1,37-1,48) | 6,77 (6,49-7,58) | 2,47 (2,44-2,48) |
| 2000 | 4 | 0,89 (0,81-0,91) | 2,92 (2,74-3,34) | 2,48 (2,43-2,61) |
| 3000 | 1 | 1,46 (1,45-1,48) | 8,03 (8,03-8,39) | 2,46 (2,43-2,47) |
| 3000 | 4 | 0,79 (0,77-0,87) | 2,83 (2,74-2,86) | 2,53 (2,52-2,54) |

- **I minimi quadrati** restano circa 2,5 volte più lenti di `dgels` per n >= 2000: è il margine più grande da recuperare.
- **Con 4 thread `dsolve` supera `dgesv`** per n >= 2000, ma non è un merito: qui `dgesv` non guadagna nulla dai thread in
  più (n = 3000: 0,40 s con uno, 0,46 s con quattro).

## 3. Matrici pubbliche

`scripts/get_matrices.py` scarica dalla SuiteSparse Matrix Collection **tutte** le matrici Harwell-Boeing a valori reali
con al più 2500 righe e colonne: sono 151. La regola evita di scegliere le matrici dopo avere visto i risultati. Sono sparse, ma
qui vengono trattate come dense.

Il rango non ha una sola risposta giusta. I termini di confronto sono i valori singolari di A e quelli di A con le
righe divise per la loro norma. Se i due ranghi sono diversi, il rango dipende dalle unità in cui sono scritte le equazioni.

### Precisione

126 matrici sono quadrate e di rango pieno dopo avere normalizzato le righe. Errore peggiore su tre sistemi di soluzione nota:

| Metodo | Errore all'indietro peggiore | Errore mediano | Errore > 1e-3 | Rango < n |
|---|---|---|---|---|
| `dsolve` | 7.5e-14 | 1.9e-13 | 1 | 1 |
| `dsolve 1e-14` | 1.6e-16 | 1.9e-13 | 0 | 0 |
| `dminnorm` | 3.7e-14 | 5.3e-13 | 2 | 2 |
| `dminnorm 1e-14` | 1.9e-16 | 5.3e-13 | 0 | 0 |
| `dlstsq` | 2.6e-16 | 2.8e-12 | 3 | 3 |
| `dlstsq 1e-14` | 2.6e-16 | 2.8e-12 | 1 | 1 |
| `dgesv` | 7.9e-17 | 8.8e-13 | 1 |  |
| `dgesvx` | 2.2e-17 | 1.4e-13 | 0 |  |
| `dgelsd` | 6.1e-15 | 2.8e-11 | 9 | 9 |

- **Contro `dgesv`** l'implicit LX è almeno 10 volte più preciso su 33 matrici su 126, e almeno 100 volte su 13. Il motivo è
  la scala delle righe: `dgesv` sceglie il pivot confrontando equazioni diverse, l'implicit LX dentro una sola equazione. Moltiplicare
  un'equazione per una costante non cambia i suoi pivot. Caso estremo `mcca`: errore 3e-16 contro 1e-7.
- **Contro `dgesvx`**, che riscala la matrice e raffina la soluzione, la precisione è la stessa: con `dep_tol = 1e-14` il
  rapporto fra gli errori è fra 0,1 e 10 su tutte le 126. Il vantaggio è quindi sul metodo semplice di LAPACK,
  non sulla fattorizzazione LU in sé.
- **La soglia predefinita costa una matrice su 126.** Per `fs_183_3` (condizionamento 6e12) `dsolve` trova rango 182 invece di
  183 e risolve un sistema vicino. Il rango restituito lo rivela, e con `dep_tol = 1e-14` il risultato è giusto. Per
  `dminnorm` le matrici sono due, per `dlstsq` tre.
- **`dlstsq` guarda le colonne**, quindi risente della loro scala: su un sistema quadrato conviene `dsolve`.

Matrici su cui i ranghi non coincidono:

| Matrice | m x n | SVD | SVD, righe di norma 1 | cond., righe di norma 1 | `dsolve` | `dminnorm` | `dlstsq` | `dsolve` 1e-14 |
|---|---|---|---|---|---|---|---|---|
| fs_183_1 | 183 x 183 | 183 | 183 | 4e+12 | 183 | 182 | 183 | 183 |
| fs_183_3 | 183 x 183 | 182 | 183 | 6e+12 | 182 | 182 | 183 | 183 |
| fs_760_2 | 760 x 760 | 395 | 754 | 4e+13 | 748 | 748 | 760 | 760 |
| fs_760_3 | 760 x 760 | 378 | 731 | 2e+16 | 731 | 730 | 760 | 760 |
| gre_216b | 216 x 216 | 215 | 215 | 3e+13 | 216 | 216 | 212 | 216 |
| lns_131 | 131 x 131 | 125 | 131 | 9e+05 | 131 | 131 | 131 | 131 |
| lns_511 | 511 x 511 | 467 | 511 | 8e+05 | 511 | 511 | 510 | 511 |
| lnsp_131 | 131 x 131 | 125 | 131 | 9e+05 | 131 | 131 | 131 | 131 |
| lnsp_511 | 511 x 511 | 467 | 511 | 8e+05 | 511 | 511 | 510 | 511 |
| mahindas | 1258 x 1258 | 1257 | 1258 | 6e+06 | 1258 | 1258 | 1258 | 1258 |
| mcca | 180 x 180 | 142 | 180 | 3e+01 | 180 | 180 | 180 | 180 |
| mcfe | 765 x 765 | 758 | 765 | 4e+01 | 765 | 765 | 765 | 765 |
| nnc1374 | 1374 x 1374 | 1308 | 1308 | 3e+14 | 1309 | 1308 | 1374 | 1374 |
| nnc261 | 261 x 261 | 260 | 260 | 2e+14 | 260 | 260 | 261 | 261 |
| plat1919 | 1919 x 1919 | 1916 | 1916 | 3e+16 | 1918 | 1918 | 1918 | 1918 |
| west0156 | 156 x 156 | 154 | 156 | 2e+08 | 156 | 156 | 155 | 156 |

`plat1919`, `nnc1374`, `nnc261`, `gre_216b`, `fs_760_2` e `fs_760_3` sono singolari per la precisione di macchina o quasi: nessuna risposta è
sicura. Per `mcca`, `mcfe`, `lns_*`, `lnsp_*`, `west0156` e `mahindas` invece i valori singolari di A ingannano: sono solo mal scalate, e `dsolve` trova
il rango pieno.

### Tempi

3 processi di 7 turni, un thread. Sulle 77 matrici quadrate con n >= 500 il rapporto `dsolve` / `dgesv` ha mediana 1,60
e va da 1,29 a 3,44. Sulle quattro dei minimi quadrati (`illc*`, `well*`) `dlstsq` / `dgels` va da 1,89 a 2,49.

I valori alti sono il costo della regola che fa aspettare le equazioni dubbie (`docs/ROBUSTNESS.md`, sezione 2). Sulle matrici casuali
non si vede, su alcune di queste sì, perché molte equazioni vengono riesaminate più volte. Rapporto con `dgesv` con la regola e senza, una
sola esecuzione di 7 turni:

| matrice | n | con | senza |
|---|---|---|---|
| nnc1374 | 1374 | 3,28 | 1,56 |
| fs_760_3 | 760 | 3,07 | 1,43 |
| plat1919 | 1919 | 2,53 | 1,56 |
| nos7 | 729 | 1,29 | 1,41 |

La regola resta: senza, il rango delle matrici casuali è a volte sbagliato. Ma le soglie intermedie si possono probabilmente ridurre.

### Come matrici sparse

`benchmark_sparse` sulle 42 di queste matrici con n >= 800, rango pieno e non diagonali. Mediana di 3 esecuzioni. Per
l'implicit LX sparso vale il più veloce fra i tre pivot provati, scelto dopo avere visto i tempi: è quindi un confronto a suo favore.

- È più lento di UMFPACK da 1,5 a 78 volte, 13 in mediana. Le matrici generate della sezione "Sparsity" del README davano da 20 a 140.
- È quasi sempre più veloce dell'implicit LX denso: 5 volte in mediana, fino a 91.
- Tutti i residui relativi sono minori di 2e-7; quelli di UMFPACK sono di solito 2-10 volte più piccoli.

Il giudizio non cambia: per una matrice sparsa conviene un risolutore LU sparso.

## 4. Rifare le misure

```
cmake -S cpp -B build -DABSPACK_BLAS=ON && cmake --build build --target benchmark_abspack benchmark_matrices
export OPENBLAS_NUM_THREADS=1
build/benchmark_abspack --csv run1.csv                       # più volte, ogni volta un file nuovo
python scripts/benchmark_summary.py time run*.csv

python scripts/get_matrices.py matrices                      # 20 MB; le matrici non vanno nel repository
build/benchmark_matrices --accuracy accuracy.csv matrices/*.mtx
python scripts/benchmark_summary.py accuracy accuracy.csv
build/benchmark_matrices --time time1.csv --rounds 7 matrices/*.mtx
```

I tempi vanno presi con la macchina libera. I dati di queste tabelle sono in `docs/results/`: `harwell_boeing_accuracy.csv`,
`harwell_boeing_time.md`, `harwell_boeing_sparse.txt` e `random_time.md`.
