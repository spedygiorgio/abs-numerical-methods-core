# Implicit QR con riproiezione e Huang modificato a blocchi

Due punti mancanti segnalati dal capitolo 11 di Spedicato e Xia, *ABS methods for nonlinear
optimization*, in E. Spedicato (a cura di), *Algorithms for Continuous Optimization*, NATO ASI 434,
Kluwer 1994, pp. 333-356 (`papers/LITERATURE.md`, chiave NATO94; PDF solo in locale).

Codice:

| file | contenuto |
|---|---|
| `cpp/include/absla/implicit_qr.hpp` | implicit QR compatto per i minimi quadrati, con riproiezione dei vettori di ricerca e/o di scala; `solve(b)` riusa i fattori (MP93 Alg. 6) |
| `cpp/include/absla/block_huang.hpp` | Huang modificato a blocchi, in forma fattorizzata (base ortonormale Q), `double` o `float`, OpenMP opzionale |
| `cpp/tests/test_implicit_qr.cpp` | 34 controlli (in ctest) |
| `cpp/tests/test_block_huang.cpp` | 18 controlli (in ctest) |
| `cpp/examples/benchmark_implicit_qr.cpp` | effetto della riproiezione; output in `docs/results/benchmark_implicit_qr.txt` |
| `cpp/examples/benchmark_bodon93.cpp` | ripetizione della tabella di Bodon (1993); output in `docs/results/benchmark_bodon93.txt` |

Macchina delle misure: Xeon 2.1 GHz, 4 core, `cmake -DABSLA_NATIVE=ON`, LAPACK = OpenBLAS.

## 1. Implicit QR con riproiezione

### Cosa dice la fonte

Sez. 5 del capitolo: *"the best results have been obtained using a version of the implicit QR
algorithm where the reprojection technique is applied both to the search and the scaling
vectors"* (Spedicato-Bodon 1992, Ricerca Operativa 22, 43-55, che non abbiamo). Il capitolo non dà
le formule; quelle implementate sono la nostra lettura, ricavata dalle identità ABS e documentata
nell'intestazione del file:

- **riproiezione del vettore di ricerca**: `p_i <- H_i^T p_i` (con `H_1 = I` l'Abaffiana è
  idempotente, quindi in aritmetica esatta non cambia nulla; è la stessa idea dello Huang
  modificato);
- **riproiezione del vettore di scala**: `v_i <- v_i - sum_j v_j (v_j^T v_i)/(v_j^T v_j)`. In
  aritmetica esatta `v_i` è già ortogonale ai precedenti. La classe scalata ammette qualunque
  `v_i` con `v_i^T A p_i != 0`, e il nuovo `v_i` resta in `Range(A)`, quindi dopo n passi si
  ottiene ancora la soluzione ai minimi quadrati.

**Conferma del 2026-12-23.** Il codice originale di Bodon (report DMSIA 24/2000, scansione della biblioteca
di Bergamo) ha un'opzione di riproiezione che dà errori dello stesso ordine del nostro default: 1e-11, 3e-7 e 1e-5
contro 1e-11, 2e-7 e 7e-6 a cond 1e6, 1e10 e 1e12 circa. Il confronto è in `docs/ROADMAP.md`, sezione 6.

La forma compatta memorizza solo il triangolo superiore dell'Abaffiana, come l'implicit LU
(math/0105075, Algorithm 3). Senza riproiezione riproduce passo per passo
`solve_generic(params::implicit_qr())` (controllato nei test).

### Cosa si misura (m = 240, n = 60, cond da 1e4 a 1e15)

1. **La soluzione x non migliora.** L'algoritmo calcola `alpha_i = v_i^T r_i / delta_i` con il
   residuo aggiornato. Si comporta quindi come Gram-Schmidt modificato sulla matrice aumentata
   `[A b]`: l'errore in avanti resta entro un fattore 2-10 da Householder (LAPACK `dgels`) con o
   senza riproiezione. Esempio, cond 1e12: Householder 8.2e-6, implicit QR 2.6e-5, con entrambe le
   riproiezioni 3.6e-5. **Non riproduciamo** la superiorità su NAG/LINPACK riportata nel capitolo.
2. **L'ortogonalità dei v_i viene ripristinata.** Senza riproiezione `max |cos(v_i, v_j)|` vale
   1e-8 a cond 1e8 e 0.1 a cond 1e15; con la riproiezione dei vettori di scala resta a 1e-16. La
   riproiezione dei soli vettori di ricerca la riduce di circa 3 volte.
3. **È questo che conta per riusare i fattori.** Con i fattori P, V di una corsa, una nuova
   colonna dei termini noti si risolve in O(mn) con `x = sum p_t (v_t^T b)/delta_t` (MP93
   Algoritmo 6, ora `ImplicitQrResult::solve`). Quella formula dipende interamente
   dall'ortogonalità:

   | cond | Householder | implicit QR | + riproiezione dei vettori di scala | + entrambe |
   |---|---|---|---|---|
   | 1e8 | 5.0e-10 | 1.8e-1 | 4.1e-9 | 4.1e-9 |
   | 1e12 | 3.8e-6 | 2.2e+6 | 2.4e-5 | 1.4e-5 |
   | 1e14 | 1.9e-4 | 8.1e+10 | 3.6e-3 | 1.0e-3 |

   Senza riproiezione i fattori sono inutilizzabili già a cond 1e8; con la riproiezione danno la
   stessa accuratezza della corsa originale. È probabilmente questo il senso del consiglio di
   Bodon, perché il suo Algoritmo 6 (MP93) usa proprio questa formula. `least_squares_from_qr_factors` di
   `least_squares.hpp` usava questa formula con fattori senza riproiezione e aveva quindi lo stesso
   limite. Ora rifà i passi ABS con i vettori memorizzati (sostituzione in avanti con `V^T A P`),
   che non richiede l'ortogonalità: a cond 1e12 l'errore è 1.3e-5 contro 4.5e-6 di Householder.
   Si rompe solo verso cond 1e14. Per i fattori di `implicit_qr.hpp` c'è un overload che usa
   `solve`.
4. **Costo.** Su 2000 x 1000: implicit QR 2.4 s, con entrambe le riproiezioni 5.5 s, LAPACK
   `dgels` 0.14 s (codice scalare contro BLAS-3).

## 2. Huang modificato a blocchi

### Cosa dice la fonte

Tabella di Bodon (Report DMSIA 9/93), citata nella sez. 4.7: Alliant FX/80, singola precisione,
matrice e soluzione intere casuali. Nel 1993 MHUANGBLOCK era il più veloce (66 Mflop a n = 500,
4.2 s contro 6.2 s di LAPACK) e MHUANG il più accurato (ER2 4e-7 contro 8e-6 di LAPACK).

### Implementazione

Forma fattorizzata: invece della matrice H (n x n) si tiene una base ortonormale Q delle righe già
elaborate, e `H y = y - Q (Q^T y)`. Per un blocco di k righe:

1. tutto il blocco viene proiettato contro la Q "vecchia" con due prodotti matrice-matrice,
   ripetuti due volte (la riproiezione dello Huang modificato);
2. dentro il blocco, riga per riga: Gram-Schmidt modificato (due volte) contro i vettori nuovi
   del blocco, test di dipendenza, poi il passo di Huang `x <- x + q (b_j - a_j^T x)/(a_j^T q)`.

Con `block = 1` si ottiene lo Huang modificato riga per riga. Il risultato coincide con lo Huang
modificato denso di `classic.hpp` a 1e-14 per ogni dimensione di blocco (test). Le righe dipendenti
vengono saltate, i sistemi incompatibili segnalati, e da `x_1 = 0` si ottiene la soluzione di norma
minima.

### Risultati (un core; ER1 = errore relativo su x, ER2 = residuo / ||b||)

Singola precisione, come nel 1993:

| n | algoritmo | ER1 | ER2 | secondi |
|---|---|---|---|---|
| 500 | LAPACK sgesv | 3.9e-5 | 3.4e-6 | 0.0024 |
| 500 | MHUANG (block 1) | 1.1e-5 | 6.1e-7 | 0.099 |
| 500 | MHUANGBLOCK (64) | 5.2e-6 | 2.7e-6 | 0.047 |
| 1000 | LAPACK sgesv | 3.7e-4 | 6.8e-6 | 0.021 |
| 1000 | MHUANG (block 1) | 2.4e-5 | 8.9e-7 | 1.04 |
| 1000 | MHUANGBLOCK (64) | 7.4e-5 | 2.0e-6 | 0.36 |

Doppia precisione, n = 1000: LAPACK dgesv 0.048 s; MHUANG con H densa 1.99 s; MHUANG fattorizzato
1.29 s; MHUANGBLOCK 0.69 s (0.23 s con 4 thread, contro 0.034 s di dgesv con 4 thread).

### Correzione del 2026-12-22: sistemi mal condizionati

La prima versione perdeva accuratezza con blocchi grandi. Dentro il blocco le righe venivano riproiettate
solo contro i vettori del blocco stesso: se una riga si accorciava molto, gli errori lungo la base
**precedente** restavano e, dopo la normalizzazione, diventavano grandi. Ora, quando la lunghezza scende
sotto la metà, la riga viene riproiettata su tutta la base (la libreria compilata lo faceva già).
Errore su x, n = 100, mediana di 11 sistemi (`docs/results/benchmark_block_huang_accuracy.txt`):

| cond | blocco 1 | blocco 64, prima | blocco 64, dopo |
|---|---|---|---|
| 1e6 | 1.9e-11 | 9.5e-11 | 2.0e-11 |
| 1e10 | 1.1e-7 | 1.1e-5 | 1.1e-7 |
| 1e14 | 8.8e-4 | 1.6 | 1.1e-3 |

Con n = 1000 il tempo aumenta del 5-10% (media di 5 misure, con oscillazioni della stessa ampiezza). Le tabelle di Bodon qui sopra sono precedenti alla correzione. Rifatte dopo,
danno per MHUANGBLOCK errori simili e residui più piccoli: in singola precisione, ER2 7.9e-7 invece di
2.7e-6 a n = 500 e 9.5e-7 invece di 2.0e-6 a n = 1000.

### Cosa se ne ricava

- **L'accuratezza del 1993 si riproduce.** In singola precisione lo Huang modificato ha errore
  3-15 volte più piccolo di LAPACK e residuo 2-8 volte più piccolo. I numeri sono vicini a quelli
  di Bodon (n = 500: ER1 1.1e-5 contro 2e-5 nella tabella, ER2 6e-7 contro 4e-7). La versione a
  blocchi ha un residuo un po' peggiore della versione riga per riga, come nella tabella originale
  (ER1 4e-6 contro 7e-7 a n = 100). In doppia precisione tutti i metodi sono al livello di
  `n eps`.
- **La velocità relativa no.** Il blocco rende lo Huang modificato 2-3 volte più veloce della
  versione riga per riga e circa 3 volte più veloce di quella con H densa (a n = 2000 con 4 thread: 1.6 s contro 15 s).
  LAPACK però è 10-20 volte più veloce: lo Huang fa 6 volte più operazioni del LU (4n^3 contro
  2n^3/3) e OpenBLAS è molto più ottimizzato del nostro C++ scalare. Nel 1993 il vantaggio veniva
  dai Mflop raggiungibili sull'Alliant, non dal numero di operazioni.
- **Dove ha senso usarlo**: quando servono la soluzione di norma minima e una base ortonormale
  dello spazio delle righe (e quindi del nucleo), con rilevazione del rango, oppure quando si
  lavora in singola precisione e conta il residuo.

## Prossimi passi possibili

- Versione a blocchi dell'implicit QR (stessa tecnica del punto 2, applicata alle colonne).
- Recuperare Spedicato-Bodon 1992 (Ricerca Operativa 22), o il report DMSIA 89/13 con lo stesso titolo, per
  gli esperimenti. I codici originali (DMSIA 89/14 e 24/2000) sono stati trovati e confrontati.

La variante del 1989 (DMSIA 89/14) ora è l'opzione `gram_schmidt`: misure in `docs/ITERATIVE_REFINEMENT.md`.
