# ABS interi: sistemi diofantei, forma di Hermite, fattorizzazioni WZ, ZW e a ottanti

Codice: `cpp/include/absla/diophantine.hpp`, `interlocking.hpp`, `lattice_reduction.hpp`, `bigint.hpp`.
Test: `cpp/tests/test_diophantine.cpp`. Esperimenti: `cpp/examples/benchmark_diophantine.cpp`, risultati completi
in `docs/results/benchmark_diophantine.txt`.

Fonti:

* **NM01**: Esmaeili, Mahdavi-Amiri, Spedicato, *A class of ABS algorithms for Diophantine linear systems*,
  Numer. Math. 90 (2001) 101-115.
* **CEJOR10**: Spedicato, Bodon, Xia, Mahdavi-Amiri, CEJOR 18 (2010) 73-95, sezione 12.
* **GRM21**: Golpar-Raboky, Mahdavi-Amiri, *A generalization of the ABS algorithms and its application to some
  special real and integer matrix factorizations*, IJNAO 12(2), 301-314.

## Il problema e il metodo

Si cercano **tutte le soluzioni intere** di Ax = b, con A e b interi. A ogni passo, con s = Hᵢaᵢ e
τ = aᵢᵀxᵢ − bᵢ:

1. δ = MCD(s), e un vettore intero z con zᵀs = δ (algoritmo di Rosser);
2. p = Hᵢᵀz, quindi aᵢᵀp = δ;
3. se δ non divide τ non ci sono soluzioni intere; altrimenti xᵢ₊₁ = xᵢ − (τ/δ) p;
4. Hᵢ₊₁ = Hᵢ − s zᵀHᵢ / δ, che resta intera.

È il teorema fondamentale dell'equazione diofantea lineare, esteso a un sistema intero (NM01, teoremi 4.1 e 4.2).

```cpp
#include "absla/diophantine.hpp"
using namespace absla;
IntegerMatrix A({{3, -5, 7, 2}, {2, 4, -6, 8}});
DiophantineResult r = solve_diophantine(A, {BigInt(4), BigInt(10)});
// r.status: Solved, NoIntegerSolution oppure Inconsistent
// tutte le soluzioni: r.x + r.null_space^T q, con q intero qualsiasi
```

## Che cosa viene dagli articoli e che cosa è nostro

| Parte | Origine |
|---|---|
| `solve_diophantine_abaffian`: H di ordine n × n | NM01, algoritmo a pagina 110 |
| `gcd_combination`, regola `Rosser` | NM01, sezione 3 |
| regola `Blankinship` (sottrarre il più piccolo da tutti) | metodo classico, citato in NM01 |
| `solve_diophantine`: **forma compatta**, con n − i righe che sono sempre una base | dimostrazione nostra, nel commento iniziale di `diophantine.hpp` |
| `hermite_normal_form`: L = AP e riduzione delle colonne | NM01, sezione 6 |
| righe dipendenti e matrice U con AU = [L 0] nella forma di Hermite | aggiunta nostra |
| riduzione LLL della base (`lattice_reduction.hpp`) | algoritmo classico, **non ABS** |
| `generalized_abs`, `wz_factorization`, `zw_factorization`, `octant_factorization` | GRM21, algoritmo 2 |

La forma compatta è probabilmente vicina agli "extended integer ABS" di Khorramizadeh e Mahdavi-Amiri, citati
in GRM21, ma quegli articoli non li abbiamo e non possiamo confermarlo.

Le formule che nel testo estratto dai PDF erano illeggibili (matrici, parte intera nella forma di Hermite, codice
MATLAB) sono state lette dalle immagini delle pagine: non è stato necessario ricostruirne nessuna.

## Verifiche

I calcoli interi sono esatti, quindi i controlli sono uguaglianze. Su 600 sistemi casuali piccoli (406
risolubili, 74 con sole soluzioni reali, 120 incompatibili) la risposta coincide con il criterio classico dei minori,
calcolato in modo indipendente; le righe restituite sono una base (MCD dei minori = 1) e la forma di
Hermite è la stessa con tutte le opzioni.

Il controesempio di NM01 all'affermazione di Egerváry (sezione 5) è riprodotto: stessa matrice H, e
nessuna coppia delle sue righe è una base.

## Quanto crescono i numeri

NM01 e CEJOR10 lasciano aperta la crescita degli interi intermedi. L'abbiamo misurata su sistemi casuali con
elementi fra −9 e 9 (media di tre sistemi). La tabella dà i **bit del numero più grande** fra x, direzioni p e
righe di H; con più di 63 bit gli interi ordinari non bastano.

| metodo | n = 20, m = 10 | n = 40, m = 20 | n = 80, m = 40 | n = m = 20 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|---|---|
| NM01, H di ordine n × n | 64 | 248 | – | 335 | 1564 | – |
| compatto, Blankinship | 123 | 486 | – | 462 | 2174 | – |
| compatto, Rosser | 74 | 295 | 2181 | 360 | 2029 | 49097 |
| compatto, Rosser, **LLL a ogni passo** | 11 | 13 | 16 | 74 | 171 | 388 |

Tempi in millisecondi, un solo core:

| metodo | n = 40, m = 20 | n = 80, m = 40 | n = m = 40 | n = m = 80 |
|---|---|---|---|---|
| NM01, H di ordine n × n | 41 | – | 479 | – |
| compatto, Rosser | 2 | 192 | 19 | 3397 |
| compatto, Rosser, LLL a ogni passo | 115 | 4656 | 135 | 5208 |

Che cosa se ne ricava, su questi sistemi:

* **la precisione arbitraria è necessaria**: già con n = 20 il metodo puro supera i 64 bit;
* Rosser cresce meno di Blankinship nei casi sottodeterminati, ma da solo non controlla la crescita;
* con LLL a ogni passo i numeri restano piccoli e anche la soluzione è corta (circa 5 bit invece di 2181 con
  n = 80, m = 40). Per questo è l'opzione predefinita;
* LLL costa: da 1,5 a 50 volte il tempo del metodo compatto puro nei casi da n = 40 in su. Se conta solo sapere se il
  sistema è risolubile conviene `Reduction::None`;
* nei sistemi quadrati una parte della crescita è inevitabile: il prodotto dei δ è |det A|, che ha centinaia di bit.

La tabella non conta i numeri interni di LLL (determinanti di Gram), più grandi degli elementi della base.
La soluzione è corta ma **non è garantito che sia quella di norma minima**.

Non abbiamo fatto confronti con librerie specializzate (FLINT, PARI, NTL): ci aspettiamo che siano molto più veloci,
perché usano aritmetica ottimizzata e algoritmi modulari.

## Osservazioni su GRM21

1. **L'osservazione 1 non è corretta così com'è scritta.** Chiede che siano unimodulari i blocchi *diagonali*
   A(αₖ, βₖ). Controesempio: A = [1 1 0; 1 −1 1; 0 0 1] con blocchi 1 × 1. I blocchi sono 1, −1, 1, ma il
   secondo pivot è −2 e la terza direzione è (−1/2, 1/2, 1), non intera. La condizione giusta è quella delle osservazioni
   2-4, sulle sottomatrici *annidate*. Inoltre l'ultimo blocco non conta, perché il suo inverso non si usa mai.
2. **Esempio 1, errore di segno**: l'elemento P(1,1) è stampato −1, ma deve essere +1; con −1 non si ottiene C(1,1) = 0,2.
   Il resto dell'esempio coincide, a meno dell'arrotondamento a una cifra.
3. **Pivot e posizioni non sono coerenti nel testo.** Il codice MATLAB (figura 2) usa gli indici β sia per i pivot sia per
   le colonne di P; l'esempio 2 usa α per i pivot e β per le colonne. `generalized_abs` riceve
   le due liste separate, e così riproduce l'esempio 2 (differenze sotto 1e-3, dovute ai dati stampati con 4 decimali).
4. **La fattorizzazione a ottanti dell'esempio 2 è la ZW con le colonne permutate**: P e C sono le stesse
   matrici, con le colonne in un altro ordine. Esiste quindi esattamente quando esiste la ZW. La condizione del
   teorema 6 riguarda invece l'altra scelta dei pivot, quella del codice MATLAB.

Le fattorizzazioni reali non fanno pivoting per la stabilità: servono quando interessa la forma, non come
alternativa a LU. Quelle intere esistono solo per matrici speciali (blocchi annidati di determinante ±1): per una
matrice intera qualsiasi si usa la forma di Hermite.

## Che cosa manca

* la forma di Smith (Golpar-Raboky e Mahdavi-Amiri ne hanno una versione ABS, in un articolo che non abbiamo);
* la versione scalata (sostituire aᵢ con Aᵀvᵢ): equivale ad applicare il metodo a VᵀAx = Vᵀb, con V intera unimodulare;
* disequazioni intere e programmazione lineare intera, che NM01 cita come sviluppo.

Dalla versione 2.1 l'interfaccia C ha `absp_isolve` e `absp_ihermite`, e il pacchetto Python `isolve` e `hermite`
(`docs/C_API.md`). Le forme WZ, ZW e a ottante restano solo in C++.
