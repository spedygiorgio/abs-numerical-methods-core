# ABS non lineari multistep e quasi-Newton

Codice: `cpp/include/absla/nonlinear_multistep.hpp`, test `cpp/tests/test_nonlinear_multistep.cpp`
(25 controlli), benchmark `cpp/examples/benchmark_nonlinear_multistep.cpp` (output in
`docs/results/benchmark_nonlinear_multistep.txt`). La versione base è in `NONLINEAR_ABS.md`.

Fonte: A. Galántai, E. Spedicato, *ABS methods for nonlinear systems of algebraic equations*,
Università di Bergamo, 2007, <https://hdl.handle.net/10446/329>, sezioni 5.1 e 5.3.

## Cosa è implementato

| funzione | algoritmo della rassegna | idea | costo per iterazione |
|---|---|---|---|
| `solve_multistep` | N3 (a blocchi, multistep) | uno sweep ABS, poi `t` sweep con le stesse direzioni, solo valori di f | 1 Jacobiano, ordine t+2 |
| `solve_quasi_newton`, `InverseN8` | N8, N10 | Jacobiano solo in x0, poi Broyden; P = A^-1 con Sherman-Morrison | O(n^2) |
| `solve_quasi_newton`, `QRN9` | N9, N11 | come sopra, A^T = QR aggiornata con rotazioni di Givens | O(n^2) |
| `solve_quasi_newton`, `GeneralN7` | N7 (Huang) | sweep completo sulle righe fisse di A (serve da controllo) | O(n^3) |
| `moving = false` | Broyden classico | tutte le f nello stesso punto: è il riferimento | O(n^2) |

Scelte di lettura: V = I ovunque; u_k = y_k (ogni blocco è derivato nel punto corrente);
in N3 la somma che definisce u_k è intesa fino a k. `restart_on_increase` (ricalcolare lo
Jacobiano quando ||F|| cresce) è un'aggiunta nostra, disattivata di default.

## Cosa verificano i test

- t = 0 coincide con l'ABS non lineare base; un blocco di dimensione n coincide con il
  metodo di Shamanskii (Newton con passi a Jacobiano fisso).
- Ordine misurato 2.04, 3.10, 4.14 per t = 0, 1, 2: il Teorema 5 della rassegna (t+2).
- N7 e N9 danno gli stessi iterati; con punti fissi le forme inversa e QR coincidono
  (entrambe sono Broyden).
- Quasi-Newton: un solo Jacobiano per tutta la risoluzione, costo per iterazione x4 quando n
  raddoppia.
- Le equazioni dipendenti vengono tolte dal blocco.

## Risultati

La rassegna non contiene tabelle numeriche: riassume a parole gli esperimenti di Jeney e
Galántai, pubblicati in lavori che non abbiamo. Il confronto è quindi con quelle conclusioni,
sui nostri problemi test.

**Multistep.** Su Schubert-Broyden n = 100, t = 2 porta da 4 a 2 iterazioni e da 409 a 209
valutazioni equivalenti di F. A n = 400 (t = 3) le moltiplicazioni e il lavoro su F si
dimezzano, ma il tempo è peggiore di Newton (29 ms contro 22) per gli accessi in memoria della
nostra H esplicita. Il guadagno c'è quando valutare F e lo Jacobiano costa più dell'algebra.

**Quasi-Newton, problemi facili.** N9 e N11 sono i più veloci: su Schubert-Broyden n = 400,
10 ms e 5 ms contro 22 di Newton, con un solo Jacobiano. Il numero di iterazioni è uguale a
quello di Broyden.

**Quasi-Newton, robustezza** (7 problemi x 4 punti iniziali, 28 casi, senza restart):

| | t = 1 | t = 3 |
|---|---|---|
| Broyden inverso / QR | 25 / 24 | 22 / 22 |
| ABS N8 / N9 (N10 / N11) | 15 / 18 | 26 / 16 |

- La rassegna riporta che N8/N9 sono "quasi buoni quanto Broyden". Nei nostri casi lo sono sui
  problemi regolari, ma risolvono meno problemi difficili (Powell singolare, Brown).
- Riporta che il multistep QR è un po' meglio di Broyden multistep QR: qui no (16 contro 22).
- Riporta che il multistep con l'inversa è circa pari: qui è un po' meglio (26 contro 22).
- Con il restart N9 sale a 25 casi (Broyden QR: 27).

Con smorzamento e Jacobiano ricalcolato quando serve (`solve_quasi_newton_robust`) i casi risolti crescono molto:
vedi `NONLINEAR_ROBUST.md`, sez. 5.

Le differenze possono dipendere dai problemi test (Jeney ne usava 100, da una raccolta che non
abbiamo) e dalla line search, che nella rassegna non è specificata.

## Non fatto

- Gli algoritmi N4-N6 (versioni alle differenze di Schmidt-Hoyer e Jeney) sono ora in `NONLINEAR_ROBUST.md`.
- Raccolta di test di Roose e altri, usata da Jeney.
- Versioni a memoria contigua per rendere competitivo il tempo del multistep.
