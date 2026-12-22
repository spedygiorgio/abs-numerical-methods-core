# Equazioni normali del secondo tipo: AAᵀx = b senza formare AAᵀ

Codice: `cpp/include/absla/normal_equations.hpp`. Test: `cpp/tests/test_normal_equations.cpp` (30 controlli).
Esperimenti: `cpp/examples/benchmark_normal_equations.cpp`, risultati completi in
`docs/results/benchmark_normal_equations.txt`.

Fonte: E. Spedicato, M. Bonomi, *Application of ABS methods to the primal-dual interior point method for
linear programming*, Università di Bergamo, Serie Ricerca 6 (2007), <http://hdl.handle.net/10446/295>.

## Il metodo

Posto y = Aᵀx, il sistema si divide in due sistemi che contengono solo A:

1. **Ay = b**, risolto con Huang partendo da zero: dà la soluzione di norma minima, che è proprio Aᵀx;
2. **Aᵀx = y**, sovradeterminato ma compatibile, risolto con un metodo ABS qualsiasi.

Sono implementate tre varianti del secondo stadio:

| Variante | Funzione | Costo del secondo stadio |
|---|---|---|
| come nell'articolo: Huang anche su Aᵀx = y | `SecondStage::Huang` | O(m²n) |
| articolo, caso A = BD⁻¹: base di Bᵀ calcolata una volta sola | `ScaledNormalEquations::solve_fixed_basis` | O(m²) |
| **nostra (predefinita)**: riuso dei coefficienti di Huang del primo stadio, A = LQᵀ, quindi Lᵀx = t | `SecondStage::ReuseFactors`, `ScaledNormalEquations::solve` | O(m²) |

La terza variante è, in termini classici, una fattorizzazione LQ di A ottenuta con Gram-Schmidt
riortogonalizzato: x è il vettore dei moltiplicatori di Lagrange di min ‖y‖ con Ay = b.

## Confronto con le tabelle dell'articolo (n = 200)

R1 è il residuo di Huang applicato direttamente ad AAᵀ, R2 quello del sistema esteso. L'articolo non dice
come è misurato R2. Noi abbiamo misurato separatamente:

* il residuo del problema originale, ‖A(Aᵀx) − b‖;
* il residuo del secondo stadio, ‖Aᵀx − y‖.

**Tabella 1, matrice di Micchelli**

| m | R1 articolo | R1 nostro | R2 articolo | nostro ‖Aᵀx − y‖ | nostro ‖A(Aᵀx) − b‖ |
|---|---|---|---|---|---|
| 50 | 1.7e-7 | 1.5e-7 | 4e-11 | 3.1e-11 | 2.6e-7 |
| 100 | 4.8e-7 | 3.6e-7 | 6.2e-11 | 4.8e-11 | 5.0e-7 |
| 150 | 7.7e-7 | 6.2e-7 | 1.4e-10 | 7.0e-11 | 5.7e-7 |
| 198 | 1.3e-6 | 9.6e-7 | 1e-10 | 1.3e-10 | 1.3e-6 |

(colonne nostre: variante dell'articolo; anche gli errori E1 ed E2 hanno lo stesso ordine di grandezza)

**Che cosa se ne ricava.** I valori R2 dell'articolo coincidono, a meno di un fattore 2, con
‖Aᵀx − y‖, non con il residuo di AAᵀx = b. Non possono essere quest'ultimo: per m = 50 si ha ‖b‖ = 6e8, e
il solo arrotondamento di b in doppia precisione vale fino a 7e-8. È quindi molto probabile (non certo: il
codice originale non è disponibile) che le colonne R1 e R2 misurino due grandezze diverse. Misurando lo
stesso residuo per entrambi i metodi, **i quattro ordini di vantaggio della tabella 1 scompaiono**.

**Tabella 2 (Householder, scala 10 e 0.1).** Stessa conclusione: tutti i metodi hanno lo stesso residuo relativo,
fra 1e-15 e 1e-14.

**Tabella 3 (Householder, scala 10⁵ e 10⁻⁵).** L'articolo riporta R1 ≈ 5e10 per m ≥ 100, da cui i "sedici
ordini". Nei nostri test ‖b‖ vale 5e10 - 1e11: un residuo così grande significa che quel calcolo era fallito, non
che era poco preciso. Il nostro Huang modificato su AAᵀ, che salta le righe numericamente
dipendenti, arriva a circa 1e-4, come il sistema esteso.
L'articolo non specifica il vettore di Householder né la tolleranza: noi abbiamo usato u = (1,…,1)/√n, quindi
i confronti delle tabelle 2 e 3 valgono solo come ordine di grandezza.

## Dove il metodo serve davvero

* **Non si blocca.** Quando cond(A) supera circa 1e8, AAᵀ è numericamente singolare e Cholesky, il metodo
  usuale nei codici a punto interno, si interrompe. È successo in tutta la tabella 3 per m ≥ 50 e in 21
  prove su 21 nella tabella 4b per k ≥ 4. Il metodo ABS arriva sempre in fondo.
* **Con tolleranza larga dà un residuo piccolo anche nei casi estremi.** Con `dep_tol = 1e-6` le righe quasi
  dipendenti vengono scartate e nella tabella 4b il residuo relativo resta sotto 1e-13 fino a k = 8. Con la
  tolleranza predefinita x diventa enorme e il residuo peggiora (5e-12 per k = 5, 4e-8 per k = 6, 0.2 per k = 8).

## Limiti

* **L'errore su x non migliora** rispetto a Cholesky finché Cholesky funziona: dipende da cond(A)² per
  qualsiasi metodo, perché già arrotondare b sposta la soluzione esatta di quella quantità.
* **È più lento**: circa 2.5 volte Cholesky (400 × 1200: 173 ms contro 69 ms, codice scalare in entrambi i casi).
  La variante dell'articolo è circa 7 volte più lenta di Cholesky.
* Con matrici sparse il primo stadio riempie Q: non c'è ancora una versione sparsa.
* Il riuso della base di Bᵀ proposto nell'articolo funziona, ma riusare i fattori del primo stadio costa
  uguale e dà un residuo circa dieci volte più piccolo.
* Qui le scalature sono simulate. La prova dentro un vero algoritmo a punto interno è in `INTERIOR_POINT_LP.md`.
