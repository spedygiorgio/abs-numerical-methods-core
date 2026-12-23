# Aggiornamento di rango uno

Fonte: K. Amini, *Solving rank one revised linear systems by the scaled ABS method*, ANZIAM J. 46
(2004) 225-236 (`papers/LITERATURE.md`, chiave AM04; PDF solo in locale). I numeri di formula sono
quelli dell'articolo.

| file | contenuto |
|---|---|
| `cpp/include/absla/rank_one.hpp` | `solve_rank_one_revised`: l'Algoritmo 1 di Amini, per ogni metodo della classe ABS scalata |
| `cpp/include/absla/incremental.hpp` | `IncrementalLx::rank_one_update`: la stessa idea sulla forma compatta dell'implicit LX, ripetibile; `solve` e `correct` |
| `cpp/tests/test_rank_one.cpp` | 35 controlli (in ctest) |
| `cpp/examples/benchmark_rank_one.cpp` | misure; output in `docs/results/benchmark_rank_one.txt` |

## 1. Il problema e il metodo

Si è risolto `A x = b` e la matrice diventa `A' = A + u v^T`: cambia una riga (`u = e_i`), cambia una
colonna (`v = e_j`, il passo del simplesso), oppure si aggiunge una correzione quasi-Newton. Si vuole la
nuova soluzione generale senza ripartire da zero.

Posto `t = v^T x`, il nuovo sistema equivale a

    A x = b - t u,        v^T x = t.                                  (3.4)

I vettori ABS già calcolati risolvono la prima equazione per ogni t: `x(t) = r2 + t r1 + H^T q`, con
`A r1 = -u`, `A r2 = b` (3.5)-(3.6). Resta una sola equazione scalare. Con `s = H v` e `sigma = 1 - v^T r1`:

| caso | condizione | risultato |
|---|---|---|
| 1(a) | `s = 0`, `sigma != 0` | si ricava t; l'Abaffiana non cambia |
| 1(b) | `s = 0`, `sigma = 0`, `v^T r2 = 0` | il rango scende di uno, r1 entra nello spazio nullo |
| 1(c) | `s = 0`, `sigma = 0`, `v^T r2 != 0` | nessuna soluzione |
| 2 | `s != 0` | un passo ABS in più, con l'equazione `v^T x = t` |

Costo: O(mn + n^2), contro O(mn^2) per ripartire.

## 2. Che cosa abbiamo cambiato o aggiunto

1. **Scelta del pivot.** L'articolo usa il caso 2 appena `s` non è zero. Se v è *quasi* combinazione
   delle righe di A, s è minuscolo e il caso 2 divide per il suo quadrato, anche quando sigma è un
   ottimo pivot. La soluzione trovata è formalmente giusta, ma enorme, e si perdono cifre (tabella 3).
   Per default confrontiamo i due pivot; `RankOnePivot::Paper` segue l'articolo alla lettera.
2. **Righe dipendenti in A.** L'articolo suppone in pratica che `A x = b - t u` abbia soluzione per ogni t.
   Se A ha righe dipendenti e u esce dall'immagine di A, t è determinato e il rango può salire: il caso è
   trattato.
3. **Segno.** A p. 233 l'aggiornamento di `H_{m+2}` è stampato con `+`; con `w^T H v = 1` serve `-`,
   come nella (2.9) dello stesso articolo. Lo riteniamo un errore di stampa.
4. **Aggiornamenti ripetuti.** L'Osservazione 3 suggerisce di applicare due volte l'algoritmo per una
   correzione di rango due (BFGS, DFP). Così com'è scritto non basta: l'algoritmo parte dai vettori
   `p_i` e `k_i` del sistema precedente, ma non produce quelli del sistema modificato. Per le sequenze
   serve una rappresentazione che si aggiorni a sua volta: è il punto 3 qui sotto.

## 3. La versione ripetibile: `IncrementalLx::rank_one_update`

L'implicit LX compatto conserva la tabella `x_B = B^-1 y + C^T x_N` (B = colonne pivot). Si introduce t
come incognita ausiliaria e la si elimina, in uno di due modi:

- **(i)** dividendo per `sigma = 1 + v_B^T B^-1 u`: è la formula di Sherman-Morrison, le colonne pivot restano;
- **(ii)** con due scambi: entra tra i pivot un'incognita libera, ne esce un'altra.

Il modo (i) è impossibile se la nuova B è singolare, anche quando `A'` è una buona matrice con m < n; il
modo (ii) copre proprio quel caso. Si usa (i) quando la correzione di C non supera 1 in modulo, altrimenti
(ii). Queste formule sono ricavate da noi, non vengono dall'articolo. Costo O(nm), e dopo si possono fare
altri aggiornamenti, aggiunte e rimozioni.

Se un'equazione diventa combinazione delle altre, esce dalla tabella e il risultato dice quale
(`RankReduced`); se il nuovo sistema è contraddittorio lo stato resta quello di prima (`Incompatible`).

```cpp
IncrementalLx lx(n, 1e-10, 1e-8, true);          // true = modificabile
for (std::size_t i = 0; i < m; ++i) lx.add_equation(A.row(i), b[i]);
lx.rank_one_update(u, v);                         // A <- A + u v^T
lx.solve(b2);                                     // altro termine noto, O(m^2)
```

## 4. Misure

Un processore, matrici casuali. La tabella completa è in `docs/results/benchmark_rank_one.txt`.

**Tempi** (millisecondi, implicit LX):

| m | n | aggiornamento | da capo | rapporto |
|---|---|---|---|---|
| 100 | 200 | 0.034 | 0.74 | 22 |
| 200 | 400 | 0.171 | 6.90 | 40 |
| 400 | 800 | 0.786 | 62.3 | 79 |
| 800 | 800 | 1.885 | 131 | 70 |

"Da capo" è il nostro `solve_implicit`, non a blocchi: contro LAPACK il rapporto sarebbe minore.

**Quasi dipendenza** (`v = A^T w + eps * rumore`, m = 20, n = 40): norma di x e residuo

| eps | articolo | pivot confrontati | implicit LX |
|---|---|---|---|
| 1e-1 | 9.9, 1e-14 | 1.8, 3e-15 | 2.6, 4e-15 |
| 1e-3 | 9.9e2, 9e-13 | 1.7, 2e-15 | 2.4, 3e-15 |
| 1e-5 | 9.9e4, 7e-11 | 1.7, 3e-15 | 2.4, 3e-15 |
| 1e-7 | 9.9e6, 8e-9 | 1.7, 2e-15 | 2.4, 5e-15 |

**Sequenze lunghe** (una riga sostituita k volte, m = 50, n = 100). La tabella resta accurata: dopo 3000
sostituzioni l'errore su `A B^-1 = I` è 3e-14. La x portata avanti invece **cresce senza limite**
(2e2 dopo 100 sostituzioni, 2e17 dopo 1000): un'incognita che torna libera conserva il suo valore, e la
componente nello spazio nullo si amplifica. Succede anche con sole rimozioni e aggiunte
(`remove_equation`, PR 16), quindi non dipende dall'aggiornamento di rango uno. Il rimedio è `solve(b)`,
che ricalcola x dalla tabella in O(m^2): norma 3.4 e residuo relativo 1e-15 dopo 3000 sostituzioni.

## 5. Limiti

- È algebra equivalente a Sherman-Morrison e allo scambio di base: il vantaggio è nella generalità
  (m < n, soluzione generale, cambio di rango), non in una formula nuova per il caso quadrato.
- Se una matrice intermedia della sequenza è quasi singolare, l'errore che ne nasce resta nella tabella:
  conviene ricostruirla. La classe non se ne accorge da sola.
- Le equazioni ridondanti non sono memorizzate: dopo un aggiornamento vanno ripresentate.
- Non fatti: versione sparsa, uso nel simplesso.

Dalla versione 2.1 `IncrementalLx::rank_one_update` è anche in C (`absp_dstream_rank_one`) e in Python
(`Stream(n, "editable").rank_one`). Lì la soluzione è ricalcolata dalla tabella dopo ogni modifica, quindi x non
cresce nelle sequenze lunghe.
