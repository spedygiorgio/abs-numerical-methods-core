# Disuguaglianze lineari con i metodi ABS

Fonti (PDF solo in locale, chiavi di `papers/LITERATURE.md`; i numeri di formula sono quelli degli articoli):

- **ESM04**: Esmaeili, Mahdavi-Amiri, Spedicato, *Explicit ABS solution of a class of linear inequality
  systems and LP problems*, Bull. Iranian Math. Soc. 30 (2004) 21-38.
- **MCM07**: Pang, Spedicato, Xia, Wang, *A method for solving the system of linear equations and linear
  inequalities*, Math. Comput. Modelling 46 (2007) 823-836.

| file | contenuto |
|---|---|
| `cpp/include/absla/explicit_inequalities.hpp` | `explicit_solution`: tutte le soluzioni di `A x <= b`, m <= n; `solve_explicit_lp` |
| `cpp/include/absla/linear_inequalities.hpp` | `solve_linear_inequalities`: `A x = b`, `C x <= d` di dimensioni e rango qualsiasi; `find_nonnegative_solution` |
| `cpp/tests/test_explicit_inequalities.cpp`, `test_linear_inequalities.cpp` | 90 controlli (in ctest) |
| `cpp/examples/benchmark_inequalities.cpp`, `scripts/inequalities_vs_highs.py` | misure; output in `docs/results/benchmark_inequalities.txt` |

## 1. Soluzione esplicita, m <= n (ESM04)

`x` risolve `A x <= b` se e solo se risolve `A x = y` per qualche `y <= b`. Un metodo ABS risolve
`A x = y` per tutti gli y insieme, perché i vettori di ricerca non dipendono dal termine noto:

    { x : A x <= b } = { x* - R gamma - H^T q :  gamma >= 0,  q libero }          (3.11)

con `R = A_W^{-T} = P L^{-1}` inversa destra di A, `x* = R b`, H Abaffiana finale. Vale per ogni metodo
ABS con `z_i = w_i`; il test lo verifica con parametri e `H_1` casuali. Il programma lineare
`max c^T x, A x <= b` si risolve guardando i segni di `u = R^T c` (i moltiplicatori) e se `H c = 0`,
senza iterazioni (Teorema 3.10). Se è illimitato il codice restituisce anche la direzione.

Osservazioni sull'articolo:

- Il fattore `d = |det(W^T H_1 A^T)|` (matrice `M = d R`) serve nel caso intero. Nei reali riscala solo
  gamma e non è calcolabile: sulle nostre matrici casuali vale 10^140 per n = 200 e 10^338 per n = 400,
  oltre il massimo di un double. Usiamo d = 1: gamma sono gli scarti e u i moltiplicatori.
- Il Teorema 3.10(c) parla di infinite soluzioni ottime. Se m = n e nessun `u_i` è zero la soluzione è una sola.
- Serve che le righe di A siano indipendenti: è una classe ristretta, come dicono gli autori.

## 2. Equazioni e disuguaglianze qualsiasi (MCM07)

**Primo stadio.** L'implicit LX dà la soluzione generale `x = x1 + Z q` di `A x = b`. Restano le
disuguaglianze `G q + e <= 0`, con `G = C Z`.

**Secondo stadio.** Si minimizza la massima violazione `f(q) = max_i (g_i^T q + e_i)`, convessa e lineare a
tratti. Il sistema ha soluzione se e solo se f scende a zero o sotto.

- `ActiveSet` (predefinito): insieme attivo su tutte le variabili. La direzione di massima discesa è
  proiettata con un'Abaffiana di Huang costruita sulle righe attive; ogni passo aggiunge o toglie una riga.
- `ParallelBlocks`: il metodo ABS-MPVT dell'articolo. A ogni iterazione p problemi piccoli indipendenti,
  poi un problema che combina i p passi.

### La regola di arresto stampata può sbagliare

L'articolo (passi SB.2 e SC) si ferma quando q è un minimo lungo **uno** dei blocchi; se lì f > 0,
dichiara il sistema impossibile. Con blocchi di coordinate non è corretto, perché f non è derivabile:

    2 q1 - q2 <= -1,   -q1 + 2 q2 <= -1

ha la soluzione (-1, -1), ma da q = 0 né q1 né q2 da sole riducono f. Il Lemma 4.2 lo esclude solo perché il
Lemma 4.1 suppone che il sottogradiente stia nello spazio generato da `T_l`, condizione che l'algoritmo
non impone. Su 200 sistemi casuali **con** soluzione per riga (blocchi di coordinate, p = 2):

| disuguaglianze x incognite | dichiarati impossibili | non finiti in 200 iterazioni |
|---|---|---|
| 4 x 4 | 2 | 8 |
| 8 x 4 | 57 | 40 |
| 16 x 4 | 105 | 65 |
| 20 x 10 | 72 | 68 |
| 40 x 20 | 54 | 132 |
| 80 x 20 | 78 | 122 |

Le nostre due varianti: 0 errori in tutte le righe.

**Correzione.** Il primo blocco `T_0` è generato dai gradienti delle righe più violate, comprese tutte
quelle attive. Allora un minimo lungo `T_0` è un minimo di f. Dimostrazione: se 0 è nel sottodifferenziale
lungo il blocco, esiste `s = sum lambda_i g_i` (righe attive, lambda >= 0, somma 1) con `T_0^T s = 0`. Ma s
sta nello spazio generato da `T_0`, quindi `s = 0`, cioè 0 è nel sottodifferenziale di f. Inoltre, se f
scende troppo poco, prosegue l'insieme attivo dal punto raggiunto, e solo lui può dire "impossibile".

Un refuso: nella definizione di `d_ij` dopo la (3.5) il primo termine contiene `x_{m+1}`; dal conto deve
essere `q^(k)`.

### Ogni "impossibile" ha la sua prova

Il risultato contiene y e lambda >= 0 (lemma di Farkas) con

    A^T y + C^T lambda = 0,     b^T y + d^T lambda = -1.

Una soluzione x darebbe 0 <= -1. y viene dai fattori ABS (`A P = L`, un sistema triangolare). Il codice
controlla il certificato sui dati originali prima di rispondere e ne riporta l'errore e: anche con errore,
una soluzione dovrebbe avere norma almeno 1/e. Se il controllo fallisce la risposta è `Undecided`.

Nei test 3000 sistemi interi piccoli e molto degeneri, risolti con le due varianti: 6000 risposte su 6000
verificate per sostituzione o con il certificato.

## 3. Tempi

Millisecondi, migliore di 3, 4 core. f = con soluzione, i = impossibile per 10^-3. La colonna GI è
`find_feasible_point` di `quadratic_programming.hpp` (Goldfarb-Idnani con l'Abaffiana di Huang).

| disug. x incognite | insieme attivo | 4 blocchi | GI | HiGHS (simplesso duale, da scipy) |
|---|---|---|---|---|
| 500 x 25 f | 1.2 | 32 | 0.28 | 6.6 |
| 1000 x 50 f | 12 | 53 | 2.3 | 29 |
| 2000 x 100 f | 134 | 465 | 22 | 172 |
| 2000 x 100 i | 123 | 222 | 21 | 216 |
| 4000 x 200 f | 1533 | 7163 | 247 | 1334 |
| 4000 x 200 i | 1648 | 2811 | 299 | 9079, senza risposta |

- **I blocchi paralleli non convengono**: sempre più lenti dell'insieme attivo, anche con 4 thread, e in
  tutti i 24 casi della tabella completa è stato l'insieme attivo a finire il lavoro. L'articolo non
  contiene esperimenti numerici e li indica tra gli sviluppi futuri.
- **Il metodo più veloce è Goldfarb-Idnani** con l'Abaffiana di Huang (l'idea di Zhang 1995), tranne che nei
  casi più piccoli, dove i due sono vicini. Per un punto ammissibile conviene quello
  (`quadratic_programming.hpp`). Il codice di questa pagina dà in più il
  certificato di impossibilità.
- HiGHS è un risolutore generale per problemi sparsi; qui le matrici sono piene e piccole, il caso a lui meno
  adatto, e il tempo comprende la chiamata da Python. In 4 dei 12 sistemi impossibili termina con
  "stato sconosciuto". Il confronto non dice nulla sui problemi sparsi grandi.

## 4. Che cosa viene dagli articoli e che cosa è nostro

| dagli articoli | ricavato qui |
|---|---|
| rappresentazione (3.11), Oss. 3.4, Lemma 3.1, Teorema 3.10 | direzione illimitata del programma lineare; base Z al posto di H |
| i due stadi, i blocchi, la sincronizzazione (3.3) | risolutore del minimax (l'articolo lo lascia libero) |
| `A x = b, x >= 0` come caso particolare (Oss. 5.1) | scelta di `T_0`, passaggio all'insieme attivo, certificato |

Le formule sono state lette dal testo dei PDF e, per i punti dubbi, dalle immagini delle pagine.

## 5. Che cosa manca

- Usare Goldfarb-Idnani come terza scelta del secondo stadio.
- Matrici sparse.

Dalla versione 2.1 `solve_linear_inequalities`, con il certificato, è anche in C (`absp_dfeasible`) e in Python
(`feasible`). La soluzione esplicita di ESM04 resta solo in C++.
