# Algoritmo simmetrico di Xia e metodi a direzioni ammissibili

Fonte: Spedicato e Xia, *ABS methods for nonlinear optimization*, in E. Spedicato (a cura di),
*Algorithms for Continuous Optimization*, NATO ASI 434, Kluwer 1994, pp. 333-356, sezioni 4.2, 8 e 9
(`papers/LITERATURE.md`, chiave NATO94; PDF solo in locale). I numeri di formula sono quelli del capitolo.

| file | contenuto |
|---|---|
| `cpp/include/absla/xia.hpp` | `XiaAbaffian`: algoritmo di Xia con aggiunta e rimozione di righe e aggiornamento BFGS di G |
| `cpp/include/absla/incremental.hpp` | `IncrementalLx::remove_equation`: rimozione di un'equazione dall'implicit LX compatto |
| `cpp/include/absla/quadratic_programming.hpp` | `solve_qp`, `solve_equality_qp`, `find_feasible_point` |
| `cpp/include/absla/feasible_direction.hpp` | `minimize_linear_constraints`: Wolfe, Rosen e Xia come un solo metodo |
| `cpp/tests/test_xia.cpp`, `test_qp.cpp`, `test_feasible_direction.cpp` | 76 controlli (in ctest) |
| `cpp/examples/benchmark_active_set.cpp`, `scripts/qp_vs_quadprog.py` | misure; output in `docs/results/benchmark_active_set.txt` |

## 1. L'algoritmo di Xia

È il metodo di Huang (`z_i = w_i = a_i`) con `H_1 = G^-1`, G simmetrica definita positiva. Se G è
l'hessiana, o una sua approssimazione, l'Abaffiana finale è

    H = G^-1 - G^-1 A^T (A G^-1 A^T)^-1 A G^-1                 (8.7), (9.5)

e `d = -H g` è il passo di Newton che resta sui vincoli `A x = b`. Il codice non memorizza H ma la
base completa dei vettori di ricerca normalizzati, `J = [P | P*]`, con

    J J^T = G^-1   (9.10),    H = P* P*^T   (8.13),    A P = R^T,  R triangolare superiore.

Sono esattamente le matrici J e R del metodo di Goldfarb e Idnani (1983): i due metodi coincidono
anche nell'implementazione, non solo nella direzione.

### Aggiungere e togliere un vincolo

- **Aggiunta**: una riflessione di Householder sulle colonne di P*. Costo O(n(n-m)).
- **Rimozione della riga k**: rotazioni piane sulle colonne di P da k in poi. Costo O(n(m-k)).
- La variazione di H è di **rango uno**: `H_new = H + u u^T / (y^T y)`, con `R^T y = e_k`, `u = P y`.
  Il capitolo (p. 351) dice che la correzione ha rango uno e che i vettori vengono da sistemi
  triangolari, ma rimanda a Xia, Liu e Zhang (1993), che non abbiamo, per le formule.
- Per l'**implicit LX compatto** la rimozione è lo scambio inverso di quello fatto dal passo ABS:
  l'equazione esce, una variabile pivot torna libera. Serve anche `B^-1` (B = colonne pivot), che si
  ottiene con lo stesso scambio. Costo O(nm). Si attiva con `removable = true`; senza, la classe
  si comporta e costa come prima.

### Che cosa viene dal capitolo e che cosa è ricavato da noi

| dal capitolo | ricavato qui (e verificato nei test) |
|---|---|
| (8.3), (8.6)-(8.20), (9.3)-(9.12), lette dalle immagini delle pagine | formula esplicita della correzione di rango uno |
| costo O(n^2) di aggiunta e rimozione | aggiunta con Householder, rimozione con rotazioni |
| esistenza dell'aggiornamento quasi-Newton di H in O(n^2) | formula BFGS per J; R non cambia se il passo resta sui vincoli |
| Wolfe, Rosen, Goldfarb-Idnani come casi della classe | rimozione nell'implicit LX compatto |
| | strategia dell'insieme attivo e ricerca lineare di `feasible_direction.hpp` |

## 2. Una sola classe per tre metodi classici

Ogni direzione ammissibile ha la forma `d = -H^T Z H g`, Z simmetrica definita positiva (8.8).

| Abaffiana | Z | metodo |
|---|---|---|
| implicit LX | I | gradiente ridotto di Wolfe (1967) |
| Huang | I | proiezione del gradiente di Rosen (1960) |
| Xia, `H_1 = G^-1` | G | Goldfarb-Idnani (1983), Newton o quasi-Newton proiettato |

I test confrontano ogni direzione con la sua definizione classica.

### Tre osservazioni sul testo

1. **Per Xia serve Z = G, non Z = I.** Il capitolo presenta i tre metodi come casi della (8.6), cioè
   Z = I, e CEJOR10 scrive "for W = I". Con `H_1 = G^-1`, però, `H^T H g` non è la (8.7). Con Z = G
   torna tutto, perché un'Abaffiana soddisfa `H H_1^-1 H = H`, quindi `H^T G H g = H g`.
2. **Segno della (8.6).** Con `x_new = x - alpha p` (8.1) la discesa richiede `p^T g > 0` (8.4),
   mentre la (8.6) ha `p = -H^T H g`. Probabilmente è un refuso.
3. **La direzione (8.19) non dipende dall'Abaffiana.** Le colonne di `U*` sono una base di Null(A), e
   il minimo del modello quadratico su Null(A) è lo stesso con qualunque base: è sempre la (8.7). Il
   capitolo distingue invece Huang (Goldfarb-Idnani) da implicit LU ("un metodo considerato da
   Fletcher"): cambia l'implementazione, non la direzione.

   Ne segue una risposta semplice alla domanda lasciata aperta a p. 350, se le classi (8.6) e (8.19)
   generino le stesse direzioni. Sia N una base di Null(A). Le direzioni (8.19) sono `-N M N^T g` con
   `M = (N^T G N)^-1`, e al variare di G si ottiene ogni M simmetrica definita positiva. Nella (8.8)
   `H = V N^T` con V di rango pieno, quindi `H^T Z H = N (V^T Z V) N^T`: ancora `M = V^T Z V`
   qualunque, al variare di Z. Le due classi quindi **coincidono** se Z è libera. È un argomento
   nostro, di poche righe: conviene farlo controllare a chi conosce la letteratura prima di citarlo.

## 3. Uso

```cpp
#include "absla/absla.hpp"
using namespace absla;

// minimo di 1/2 x^T G x + g^T x;  prime c.equalities righe a^T x = b, le altre a^T x >= b
LinearConstraints c{A, b, 2};
QpResult q = solve_qp(G, g, c);                     // q.x, q.lambda, q.active, q.status

// funzione regolare qualunque; x0 può non essere ammissibile
Objective f = [&](const Vector& x, Vector& grad) { grad = ...; return ...; };
FeasibleDirectionResult r = minimize_linear_constraints(f, c, x0);   // Xia con BFGS

// Abaffiana con righe che entrano ed escono
XiaAbaffian h(G);
h.add_row(a);  h.remove_row(0);  Vector d = h.apply(grad);           // d = H g
```

`find_feasible_point(c, x0)` dà il punto ammissibile più vicino a x0, o dimostra che non esiste:
è `solve_qp` con G = I, cioè Huang con la strategia di Goldfarb-Idnani (Zhang 1995).

## 4. Risultati

Xeon 2.1 GHz, un core, `cmake -DABSLA_NATIVE=ON`.

**Costo di un cambio** (millisecondi, n/2 righe presenti; rimozione della prima riga, il caso peggiore):

| n | Xia: aggiunta | rimozione | da capo | LX: aggiunta | rimozione | da capo |
|---|---|---|---|---|---|---|
| 200 | 0.031 | 0.079 | 3.9 | 0.020 | 0.010 | 0.9 |
| 800 | 0.57 | 1.45 | 308 | 0.35 | 0.22 | 62 |

A n = 800 togliere un vincolo costa circa 200 volte meno che ripartire (Xia) e 290 volte meno (LX).
Dopo 5000 cambi casuali (n = 20) l'errore su H è 8e-15 e `|A Z|` per l'implicit LX è 5e-15.

**Programmazione quadratica.** 300 problemi casuali piccoli coincidono con la ricerca esaustiva su
tutti gli insiemi attivi. Contro `quadprog` (codice C dello stesso metodo), 3n disuguaglianze:

| n | absla | quadprog |
|---|---|---|
| 100 | 9.0 ms | 6.6 ms |
| 200 | 65 ms | 46 ms |
| 400 | 625 ms | 461 ms |

Le soluzioni coincidono (tabella completa nel file dei risultati). **Nessun vantaggio di velocità**:
è lo stesso algoritmo, e il nostro codice è circa 1.4 volte più lento. Con cond(G) = 1e10 `quadprog` si ferma
su un punto non ottimo (obiettivo +2.3%) se la funzione non viene prima scalata; il nostro no.

**Direzioni ammissibili** (n = 50, 100 disuguaglianze, tolleranza 1e-6), iterazioni:

| cond(G) | Wolfe | Rosen | Xia (BFGS) |
|---|---|---|---|
| 1e1 | 410 | 50 | 47 |
| 1e2 | 145 | 60 | 54 |
| 1e3 | 1048 | 151 | 74 |
| 1e4 | 4979 | 678 | 118 |

Wolfe e Rosen sono metodi di massima discesa sulla faccia attiva: convergenza lineare, che peggiora
con il condizionamento. Il metodo da usare è Xia; gli altri due servono a mostrare l'unificazione.
Tutti e tre risolvono sette problemi di Hock-Schittkowski a vincoli lineari (HS28, 35, 36, 62, 76, 86, 112).

## 5. Limiti

- Matrici dense. Per problemi grandi e sparsi serve un'altra rappresentazione (`kkt_sparse.hpp`
  tratta solo vincoli di uguaglianza).
- `solve_qp` richiede G definita positiva.
- `minimize_linear_constraints` trova un punto di Kuhn-Tucker, che per funzioni non convesse può non
  essere il minimo globale. Nei vertici degeneri usa la regola di Bland dopo molti passi nulli: per
  Rosen e Xia non è una garanzia formale contro i cicli.
- Se un'equazione ridondante viene saltata da `IncrementalLx` e poi si toglie una di quelle da cui
  dipendeva, l'equazione saltata non rientra da sola. I due risolutori di questo documento tengono
  conto delle disuguaglianze controllandole tutte a ogni passo.
- Dalla versione 2.1 `solve_qp` è anche in C (`absp_dqp`) e in Python (`qp`), dalla 2.2 anche `minimize_linear_constraints` con il
  metodo di Xia (`absp_dminimize`).
- Il criterio di arresto di Xia non dipende dalle unità di misura. Su 108.000 problemi casuali con f moltiplicata per 1e-12, 1 o 1e12 e
  x per 1e-9, 1 o 1e9, 9 finiscono senza raggiungere la tolleranza. Sui 64.800 quadratici convessi nessun
  risultato dato per buono è sbagliato. Prima, con gradienti piccoli, il punto iniziale era quasi sempre preso per soluzione.
