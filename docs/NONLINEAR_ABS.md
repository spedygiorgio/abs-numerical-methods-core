# ABS non lineari: implementazione e confronto con Newton

Codice: `cpp/include/absla/nonlinear.hpp` (metodi), `cpp/include/absla/nonlinear_problems.hpp`
(funzioni test), `cpp/tests/test_nonlinear.cpp` (35 controlli, in ctest),
`cpp/examples/benchmark_nonlinear.cpp` (tabelle; output in `docs/results/benchmark_nonlinear.txt`).

## Fonti

- Abaffy, Galántai, Spedicato, *The local convergence of ABS methods for nonlinear algebraic
  equations*, Numer. Math. 51 (1987) [NM87]: definizione della classe e convergenza locale quadratica.
- Bodon, Del Popolo, Lukšan, Spedicato, arXiv math/0106029 (in `papers/`): descrizione dei
  codici Fortran 77 nl-huang1, nl-huang2, nl-ilu, dei criteri di arresto, della line search a
  dimezzamento e delle tabelle numeriche. I sorgenti Fortran non sono nel paper: questa è una
  riscrittura dalla descrizione pubblicata.
- La rassegna Galántai-Spedicato (2007) è solo sul PC locale (PDF di rivista, non in git) e
  **non è stata letta** in questa fase: l'implementazione si basa sulle due fonti sopra e sui
  risultati classici (metodi di Brown 1969 e Brent 1973 come membri della classe). Le parti della
  rassegna non ancora coperte sono elencate in fondo.

## L'idea

Newton valuta tutte le righe dello Jacobiano e tutte le componenti di F nello stesso punto x_k.
L'ABS non lineare risolve le equazioni una alla volta e valuta la riga i e f_i nel punto
**corrente** y_i, che soddisfa già (linearizzate) le prime i-1 equazioni:

```
y_1 = x_k, H_1 = I
per i = 1..n:  a_i = grad f_i(y_i),  p_i = H_i^T z_i
               y_{i+1} = y_i - f_i(y_i)/(p_i^T a_i) p_i
               H_{i+1} = H_i - H_i a_i p_i^T/(p_i^T a_i)
x_{k+1} = y_{n+1}
```

È un Newton "alla Gauss-Seidel": le informazioni nuove si usano appena disponibili. Una
iterazione maggiore costa n valutazioni di componenti e n righe di gradiente, come un passo di
Newton.

## Cosa c'è nella libreria

| metodo | corrisponde a | moltiplicazioni per sweep (misurate) |
|---|---|---|
| `Huang` | nl-huang1, z_i = a_i, H simmetrica esplicita | ~1.5 n^3 (paper: 3/2 n^3) |
| `ModifiedHuang` | nl-huang1, direzione riproiettata | ~2.5 n^3 (paper: 5/2 n^3) |
| `HuangOrthonormal` | tipo Brent: H_i = Q_i Q_i^T con base ortonormale | ~2 n^3 |
| `ImplicitLU` | nl-ilu / metodo di Brown, pivoting di colonna, H compatta | ~n^3/3 (paper: n^3/3) |
| `Newton` | riferimento: Jacobiano intero in x_k, LU con pivoting parziale | ~n^3/3 |

Opzioni:
- `Derivatives::Analytic | FiniteDifference | ReducedFiniteDifference`. La terza calcola solo le
  derivate che il metodo usa davvero: H_i a_i richiede le derivate di f_i lungo le n-i+1
  direzioni che generano il range di H_i^T, quindi **n(n+1)/2 derivate per sweep invece di n^2**
  (il vantaggio storico dei metodi di Brown e Brent). Disponibile per `ImplicitLU` e
  `HuangOrthonormal`.
- `RowPoint::Moving` (ABS vero) oppure `RowPoint::Frozen` (righe in x_k: lo sweep diventa una
  risoluzione ABS lineare del sistema di Newton, e gli iterati coincidono con quelli di Newton).
- Righe dipendenti saltate (y_{i+1} = y_i) come nei codici Fortran; i quattro criteri di
  arresto del paper (residuo, passo piccolo "(x)", nessun progresso "(o)", itmax); line search a
  dimezzamento opzionale.
- Statistiche: iterazioni, valutazioni di componenti, derivate scalari ottenute, moltiplicazioni
  stimate, tempo, storia di ||F||_inf e stima dell'ordine di convergenza (`estimated_order`).

## Cosa verificano i test

1. Righe congelate in x_k: gli iterati dei quattro metodi ABS coincidono con Newton (2e-16).
2. Huang, Huang modificato e Huang ortonormale danno gli stessi iterati (1e-14).
3. Su un sistema affine uno sweep è una risoluzione esatta.
4. Convergenza quadratica (ordine stimato 1.92-1.96) per Huang, Brent, Brown e Newton.
5. Rosenbrock esteso: tutti gli ABS convergono in **1 sweep** (come nelle tabelle del paper),
   Newton in 2.
6. Differenze finite ridotte: esattamente n(n+1)/2 derivate per sweep (210 per n = 20 contro le
   400 di Newton), con la stessa convergenza della versione analitica.
7. Sistema consistente con Jacobiano singolare: gli ABS saltano la riga dipendente e convergono,
   Newton con LU si ferma.
8. Powell singolare converge linearmente; Brown quasi lineare n = 20 converge con la line search.

## Risultati principali (`benchmark_nonlinear`)

**Confronto con le tabelle di math/0106029 (doppia precisione).**

- Rosenbrock (n = 2, 10, 100, tutti i punti iniziali): 1 sweep per ogni metodo ABS, come nel paper.
  Newton ne richiede 2-3.
- Schubert-Broyden n = 10, 50, 100: 5-6 / 8-10 / 11-14 sweep per x0, 10x0, 100x0; il paper riporta
  5 / 8-10 / 11-13. Newton è uguale o leggermente migliore (5 / 8 / 11).
- Brown quasi lineare n = 4: ABS Huang in 5 sweep (paper: 5), LU implicito in 6 (paper: 6);
  da 10x0 il LU implicito fallisce, **come nel paper**. Newton richiede 15-25 passi e da 1.1x0
  si blocca senza line search.
- Brown quasi lineare n = 20: tutti gli ABS arrivano a 3.6e-15 (livello di arrotondamento, quindi
  il criterio "(o)" del paper scatta allo stesso modo). **Newton diverge** da x0 (primo passo a
  ~1e7) ed è salvato dalla line search solo da 1.1x0. È il caso per cui Brown inventò il suo
  metodo: l'equazione prodotto viene trattata per ultima, in un punto che soddisfa già le
  equazioni lineari.
- Powell singolare: tutti convergono linearmente in 30-37 sweep (paper: Huang 44-55). Una
  differenza: nel paper il LU implicito diverge senza line search, qui converge in 31-37 sweep.
  Probabile causa: scelta del pivot in caso di parità o dettagli della soglia di dipendenza del
  codice originale, che non possiamo verificare senza i sorgenti.

**Jacobiano riga per riga (differenze finite, fino a ||F|| <= 1e-10).**

| problema | Newton FD | Brown, FD ridotte | Brent, FD ridotte |
|---|---|---|---|
| Schubert-Broyden n = 200 | 4 it, 161 800 valutazioni f_i | 4 it, 82 200 | 4 it, 82 200 |
| Brown quasi lineare n = 20 | si blocca | 8 it, 2 020 | 4 it, 1 020 |
| Rosenbrock esteso n = 100 | 12 it, 125 500 | 2 it, 10 600 | 2 it, 10 600 |

Con lo stesso numero di iterazioni gli ABS ridotti dimezzano il costo delle derivate; quando
convergono in meno iterazioni (Rosenbrock, Brown) il risparmio arriva a 10 volte.

**Costo per iterazione (Schubert-Broyden, gradienti analitici).** Il LU implicito costa
0.335 n^3 moltiplicazioni per sweep, esattamente come l'eliminazione di Gauss di Newton; i metodi
di Huang costano 4.5-7.5 volte di più (1.5 / 2.0 / 2.5 n^3), come previsto dal paper. A n = 400
il LU implicito è il 40% più lento di Newton in tempo (11.3 contro 8.1 ms per iterazione) per gli
accessi indiretti della memorizzazione compatta.

## Valutazione onesta

- Dove gli ABS non lineari vincono: problemi in cui alcune equazioni sono lineari o "quasi
  lineari" e il loro soddisfacimento rende più facili le altre (Rosenbrock, Brown); derivate
  costose ottenute per differenze finite (fattore 2 garantito); Jacobiani singolari ma con
  sistema consistente.
- Dove no: su problemi "generici" ben posti (Schubert-Broyden) Newton converge nello stesso
  numero di iterazioni o una in meno, e con la stessa aritmetica. I metodi di Huang costano
  molto di più per iterazione; servono solo se si vuole la stabilità delle proiezioni ortogonali.
- Gli ABS dipendono dall'ordine delle equazioni (Newton no). Non è stato ancora studiato un
  criterio di riordino.

## Non ancora fatto (possibili passi successivi)

- Lettura della rassegna Galántai-Spedicato 2007 (serve l'accesso alla cartella `papers/` sul PC):
  confronto puntuale con i teoremi e le varianti che vi sono descritte.
- Versioni a blocchi (più equazioni per passo), metodi quasi-Newton ABS (aggiornamento di H senza
  ricalcolare le derivate), ABS per minimi quadrati non lineari.
- Line search più moderna (Armijo sul merito ||F||^2) e globalizzazione trust-region, per un
  confronto equo con solutori attuali (MINPACK hybrj, KINSOL).
