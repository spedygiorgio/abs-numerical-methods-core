# ABS non lineari: passo smorzato, ordine delle equazioni, versioni alle differenze

Codice: `cpp/include/absla/nonlinear_robust.hpp` (smorzamento, riordino, passo di riserva),
`nonlinear_quasi_newton.hpp` (le stesse protezioni per i quasi-Newton N7-N11 e Broyden),
`nonlinear_difference.hpp` (algoritmi N4-N6), `nonlinear_hard_problems.hpp` (i 14 problemi di MINPACK).
Test: `test_nonlinear_robust` (35 controlli), `test_nonlinear_difference` (35),
`test_nonlinear_quasi_newton` (31). Benchmark:
`benchmark_nonlinear_robust`, `compare_minpack.py`; output in
`docs/results/benchmark_nonlinear_robust.txt`.

## In breve

- Da punti iniziali difficili il LU implicito (Brown) risolve **479 casi su 600** invece di 337, Huang
  modificato 477 invece di 366. Newton, con le stesse protezioni, ne risolve 454; MINPACK (`hybrj`) 395.
- Se l'utente scrive le equazioni in un ordine qualsiasi, il metodo puro scende a 245; con il
  riordino automatico restano 478.
- Non è un vantaggio uniforme: sui problemi di Watson, molto mal condizionati, Newton è nettamente
  migliore (58 casi su 60 contro 11-14).
- Le versioni alle differenze usano circa metà delle valutazioni di F di Newton; con il multistep, sui
  problemi regolari, da un quarto a poco più di un terzo.

- I quasi-Newton ABS con le protezioni risolvono da 442 a 507 casi su 600, contro 90-122 senza. Il migliore, N11,
  supera Broyden protetto (447) e MINPACK (395), e nella mediana calcola un solo Jacobiano.

## Cosa viene dalle fonti e cosa è nostro

- N4, N5, N6: dalla rassegna di Galántai e Spedicato (2007, <https://hdl.handle.net/10446/329>, sez. 5.2).
  I lavori originali di Schmidt-Hoyer e di Jeney non li abbiamo.
- Riordino: la rassegna cita Li, Deng, Wang (Quaderno DMSIA 96/12, Bergamo 1996) senza descriverne
  l'algoritmo. **Non abbiamo quel quaderno**: la misura e le regole qui sono nostre e potrebbero
  differire dalle loro.
- Smorzamento: la rassegna non ne parla. La costruzione è nostra, con strumenti classici (regola di
  Armijo, cammino di Newton, Levenberg-Marquardt). Non è stata controllata da un esperto.

## 1. Passo smorzato

La line search usuale prova i punti x + tau s sul segmento dello sweep. Per Newton funziona sempre; per
uno sweep ABS no, perché le righe sono valutate in punti lontani da x e s può non essere una
direzione di discesa. Il test 3 mostra un caso: sistema trigonometrico n = 2 da (0.5, -0.4), dove nessun
tau riduce ||F||.

Il rimedio è smorzare **dentro** lo sweep: all'equazione i si chiede di ridursi a (1 - lambda) volte
il valore iniziale, invece che a zero,

```
y_{i+1} = y_i - ( f_i(y_i) - (1 - lambda) f_i(x) ) / (p_i^T a_i) * p_i
```

cioè si applica lo sweep ordinario al sistema F(y) - (1 - lambda) F(x) = 0. Per lambda piccolo lo spostamento è
lambda s_Newton + O(lambda^2) (ordine misurato 2.00 per i quattro metodi), quindi se lo Jacobiano in x non è
singolare un lambda abbastanza piccolo riduce sempre ||F||.

Ogni lambda nuovo però richiede gradienti nuovi. La variante predefinita (`Damping::FrozenRows`) prova
qualche punto sul segmento e, se fallisce, ripete lo sweep **una volta** con le righe ferme in x: è
l'ABS lineare applicato al sistema di Newton, la discesa è garantita e il resto della ricerca costa
solo valori di F. `Damping::Sweep` usa il lambda; è un po' meno robusta ma mantiene il conto ridotto
delle derivate (`ReducedFiniteDifference`).

Se nessuno dei due riduce ||F|| (Jacobiano quasi singolare) si fa un passo di Levenberg-Marquardt. Se anche
J^T F = 0 il solutore dichiara `LocalMinimum`: un minimo di ||F|| che non è una soluzione.

## 2. Ordine delle equazioni

Un'equazione lineare, una volta risolta, resta risolta per tutto lo sweep; una non lineare viene rovinata
dai passi successivi. Conviene quindi trattare prima le equazioni più lineari. La misura usata,

```
nu_i = |f_i(x+d) - 2 f_i(x) + f_i(x-d)| / |f_i(x+d) - f_i(x-d)|
```

costa 4 valutazioni di F in tutto (due vettori d), nessuna derivata, vale 0 per le equazioni lineari e non
dipende dalla scala. Si calcola una volta, nel punto iniziale. `permuted_system()` permette di usare un
ordine qualsiasi con tutti i solutori della libreria.

Esempio: Brown quasi lineare n = 10 con l'equazione prodotto messa per prima. I metodi puri falliscono; con
il riordino Huang converge in 4 iterazioni e il LU implicito in 7, come se fosse già ultima.

## 3. Risultati

**600 punti iniziali casuali** (20 problemi x 30 punti, ||F|| <= 1e-10, al massimo 200 iterazioni). "Mescolate" =
equazioni in ordine casuale.

| | Huang modificato | | LU implicito | | Newton |
|---|---|---|---|---|---|
| | date | mescolate | date | mescolate | |
| metodo puro | 366 | 269 | 337 | 245 | 341 |
| + dimezzamento (math/0106029) | 384 | 301 | 335 | 294 | 401 |
| sweep smorzato | 415 | 374 | 411 | 388 | 380 |
| sweep smorzato + LM | 438 | 407 | 434 | 424 | |
| righe ferme + LM | 484 | 426 | 474 | 443 | 454 |
| + riordino (predefinito) | 477 | 475 | 479 | 478 | |

MINPACK `hybrj` dagli stessi punti: 395. Per Newton "sweep smorzato" è il Newton smorzato classico.

- Il riordino **non migliora** l'ordine dato dai problemi di prova (477 contro 484, 479 contro 474), che è già
  buono. Serve quando l'ordine è arbitrario. Costa le 4 valutazioni di F e, nella mediana, circa il 20%
  di lavoro in più sui casi facili (101 contro 85 valutazioni equivalenti per il LU implicito).
- Le scelte predefinite sono state fatte su un altro campione (seme 1); la tabella usa il seme 2.

**Esperimento classico di MINPACK** (x0, 10 x0, 100 x0: 56 casi): Huang da 40 a 50, LU implicito da 35 a 48, Newton
da 31 a 44, MINPACK 40. Con le equazioni in ordine inverso: Huang da 28 a 50, LU implicito da 24 a 48.

**Dove si vince e dove si perde** (casi risolti su 30, seme 2):

| problema | Huang | LU implicito | Newton protetto | MINPACK |
|---|---|---|---|---|
| Brown n = 30 / 40 | 30 / 28 | 30 / 28 | 17 / 16 | 21 / 20 |
| Chebyquad n = 6 / 7 / 9 | 23 / 22 / 17 | 29 / 28 / 18 | 16 / 17 / 3 | 7 / 4 / 0 |
| Wood | 30 | 27 | 23 | 14 |
| Watson n = 6 / 9 | 13 / 1 | 9 / 2 | 30 / 28 | 27 / 17 |
| Trigonometrico n = 10 | 6 | 1 | 7 | 5 |
| Broyden tridiagonale n = 10 | 11 | 10 | 11 | 12 |

Su Watson gli ABS avanzano con passi molto piccoli. Abbiamo provato a confrontare ogni passo ABS poco
efficace con quello di Newton e a tenere il migliore: nessun guadagno, variante tolta. Il consiglio pratico è di
riprovare con `NonlinearMethod::Newton` quando un metodo ABS si ferma, e viceversa.

Il confronto con MINPACK riguarda solo la robustezza: `hybrj` calcola molti meno Jacobiani (li aggiorna con
Broyden) e nei casi facili costa meno.

## 4. Versioni alle differenze (N4-N6)

Al passo k servono solo le derivate di f_k lungo le righe di H_k non ancora annullate: m(m+1)/2 differenze
per sweep invece di m^2. Tre scelte: `ImplicitLU` (Brown), `Householder` (Brent, in N4), `Projection`
(z = w = a_k in N5). I test confrontano ogni metodo con una trascrizione letterale di N4 e N5.

Valutazioni di F per arrivare a 1e-10:

| problema | Newton alle differenze | LU, t = 0 | LU, t = 1 | LU, t = 3 |
|---|---|---|---|---|
| Broyden tridiagonale n = 50 | 261 | 138.5 | 86.5 | 62 |
| Broyden a banda n = 50 | 313 | 166 | 115 | 92.5 |
| Integrale discreto n = 50 | 157 | 83.5 | 58 | 62 |
| Brown quasi lineare n = 20 | si blocca | 101 | 68.5 | 63 |

- L'ordine misurato è 2.03, 3.07, 4.11 per t = 0, 1, 2 (teoria: t + 2). Con h costante grande scende a 1, come
  dice la teoria.
- Le regole della rassegna per il passo h (`||F||`, `||x_i - x_{i-1}||^2`) in doppia precisione non danno
  vantaggi rispetto al passo fisso sqrt(eps). Servono quando i valori di f sono poco precisi: con f in
  singola precisione, h = ||F|| richiede 4-5 iterazioni contro 9-11. Se si conosce la precisione di f basta
  dichiararla (`noise`).
- Sono metodi locali: sul sistema trigonometrico n = 10 solo il LU con t = 0 converge. Per i casi difficili c'è
  `solve_nonlinear_robust` con `Derivatives::ReducedFiniteDifference`.

## 5. Quasi-Newton con protezioni

`solve_quasi_newton_robust` applica le protezioni della sezione 1 ai metodi N7-N11 e a Broyden
(`nonlinear_multistep.hpp`). A ogni iterazione:

1. sweep con la matrice aggiornata, poi il passo con regola di Armijo;
2. se nessun passo è accettato e la matrice non è lo Jacobiano nel punto, si ricalcola lo Jacobiano e si riprova;
3. se non basta, sweep con F a punto fisso (Newton), poi Levenberg-Marquardt.

||F|| non aumenta mai. Con `poor_steps = 2` lo Jacobiano si ricalcola anche dopo due passi di seguito che non
dimezzano ||F||, come nell'idea di Powell usata da `hybrj`. La costruzione è nostra.

Casi risolti dagli stessi 600 punti della sezione 3, equazioni date / mescolate:

| | N8 | N10 | N9 | N11 | Broyden |
|---|---|---|---|---|---|
| senza protezioni | 96 / 99 | 90 / 88 | 122 / 114 | 114 / 105 | 198 / 200 |
| passo smorzato, nuovo Jacobiano | 426 / 442 | 443 / 447 | 507 / 461 | 510 / 452 | 449 / 449 |
| + passi poco efficaci | 438 / 439 | 444 / 450 | 509 / 460 | 511 / 458 | 447 / 446 |
| + riordino (predefinito) | 442 / 441 | 447 / 447 | 492 / 492 | 507 / 507 | |

- Le forme QR (N9, N11) sono più robuste di quelle con l'inversa (N8, N10), che fanno circa come Broyden.
- Il riordino costa qualche caso se l'ordine dato è buono (509 e 492 per N9) e ne recupera di più se è arbitrario (460 e 492).
- Lavoro nella mediana, sui casi risolti da tutte le varianti (quindi facili): 27 valutazioni equivalenti di F
  per N8, 33 per N9, 35 per N11, più 4 per il riordino; un solo Jacobiano. Le protezioni qui non costano quasi nulla.
- La regola dei passi poco efficaci non aumenta in modo netto i casi risolti; sul campione di taratura (seme 1)
  riduce il lavoro del 5-9%.
- Correzione: un punto in cui F non è definita (NaN) poteva essere dato come soluzione dai metodi senza
  protezioni. Ora è rifiutato. Per questo N8 in `NONLINEAR_MULTISTEP.md` passa da 16 a 15 casi su 28; gli altri
  risultati pubblicati non cambiano.

## Non fatto

- Confronto con il quaderno di Li, Deng, Wang (1996), se si trova.
- Versioni troncate (Deng-Chen 1990, Chen-Deng-Spedicato 2000): la rassegna le cita senza descriverle.
- `nonlinear_difference.hpp` non sfrutta gli zeri di H nel LU implicito: l'algebra costa circa m^3 invece di m^3/3.
