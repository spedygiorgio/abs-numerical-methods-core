# Raffinamento iterativo e altre idee dai codici originali di Bergamo

Header: `iterative_refinement.hpp`, `implicit_qr.hpp`, `least_squares.hpp`, `krylov.hpp`, `kkt.hpp`. Interfaccia C:
`absp_dlstsq_refined`. Misure: `examples/benchmark_refinement.cpp`, uscita in `docs/results/benchmark_refinement.txt`.

Le idee vengono dai quaderni DMSIA 89/14, 24/2000, 25/2000, 3/2002 e 10/2004 (chiavi BOD89, BOD00a, BOD00b, BOD02 e SB04 in
`papers/LITERATURE.md`). Il codice è scritto da capo, a partire dalle formule: nessun listato originale è copiato qui.

## 1. Raffinamento iterativo

L'errore di qualunque metodo diretto in doppia precisione, ABS o LAPACK, cresce come `cond(A) * 1e-16`. Il raffinamento
risolve il sistema, calcola il residuo `r = b - A x` con più cifre, risolve `A d = r` con gli stessi fattori e corregge `x`.
Abspack1 (SB04) fattorizza in singola precisione e calcola in doppia il solo residuo. La libreria generalizza:

- i fattori sono in `float`; se non bastano (circa da cond 1e7 in su) il calcolo riparte con i fattori in `double`;
- il residuo è calcolato con il doppio delle cifre della doppia precisione (`detail::TwofoldSum`, somme e prodotti senza
  errore con `std::fma`);
- le iterazioni si fermano quando la correzione è trascurabile, quando smette di diminuire o dopo `max_iter` passi.

```cpp
absla::RefinedResult r = absla::solve_refined(A, b);          // sistemi, anche con equazioni ridondanti
absla::RefinedResult s = absla::least_squares_refined(A, b);  // m >= n minimi quadrati, m < n norma minima
// r.x, r.converged, r.iterations, r.factors, r.corrections[0] = stima dell'errore senza raffinamento
```

Errore relativo mediano su 11 matrici casuali (sistemi 60 x 60, minimi quadrati 120 x 60 con residuo grande):

| cond(A) | ABS LX | `dgesv` | `dsgesv` | ABS raffinato | minimi quadrati ABS | `dgels` | ABS raffinato |
|---|---|---|---|---|---|---|---|
| 1e2 | 5e-15 | 4e-15 | 3e-15 | < 1e-16 | 4e-15 | 5e-15 | < 1e-16 |
| 1e6 | 2e-11 | 9e-12 | 1e-11 | < 1e-16 | 8e-12 | 2e-11 | < 1e-16 |
| 1e10 | 2e-7 | 6e-8 | 6e-8 | < 1e-16 | 9e-8 | 2e-7 | < 1e-16 |
| 1e14 | 9e-4 | 4e-4 | 4e-4 | < 1e-16 | 1e-3 | 1e-3 | < 1e-16 |

La soluzione di riferimento della tabella è quella raffinata con i fattori in `double`: per questo da 1e8 in su l'errore del
metodo raffinato è zero per costruzione. La verifica indipendente è in `test_iterative_refinement`: matrici di Hilbert intere
con soluzione scelta prima, fino a cond 1.6e13, dove l'errore passa da 0.4 (LX), 2e-5 (minimi quadrati) e 3e-5 (norma minima)
a zero.

Che cosa significa e che cosa no:

- La soluzione è esatta **per i numeri scritti in `A` e `b`**. Se i dati sono misure con 6 cifre, le cifre in più di `x` non
  dicono nulla sul fenomeno misurato. Il raffinamento serve con dati esatti (interi, modelli) e per avere una stima affidabile
  dell'errore.
- `dsgesv` di LAPACK usa la stessa idea dell'originale, ma calcola il residuo in doppia precisione. Perciò arriva alla
  precisione di `dgesv` e non oltre.
- Con rango incompleto il raffinamento dei minimi quadrati non si applica: la soluzione dipende in modo discontinuo dai dati.
  Si ottiene quella di `least_squares_min_norm` con `converged = false`.
- Per i minimi quadrati si raffinano insieme `x` e il residuo (sistema aumentato di Björck). Raffinare solo `x` converge a un
  punto sbagliato quando il residuo è grande.

**Tempo.** Con n = 400 e senza BLAS il raffinamento dell'LX costa circa quanto la soluzione semplice, perché i fattori in
`float` sono più rapidi. `absp_dlstsq_refined` (fattori in `double`, BLAS) costa il 25-40% più di `absp_dlstsq`.

### GMRES tra `float` e `double`

Quando i fattori in `float` non bastano, `solve_refined` prova a usarli come precondizionatore di GMRES per il sistema della
correzione (Carson e Higham 2017, 2018) prima di fattorizzare di nuovo in `double`. La loro teoria riguarda LU: per l'implicit
LX abbiamo solo misure. Tempi in ms con n = 800, un thread, senza BLAS (tra parentesi le iterazioni di GMRES, `-` = non
converge):

| valori singolari | cond(A) | solo `float` | GMRES senza limite | predefinito | senza GMRES | solo `double` |
|---|---|---|---|---|---|---|
| uno piccolo, gli altri 1 | 1e8 | - | 113 (10) | 113 | 218 | 130 |
| | 1e12 | - | 121 (16) | 107 | 185 | 119 |
| progressione aritmetica | 1e8 | - | 120 (9) | 119 | 224 | 136 |
| | 1e12 | - | 104 (19) | 104 | 181 | 119 |
| progressione geometrica | 1e8 | - | 665 (621) | 186 | 170 | 100 |
| | 1e12 | - | 5866 (3764) | 195 | 180 | 113 |

- **Fin dove converge.** `float` da solo si ferma tra 1e6 e 1e8. Con GMRES, in un prototipo senza controlli, si arriva a 1e14 con
  tutti e tre gli spettri. La libreria si ferma a una stima di circa 1e12, perché più in là non si distingue con sicurezza
  una matrice singolare; poi usa `double`.
- **Quanto costa.** Servono circa tante iterazioni quanti sono i valori singolari sotto la precisione di `float`. Se sono
  pochi, il tempo quasi si dimezza. Se sono molti, GMRES è fino a 50 volte più lento di nuovi fattori.
- **Scelta predefinita.** GMRES è attivo da n = 200, con al massimo n/40 iterazioni (almeno 16), poi `double`. Quando il
  tentativo fallisce il tempo cresce di circa il 10%. Si regola con `RefinedOptions::gmres_iterations` (0 = mai).
- Con questo codice senza BLAS partire subito da `double` costa più o meno come il caso migliore con GMRES. Il vantaggio di
  `float` può crescere dove la singola precisione è molto più rapida, come su una GPU: qui non è stato misurato.

### Matrici singolari prese per regolari

Gli arrotondamenti possono far sembrare indipendente un'equazione che non lo è. Se il sistema è compatibile il raffinamento
converge lo stesso, e il rango era sbagliato con `converged = true`: 189 casi su 4000 matrici intere di rango n-1
(n tra 25 e 59). Ora, quando i fattori non mostrano con chiarezza che le equazioni sono indipendenti, gli stessi
fattori raffinano un sistema con termine noto casuale, che con equazioni dipendenti non può convergere. Dopo la
correzione: 0 errori sulle stesse 4000 matrici e nessuna matrice regolare rifiutata in più, fino a cond 1e15. Le matrici con cond(A) oltre
circa 1e4 costano qualche passo in più. `least_squares_refined` non aveva il difetto (0 casi su 30000).

## 2. Implicit QR nella forma del 1989

Il codice BOD89 calcola gli stessi vettori con un'altra aritmetica: `v_k` viene dalla colonna `a_k` con Gram-Schmidt modificato,
non dal prodotto `A p_k`. Si attiva con `ImplicitQrOptions::gram_schmidt`. Problemi 60 x 20 con `b` nell'immagine di `A`:

| cond(A) | `v = A p` | Gram-Schmidt | `dgels` |
|---|---|---|---|
| 1e4 | 2.4e-13 | 1.3e-13 | 9.1e-14 |
| 1e8 | 2.5e-9 | 5.0e-10 | 7.3e-10 |
| 1e12 | 5.8e-5 | 6.8e-6 | 4.9e-6 |
| 1e14 | 4.5e-3 | 7.9e-4 | 7.1e-4 |

Il guadagno c'è quando il residuo è piccolo. Con un residuo di 1e-6 le due forme sono equivalenti, quindi il valore
predefinito resta quello di prima.

## 3. Rango incompleto e norma minima

`least_squares_min_norm` usava l'Algoritmo 1 di Spedicato-Bodon 1993 (sistema esteso), che perde precisione come
`cond(A)^2`. Ora usa l'Algoritmo 5 (Gram-Schmidt) con righe e colonne scalate. La vecchia forma resta con il nome
`least_squares_extended_system`, per confronto. Ci sono altre due strade: `ImplicitQrOptions::min_norm` e
`implicit_lx_least_squares`, che lavora sui fattori dell'implicit LX. Matrici 100 x 40 di rango 30:

| cond | Algoritmo 1 | `least_squares_min_norm` | implicit QR | implicit LX | `dgelsd` |
|---|---|---|---|---|---|
| 1e2 | 3e-13 | 3e-15 | 3e-15 | 3e-14 | 4e-15 |
| 1e6 | 2e-5 | 1e-11 | 1e-11 | 2e-10 | 1e-11 |
| 1e10 | nessuna cifra | 8e-8 | 1e-7 | 7e-7 | 8e-8 |

L'implicit LX perde circa una cifra rispetto agli altri. Senza lo scambio di righe ne perdeva due, perché le righe dipendenti
avevano moltiplicatori grandi: ora sono limitati da 2.

## 4. Riortogonalizzazione limitata

SB04 riortogonalizza residui e direzioni del gradiente coniugato e di Craig rispetto a un numero limitato di vettori, i primi
calcolati. In `krylov.hpp`: `IterativeOptions::reorth_vectors` (quanti vettori), `reorth_first` (i primi invece degli ultimi),
`reorthogonalize_directions`. Passi per n = 200 e tolleranza 1e-10:

| Vettori conservati | CG, cond 1e6: ultimi | primi | Craig, cond 1e3: ultimi | primi |
|---|---|---|---|---|
| nessuno | 2435 | | 3021 | |
| 20 | 2241 | 1657 | 2677 | 2068 |
| 100 | 792 | 260 | 1009 | 311 |
| 150 | 296 | 174 | 417 | 189 |
| tutti | 173 | | 184 | |

Conservare i primi vettori, come faceva Abspack1, è nettamente meglio che conservare gli ultimi. Se la memoria basta, la
riortogonalizzazione completa resta la scelta migliore. Sono due sole matrici, una per metodo, con autovalori in progressione
geometrica: l'effetto può essere diverso con altri spettri.

## 5. Sistemi KKT

Due varianti nuove: `solve_kkt_one_sided` (implicit LX sui vincoli, poi riduzione non simmetrica) e `solve_kkt_huang` (Huang
modificato sull'intero sistema). Errore mediano con 100 incognite:

| Vincoli, cond(G) | completo | spazio nullo | non simmetrico | Huang modificato |
|---|---|---|---|---|
| 20, 1e2 | 5e-15 | 1e-14 | 5e-15 | 3e-14 |
| 20, 1e8 | 3e-10 | 6e-10 | 3e-10 | 8e-5 |
| 80, 1e2 | 4e-15 | 3e-15 | 3e-15 | 2e-15 |
| 80, 1e8 | 3e-14 | 4e-14 | 2e-14 | 4e-13 |

Il metodo con riduzione non simmetrica è preciso quanto gli altri. Quello di Huang è 4-10 volte più lento e perde molte cifre
quando `G` è mal condizionata: serve solo quando il minimo non è unico e si vuole quello di norma minima.

## 6. Che cosa resta fuori

- Le tabelle 6 e 7 di SB04 usano matrici Harwell-Boeing, che da qui non si possono scaricare. Le prove del punto 4 usano matrici
  costruite.
- Il confronto automatico con i codici originali richiede il permesso degli autori e dell'Università.
