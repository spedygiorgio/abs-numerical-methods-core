# Minimi quadrati non lineari con la sottoclasse a scalatura ortogonale

Problema: minimizzare `F(x) = f(x)^T f(x)`, con `f: R^n -> R^m`, di solito `m >= n`.

Codice: `cpp/include/absla/nonlinear_least_squares.hpp`, derivate automatiche in `forward_ad.hpp`,
problemi test in `nonlinear_ls_problems.hpp`, test `cpp/tests/test_nonlinear_least_squares.cpp`
(54 controlli), benchmark `cpp/examples/benchmark_nonlinear_ls.cpp` (output in
`docs/results/benchmark_nonlinear_ls.txt`).

## In breve

- Il metodo ABS "predicted" costa per iterazione quanto Gauss-Newton: una valutazione di f e uno
  Jacobiano. Quando il residuo nel minimo è grande converge in meno iterazioni: nei problemi casuali
  con n = 10 il lavoro mediano scende da 298 a 188 e da 1193 a 650 valutazioni.
- Con residuo nullo o piccolo non c'è vantaggio. Sui 23 problemi classici di Moré, Garbow e
  Hillstrom il lavoro è in media il 6% in più di Levenberg-Marquardt.
- Senza smorzamento gli ABS più economici sono meno robusti di Gauss-Newton (14 e 13 problemi
  risolti contro 16). Con lo smorzamento tutti i metodi ne risolvono 23 su 23.

## Fonti, e cosa abbiamo ricavato noi

Il metodo è di Z. Huang (*A class of ABS methods for nonlinear least squares problems*, 1992) e di
Spedicato e Huang (*An orthogonally scaled ABS method for nonlinear least squares problems*, Optim.
Methods Softw. 1, 1992, 233-242), con esperimenti di S. Giudici (tesi, Bergamo 1993). **Non abbiamo
nessuno di questi testi.** Abbiamo solo il paragrafo che li riassume in Spedicato-Xia (NATO ASI 434,
1994, cap. 11, §6). Il paragrafo dice che:

1. la sottoclasse si applica a sistemi non lineari sovradeterminati e converge localmente a un
   minimo di `f^T f`;
2. la convergenza è Q-lineare se `F(x*) > 0`, Q-quadratica se `F(x*) = 0`;
3. Spedicato-Huang modifica l'implicit QR riducendone il costo;
4. secondo Giudici il metodo è velocissimo quando converge, e di solito batte Gauss-Newton puro.

Le formule qui sotto sono quindi **ricostruite dalla definizione della classe**. I punti 1 e 2 sono
verificati dai test. Sono derivazioni nostre, da confrontare con gli articoli del 1992 se li
troviamo: le varianti economiche, la condizione di convergenza locale e lo smorzamento.

## Il metodo

Gauss-Newton calcola f e lo Jacobiano J in `x_k` e risolve un problema lineare di minimi quadrati.
L'algoritmo implicit QR lo risolve in n passi, uno per direzione `p_i`, con `v_i = J p_i`. La
versione ABS non lineare non aspetta la fine degli n passi: dopo il passo i il punto `y_{i+1}` è già
migliore di `x_k`, e le derivate si calcolano lì.

    p_i = H_i^T e_i,   v_i = J(y_i) p_i,   alpha_i = v_i^T f(y_i) / v_i^T v_i,
    y_{i+1} = y_i - alpha_i p_i,   H_{i+1} = aggiornamento ABS con u_i = J(y_i)^T v_i

`p_i` ha elementi non nulli solo nelle prime i posizioni. Quindi la colonna i di J serve per la prima
volta al passo i, e basta calcolarla una volta, in `y_i`. Da qui le varianti:

| variante | dove si calcolano le derivate | derivate direzionali | valutazioni di f |
|---|---|---|---|
| `Frozen` | tutte in `x_k` (= Gauss-Newton) | n | 1 |
| `Predicted` (default) | colonna i in `y_i`; f prevista dal modello lineare | n | 1 |
| `Columns` | colonna i in `y_i`; f calcolata in `y_i` | n | n |
| `Refreshed` | come sopra, più `J(y_i) p_i` esatto | 2n - 1 | n |
| `Full` | tutto J in ogni `y_i` (la definizione alla lettera) | n² | n |

**Smorzamento.** Levenberg-Marquardt è Gauss-Newton sul vettore esteso
`(f(y); sqrt(lambda) D (y - x_k))`. Lo stesso vettore esteso si può dare allo sweep ABS: i punti
stazionari non cambiano, e con lambda grande lo sweep diventa un breve passo di discesa. `Frozen` con
smorzamento è quindi Levenberg-Marquardt, e il confronto usa lo stesso codice per tutti.

## Perché con residuo grande va meglio

Siano `S = somma f_i Hess f_i` nel minimo, `P^T J^T J P = D` diagonale, `T = P^T S P = L + E + L^T`.
Al primo ordine, per l'errore `e = P c`:

    Gauss-Newton:       D c_nuovo = -T c                    (iterazione di tipo Jacobi)
    Full, Refreshed:    (D + L) c_nuovo = -(E + L^T) c      (iterazione di tipo Gauss-Seidel)

In un minimo proprio (`J^T J + S` definita positiva), per il teorema di Householder-John lo sweep ABS
converge localmente se

    p_i^T S p_i < ||J p_i||²     per ogni i.

Gauss-Newton richiede che tutta la matrice `D - T` sia definita positiva, condizione più forte.
Quindi **dove Gauss-Newton converge localmente, convergono anche `Full` e `Refreshed`**, ma non il
contrario. Esempio nei test: J = I, S con tutti gli elementi 0.6. Gauss-Newton si allontana dal minimo
(fattore 1.2 per iterazione), l'ABS ci arriva (fattore 0.6).

Per `Columns` e `Predicted` la matrice è un po' diversa e il teorema non vale in generale. La funzione
`local_iteration_matrix` le calcola tutte, e i test confermano che coincidono con la derivata misurata
di uno sweep (differenze intorno a 1e-10).

## Risultati

"Lavoro" = valutazioni di f + derivate direzionali.

**Minimi casuali, convergenza locale** (500 casi per riga; "dimensione" = ||S|| / ||J^T J||):

| n | dimensione di S | attratti: Gauss-Newton | attratti: Predicted, Columns | attratti: Refreshed |
|---|---|---|---|---|
| 5 | 0.1 | 95% | 97% | 99% |
| 5 | 0.3 | 47% | 81% | 91% |
| 10 | 0.1 | 96% | 99% | 100% |
| 10 | 0.3 | 11% | 89% | 98% |

**Gli stessi problemi risolti fino in fondo, con smorzamento** (mediane, iterazioni e lavoro):

| n | dimensione di S | Levenberg-Marquardt | ABS predicted | predicted costa meno |
|---|---|---|---|---|
| 5 | 0 | 4 (25) | 4 (25) | mai (pari) |
| 5 | 0.3 | 52 (289) | 36 (217) | 83% dei casi |
| 10 | 0.1 | 28 (298) | 17 (188) | 94% |
| 10 | 0.3 | 127 (1193) | 59 (650) | 96% |

Questi problemi sono costruiti apposta per la teoria e partono vicino al minimo: mostrano l'effetto,
non quanto spesso si incontra in pratica.

**Moré-Garbow-Hillstrom, 23 problemi** (media geometrica del rapporto con Levenberg-Marquardt):

| metodo smorzato | risolti da x0 | risolti da x0, 10 x0, 100 x0 | iterazioni | lavoro |
|---|---|---|---|---|
| Levenberg-Marquardt | 23/23 | 46/63 | 1 | 1 |
| ABS predicted | 23/23 | 47/63 | 0.86 | 1.06 |
| ABS columns | 23/23 | 47/63 | 0.93 | 1.76 |
| ABS refreshed | 23/23 | 47/63 | 0.91 | 2.32 |

Iterazioni e lavoro si riferiscono a x0. Il predicted fa meno iterazioni ma non meno lavoro, perché
dopo un passo rifiutato Levenberg-Marquardt riusa lo Jacobiano, mentre l'ABS deve ricalcolarne le
colonne. Il guadagno
maggiore è su Brown-Dennis, che ha residuo grande: 274 iterazioni contro 125 (lavoro 991 contro 626).

**Metodi puri, senza smorzamento, da x0**: Gauss-Newton 16/23, predicted 14, columns 13, refreshed 16,
full 17. Sui problemi risolti da tutti i primi quattro gli ABS non fanno meno iterazioni in media.
L'affermazione di Giudici che di solito l'ABS batte Gauss-Newton puro **non è confermata** su questi
problemi. Non sappiamo quali problemi e quale variante avesse usato.

**Tempo**: su un fit di 20 picchi gaussiani (60 parametri, 1000 dati) 1.9 s contro 2.0 di
Levenberg-Marquardt; con 10 picchi 0.25 contro 0.14. Non c'è un vincitore stabile.

## Uso

    auto P = absla::make_least_squares_problem(m, n, [=](const auto* x, auto* r) {
        for (int i = 0; i < m; ++i) r[i] = x[0] * exp(-x[1] * t[i]) - y[i];
    });
    auto ris = absla::solve_nonlinear_least_squares(P, x0);   // ris.x, ris.F, ris.converged

Le derivate sono automatiche. In alternativa si forniscono `f` e `jvp` a mano. Senza `jvp` si usano
differenze finite, e allora `Predicted` si comporta come `Columns`: costa circa il doppio di
Levenberg-Marquardt per iterazione, e conviene `LsSweep::Frozen`.

## Imparare il termine trascurato S

Con residuo grande la lentezza viene da S, che nessuna delle varianti considera. Con `opt.second_order = true` una matrice
simmetrica B che approssima S viene imparata dalle colonne di J in due sweep successivi, come nei metodi quasi-Newton
strutturati (Dennis-Gay-Welsch 1981). Vale per `Predicted` e per `Frozen` (cioè Levenberg-Marquardt).

Nell'ABS ogni colonna ha il suo punto, quindi c'è una condizione per ogni riga di B (costruzione nostra):

    e_k^T B d_k = (a_k(punto nuovo) - a_k(punto vecchio))^T f

I vettori `p_i` diventano coniugati rispetto a `V^T V + B`. Se B = S, il termine lineare dell'errore sparisce: i test lo
verificano. B si usa solo finché prevede la variazione di F meglio del modello senza B.

| problemi | Levenberg-Marquardt | con S | ABS predicted | con S |
|---|---|---|---|---|
| casuali, n = 5, S 0.1 (lavoro mediano) | 115 | 55 | 85 | 55 |
| casuali, n = 5, S 0.3 | 302 | 80 | 223 | 85 |
| casuali, n = 10, S 0.1 | 287 | 122 | 188 | 122 |
| casuali, n = 10, S 0.3 | 1331 | 249 | 760 | 243 |
| Moré-Garbow-Hillstrom, 44 partenze: iterazioni | 1 | 0.89 | 0.88 | 0.83 |
| gli stessi: lavoro | 1 | 0.86 | 1.10 | 1.06 |

Senza residuo (S = 0) non cambia nulla. Su singoli problemi può andare peggio: Freudenstein-Roth passa da 17 a 30
iterazioni, Osborne 1 da 26 a 38. Per questo l'opzione è spenta se non la si chiede.

Con S imparato, **il vantaggio dell'ABS su Levenberg-Marquardt con residuo grande scompare**: i due metodi costano lo
stesso. L'ABS predicted attenua l'effetto di S senza conoscerlo; chi lo impara non ha più bisogno di quell'aiuto.

## L'ordine delle variabili

La colonna 1 usa il punto vecchio e la n quello più nuovo, quindi l'ordine cambia la velocità locale. Mediane del fattore di
errore per sweep (60 minimi casuali, S 0.1; "scale diverse": colonne di J di grandezza molto diversa):

| n, colonne di J, variante | dato | J piccole prima | J grandi prima | a caso | migliore | peggiore |
|---|---|---|---|---|---|---|
| 5, simili, predicted | 0.30 | 0.31 | 0.30 | 0.29 | 0.22 | 0.37 |
| 5, scale diverse, predicted | 0.69 | 0.72 | 0.64 | 0.70 | 0.57 | 0.87 |
| 10, scale diverse, predicted | 0.99 | 1.28 | 1.00 | 1.03 | 0.71 | 1.98 |
| 10, scale diverse, refreshed | 0.90 | 0.78 | 0.92 | 0.89 | 0.67 | 1.33 |

Tra l'ordine migliore e il peggiore c'è un fattore da 1.4 a 3, ma nessuna regola semplice trova quello buono: ordinare per
grandezza delle colonne di J aiuta poco, e in versi opposti per `Predicted` e `Refreshed`. Sui problemi di Moré-Garbow-Hillstrom
"J grandi prima" fa il 10% di lavoro in più. Non c'è quindi un'opzione: chi conosce un ordine migliore può permutare
le variabili. Le tabelle vengono dalle parti 6 e 7 di `benchmark_nonlinear_ls`.

## Limiti e cose aperte

- Se J perde rango la direzione dipendente viene saltata: la soluzione non è di norma minima.
- Possibili sviluppi: versione sparsa, vincoli.
- `second_order` conserva una matrice n x n e le colonne di due sweep: memoria circa doppia.
- Da recuperare: Spedicato-Huang 1992 e Huang 1992, per confrontare le formule.
