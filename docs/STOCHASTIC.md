# Sistemi lineari con termine noto casuale (Han, Xia, Del Popolo)

Fonti:

- **HXD01**, H.-S. Han, Z.-Q. Xia, A. Del Popolo, *An ABS algorithm for a class of systems of stochastic linear
  equations*, [arXiv:math/0105168](https://arxiv.org/abs/math/0105168), 2001.
- **HDX09**, gli stessi autori, versione rivista, [arXiv:0901.4036](https://arxiv.org/abs/0901.4036), 2009.

| file | contenuto |
|---|---|
| `cpp/include/absla/stochastic.hpp` | `solve_stochastic` |
| `cpp/tests/test_stochastic.cpp` | controlli (in ctest) |
| `cpp/examples/stochastic_systems.cpp` | esperimenti; output in `docs/results/stochastic_systems.txt` |

## In breve

- Il metodo risolve `A xi = eta`, con A fissa ed `eta` vettore normale, e dà la **legge** della soluzione: media e covarianza.
- L'idea degli articoli è corretta: con A fissa, le direzioni ABS non sono casuali e tutto resta normale.
- Rispetto agli articoli accettiamo qualsiasi covarianza (loro solo l'identità) e un punto iniziale casuale.
- La scelta del metodo ABS cambia l'incertezza della soluzione. **Huang dà la varianza totale minima.**
- Negli articoli ci sono alcuni errori, elencati nella sezione 3. Il più importante: la covarianza dell'esempio è sbagliata.

## 1. Che cosa dicono gli articoli

Si esegue la ricetta ABS mettendo vettori casuali al posto di x e di b:

```
tau_i = a_i^T xi_i - eta_i,    alpha_i = tau_i / (a_i^T p_i),    xi_{i+1} = xi_i - alpha_i p_i
```

`H_i` e `p_i` dipendono solo da A. Quindi `tau_i`, `alpha_i` e `xi_i` sono funzioni lineari di `eta`, e sono normali se lo
è `eta`. Dopo i passi, le prime i equazioni sono soddisfatte. La covarianza è scritta come

```
Cov xi_{i+1} = sum_{j,k <= i} cov(alpha_j, alpha_k) p_j p_k^T
```

Gli articoli non dicono come calcolare le `cov(alpha_j, alpha_k)`.

## 2. Che cosa abbiamo ricavato noi

Questi punti **non** sono negli articoli.

1. **Un calcolo esplicito.** Portiamo avanti le funzioni lineari stesse, `xi_i = M_i xi_1 + G_i eta`, un aggiornamento
   di rango uno per passo. Alla fine `xi = xi_1 - G (A xi_1 - eta)`, con G inversa generalizzata di A, e
   `Cov xi = M Cov(xi_1) M^T + G Cov(eta) G^T`, con `M = I - G A`.
2. **Huang è la scelta migliore.** Quando le soluzioni sono infinite (rango di A minore di n), il metodo ABS ne sceglie
   una. A parità di `xi_1` costante, Huang ha la varianza totale minima, `trace(Cov xi)`, qualunque sia la covarianza di `eta`.
   La dimostrazione è nel commento di `stochastic.hpp`. Huang pesato minimizza la varianza pesata.
3. **Equazioni ridondanti.** Con covarianza identità, il caso degli articoli, un sistema con righe dipendenti non ha
   **mai** soluzione: la violazione dell'equazione ridondante ha varianza almeno 1. Può averla solo se la covarianza di `eta` è singolare.
4. **Leggi condizionate.** Se `xi_1` ha legge `N(mu, C)` e si usa Huang pesato con `H_1 = C`, il risultato è la legge di
   `xi_1` condizionata ad `A x = b`, e l'Abaffiana finale è la covarianza condizionata. È la regola di Matheron,
   nota in geostatistica ([Wilson et al. 2020](https://arxiv.org/abs/2011.04026)). Aggiungendo gli errori di misura come incognite
   si ottiene la stima bayesiana (filtro di Kalman). Il risultato è classico; qui si vede che è un metodo ABS.
5. **I parametri non devono guardare x, r o b.** Con i gradienti coniugati la direzione dipende dal residuo, che è casuale:
   la soluzione non sarebbe più normale. Il codice rifiuta questi metodi.
6. **Le domande aperte di HXD01.** La formula per `xi` vale per ogni singolo esito, quindi media e
   covarianza sono giuste per qualsiasi legge di `eta` con varianza finita (domande 1 e 3). Con A casuale (domanda 2)
   il problema è diverso, e la media della soluzione può non esistere. Non è trattato.

## 3. Errori trovati negli articoli

Verificati rifacendo i conti con frazioni esatte.

| dove | che cosa | corretto |
|---|---|---|
| HXD01, sez. 5 | si dichiara `w_i = a_i` (Huang), ma `H_2` e `H_3` stampate corrispondono a `w_i = e_i` | `w_i = e_i` |
| HXD01, sez. 5 | terza componente della media di `xi_2`: 16/15 | 14/15 |
| HXD01, sez. 5 | `E tau_2` = 1/3, `E alpha_2` = 1/63 | -29/3, -29/63 |
| HXD01, sez. 5 | covarianza finale: varianze 0.525, 1.75, 0.538, 0.003, 1.998, 0.472 | 0.864, 1.606, 0.577, 0.003, 2.111, 0.473 |
| HXD01, sez. 6 | intervalli `E alpha ± k D alpha`, dove D è la varianza | serve la deviazione standard (corretto in HDX09) |
| entrambi, sez. finale | `E alpha_i = (a_i^T xi_1 - v_i) / (a_i^T p_i)` per i >= 2 | manca il termine `-a_i^T sum_j E(alpha_j) p_j`, presente nella Prop. 4.5 |
| entrambi, teorema su `xi_{i+1}` | `- 2 cov(xi_i, alpha_i p_i)`: la matrice non è simmetrica | `- cov(xi_i, alpha_i p_i) - cov(alpha_i p_i, xi_i)` |
| HDX09, Prop. 4.4 | `cov(alpha_j p_j, alpha_k p_k) = rho p_j^T p_j p_k^T p_k D(alpha_j) D(alpha_k)` | `rho sqrt(D alpha_j D alpha_k) p_j p_k^T` |
| entrambi, passo F1 | `H_i a_i^T w_i H_i` | `H_i a_i w_i^T H_i` |

Nell'esempio di HXD01 la soluzione `xi_4` in funzione di `eta` e la sua media sono **giuste** e coincidono con le nostre. La
covarianza stampata non soddisfa `A Sigma A^T = I`: dà 34, 1.5 e 51 sulla diagonale invece di 1. HDX09 ha tolto l'esempio.

## 4. Risultati

**Esempio dell'articolo**, 3 equazioni e 6 incognite. Varianza totale 5.63 con i parametri usati dagli autori, 0.99 con Huang.

**Varianza totale divisa per quella di Huang**, matrici normali casuali, n = 60, mediana (massimo) di 101 sistemi:

| equazioni | implicit LX | LU senza pivot | z = w casuali |
|---|---|---|---|
| 10 | 8.7 (15) | 160 (1e6) | 190 (4e5) |
| 30 | 6.4 (15) | 110 (2e5) | 140 (3e5) |
| 50 | 3.2 (8.1) | 37 (1e5) | 47 (2e6) |
| 59 | 1.3 (6.3) | 3.8 (1e4) | 2.9 (2e4) |

La scelta del metodo conta di più quando le equazioni sono poche. Con A quadrata e non singolare la soluzione è unica e tutti
i metodi danno la stessa legge.

**Intervalli per la lunghezza del passo**, 100000 esiti: con la deviazione standard le frequenze sono quelle attese
(0.68, 0.95, 0.997). Con la formula del 2001 l'intervallo "al 99.7%" contiene fra il 14% e il 96% degli esiti.

## 5. A che cosa serve

- A chi ha un sistema sottodeterminato con dati incerti e vuole sapere quanto è incerta la soluzione scelta.
- Per un sistema quadrato non singolare basta `A^{-1} S A^{-T}`, che ogni libreria calcola: qui non c'è vantaggio.
- L'implementazione è densa e pensata per la chiarezza, non per la velocità.
- In C (`absp_dstochastic`) e in Python (`abspack.stochastic`) ci sono i due casi utili: varianza minima (Huang) e
  condizionamento di una legge normale su `A x = b`. La scelta libera del metodo ABS resta solo in C++.
