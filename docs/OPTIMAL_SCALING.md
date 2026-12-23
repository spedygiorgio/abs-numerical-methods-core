# Scalatura ottimale (Spedicato e Yang, 1990)

Fonte: **SY90**, E. Spedicato, Z. Yang, *Optimally conditioned scaled ABS algorithms for linear systems*,
J. Optim. Theory Appl. 67 (1990) 141-150.

Formule confrontate con le pagine dell'articolo il 23 dicembre 2026.

| file | contenuto |
|---|---|
| `cpp/include/absla/optimal_scaling.hpp` | `solve_optimally_conditioned` e le misure (`update_matrix`, `condition_number`, `projector_norm`, `bordered_condition_bound`) |
| `cpp/tests/test_optimal_scaling.cpp` | controlli (in ctest) |
| `cpp/examples/benchmark_optimal_scaling.cpp` | esperimenti; output in `docs/results/benchmark_optimal_scaling.txt` |

## In breve

- La scelta dell'articolo funziona come promesso: la matrice di aggiornamento diventa l'identità.
- Non definisce metodi nuovi. Ogni metodo ABS con `H_1 = I` si può scrivere in questa forma, con le stesse iterate.
- Per i metodi in uso (Huang con riproiezione, implicit LX, implicit QR) l'accuratezza non migliora.
- Migliora di molto con parametri arbitrari, che però restano meno accurati di Huang.

## 1. Che cosa dice l'articolo

L'Abaffiana dipende dai parametri attraverso la matrice di aggiornamento `B_i = W_i^T A^T V_i`:
`H_{i+1} = I - A^T V_i B_i^{-1} W_i^T`. A ogni passo `C_i = B_i^T B_i` acquista una riga e una colonna. Per una
matrice orlata, con `f^2 = d^T C^{-1} d / mu < 1`, vale la limitazione

```
cond [C d; d^T mu]  <=  max(lmax(C), mu) / min(lmin(C), mu) * (1 + f) / (1 - f)
```

L'ultimo fattore è minimo quando `d = 0`. Con `m = n` e A non singolare questo si ottiene scegliendo

```
v_i = A^{-T} H_i s        (s arbitrario),        w_i = H_i^T t,   w_i^T H_i s = 1
```

Usata a ogni passo, la scelta dà `B_i = I` (Teorema 3.6). La classe contiene gli algoritmi ottimamente stabili di
Broyden (Teorema 3.5). Con `s = a_i`, `z_i = H_i a_i` e `w_i = z_i / z_i^T z_i` si ottiene Huang modificato.
L'articolo non riporta esperimenti numerici.

**Ipotesi implicita.** Il passo 1 ammette `H_1` qualsiasi, ma la (9), la (10) e la proprietà `H_i^2 = H_i`, su cui
poggiano le dimostrazioni, richiedono `H_1 = I`. Il nostro codice lo impone.

**Una precisazione.** Dopo la (54) l'articolo dice che ogni `w_i` con `w_i^T H_i s = 1` va bene. È vero per `H_{i+1}`,
che non cambia se si sostituisce `w_i` con `H_i^T w_i`. Ma `B_i = I` vale solo con il vettore proiettato, la (50):
altrimenti `B_i` è triangolare. Il nostro codice proietta sempre.

**Refusi** (non toccano i risultati):

| dove | stampato | corretto |
|---|---|---|
| (12) | `z_i = A u_i` | `z_i = A^T u_i` (con `u_i = e_i` deve dare `a_i`, cioè Huang) |
| (48) | `H_i v_j` | `H_i A^T v_j` |
| dopo la (36) | `u^T u + mu_1 = mu` | `u^T u + mu_1^2 = mu` |
| prima della (55) | condizione (5) su `z_i` | condizione (7) |

## 2. Che cosa abbiamo ricavato noi

Questi punti **non** sono nell'articolo.

1. **L'inversa non serve.** Partendo da un vettore di scala qualsiasi `v`, cioè con `s = A^T v`,
   `A^{-T} H_i A^T v = v - sum_{j<i} (w_j^T A^T v) v_j`: un passo di Gram-Schmidt su `v`. Vale anche per sistemi
   rettangolari e con equazioni ridondanti. Costa un vettore di lunghezza `m` in più per passo.
2. **È un modo di scrivere un metodo, non un metodo.** Il nuovo `v_i` differisce dal vecchio per una combinazione
   dei precedenti, quindi le iterate e le Abaffiane non cambiano. In termini di matrici, se `B = L U`, si
   sostituisce `V` con `V U^{-1}` e `W` con `W L^{-T}`. In aritmetica esatta x è la stessa; possono cambiare solo
   gli errori di arrotondamento. Verificato su otto metodi.
3. **È vicina alla riproiezione**, per ogni metodo e non solo per Huang (caso già notato nell'articolo). Il nuovo `A^T v_i` è `H_i A^T v_i`, quindi il passo calcola `H_i (H_i A^T v_i)`,
   il doppio prodotto di Huang modificato.
4. **`cond(B) = 1` non garantisce la stabilità.** `H_i` è un proiettore obliquo, e il condizionamento di `B` non vede
   l'angolo fra `w_i` e `s_i = H_i A^T v_i`. La norma di `H_i` è 1 solo con la scelta di norma minima dell'articolo,
   `w_i = s_i / (s_i^T s_i)`.
5. **Dove nasce il guadagno.** L'arrotondamento lascia piccole violazioni nelle equazioni già trattate. Il passo
   ordinario le scarica tutte sull'equazione `i`, lungo una direzione sbagliata; il nuovo `v_i` le sottrae. Se si
   tiene tutto il resto e si rimette il vecchio passo, il guadagno sparisce (colonna "vecchio passo").

## 3. Risultati

Errore relativo su x, n = 100, mediana di 11 sistemi con condizionamento assegnato.

**cond(A) = 1e10** (LU con pivot parziale: 7.4e-08)

| metodo | cond(B) ordinario | ordinario | riproiezione | vecchio passo | scalatura ottimale |
|---|---|---|---|---|---|
| Huang | 1.9e+18 | 6.9e-01 | 1.1e-07 | 1.2e-07 | 2.9e-07 |
| implicit LX | 1.0e+10 | 1.7e-07 | 1.7e-07 | 2.0e-07 | 4.1e-07 |
| implicit LU senza pivot | 1.0e+10 | 5.6e-06 | 5.6e-06 | 6.4e-04 | 9.8e-06 |
| implicit QR | 2.2e+18 | 1.4e-07 | 1.4e-07 | 1.1e-07 | 1.3e-07 |
| z = w casuali | 1.7e+12 | 2.0e-04 | 1.3e-03 | 1.9e-04 | 5.7e-06 |
| Huang obliquo, cos = 0.9 | 1.3e+10 | 2.4e+15 | 7.3e+12 | 6.5e+12 | 3.9e+05 |

- **Huang ordinario** guadagna sei cifre, ma le stesse le dà già la riproiezione, che è 2-3 volte più accurata.
- **Implicit LX e implicit QR** sono già accurati. L'implicit QR ha `cond(B)` pari a 1e18 ed è il più accurato nella forma ordinaria:
  `cond(B)` non predice l'errore.
- **Parametri casuali**: 35 volte meglio della forma ordinaria, 230 volte meglio della riproiezione. Restano 50
  volte peggio di Huang con riproiezione.
- **Aggiornamenti obliqui**: sette ordini di grandezza in meno rispetto alla riproiezione, ma il risultato resta inutilizzabile.
- Per l'implicit QR la scalatura ottimale perde la biortogonalità sui sistemi molto mal condizionati
  (`cond(B) - 1` arriva a 1e4 con cond(A) = 1e10). L'errore su x non ne risente.

**Condizionamento e stabilità**, cond(A) = 1e6. `cos` è il coseno dell'angolo fra `w_i` e `s_i` (1 = Huang).
Le norme sono le più grandi in cinque passi, da n/2 a n-1; `x_i` è relativa alla soluzione.

| cos | cond(B) - 1 | norma di H_i | norma di x_i | errore | errore con w di norma minima |
|---|---|---|---|---|---|
| 1 | 3.8e-11 | 1.0 | 1.0 | 3.4e-11 | 3.4e-11 |
| 0.99 | 3.5e-11 | 1.0 | 1.3e+15 | 1.4 | 3.4e-11 |
| 0.9 | 3.6e-11 | 1.2 | 8.6e+17 | 7.7e+02 | 3.4e-11 |
| 0.5 | 5.2e-11 | 3.5 | 4.2e+22 | 3.9e+07 | 3.4e-11 |

`cond(B)` è 1 in tutte le righe, e anche la norma di `H_i` resta piccola. Quello che cresce sono le iterate
intermedie: le cifre si perdono quando x torna da 1e17 a 1.

**Tempo**, n = 400: 0.149 s, contro 0.140 s con la riproiezione nella stessa rappresentazione e 0.029 s con
Huang modificato a blocchi.

## 4. Conclusioni

- Per risolvere un sistema continuano a convenire Huang modificato (accuratezza) e implicit LX (velocità).
- Conviene `solve_optimally_conditioned` a chi prova parametri nuovi: a parità di metodo limita i danni
  dell'arrotondamento, e restituisce vettori biortogonali `s_i`, `w_i` già pronti.
- `UpdateChoice::MinimalNorm` rende `H_i` un proiettore ortogonale ma non tocca `z_i`. Con `z_i = e_i` la direzione
  può risultare quasi ortogonale a `s_i` e l'errore esplode; è sicura con `z_i = s_i` o `z_i = a_i`.
