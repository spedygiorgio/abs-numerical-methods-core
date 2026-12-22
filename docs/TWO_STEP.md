# ABS a due equazioni per passo

Fonti (`papers/LITERATURE.md`; i PDF restano solo in locale):

- **AMP04**: Amini, Mahdavi-Amiri, Peyghami, *ABS-type methods for solving full row rank linear systems
  using a new rank two update*, Bull. Austral. Math. Soc. 70 (2004) 17-34.
- **ASA17**: Asadbeigi, Paripour, Babolian, Javadi, *General solution of full row rank linear systems of
  equations using a new compression ABS model*, Math. Sci. 11 (2017) 333-343 (open access).

| file | contenuto |
|---|---|
| `cpp/include/absla/two_step.hpp` | `solve_two_step` (le due varianti, in forma compressa) e `params::two_step` per il motore generale |
| `cpp/tests/test_two_step.cpp` | controlli delle proprietà e dei casi limite (in ctest) |
| `cpp/examples/benchmark_two_step.cpp` | confronti; output in `docs/results/benchmark_two_step.txt` |

## 1. Il metodo

Siano `r1`, `r2` i residui delle due equazioni nel punto corrente. Gli articoli le scalano,
`a1 <- r2 a1` e `a2 <- r1 a2`, così i due residui diventano uguali e la differenza
`c = r1 a2 - r2 a1` ha residuo zero. Tolta `c` dall'Abaffiana (`H c = 0`), ogni direzione `H^T z`
cambia i due residui della stessa quantità: un solo passo li annulla entrambi. Dopo `i` passi
valgono le prime `2i` equazioni, e la soluzione arriva in `ceil(m/2)` passi.

- **ASA17** usa due aggiornamenti di rango uno per passo.
- **AMP04** li raggruppa in un aggiornamento di rango due, sfasato di mezzo passo.

In entrambi l'Abaffiana perde due righe per passo.

## 2. Che cosa abbiamo ricavato noi

Questi punti **non** sono negli articoli.

1. **È un metodo ABS scalato con passi da un'equazione.** I vettori di scala sono
   `v_{2i-1} = r1 e_{2i} - r2 e_{2i-1}` e `v_{2i} = r1 e_{2i}` (per AMP04, `r2 e_{2i-1}`). Nei passi
   dispari il residuo scalato è zero, quindi cambia H ma non x. Le riduzioni di rango restano `m`:
   "metà dei passi" è un modo diverso di contare, non meno lavoro. Verificato iterata per iterata
   contro `solve_generic`.
2. **AMP04 con pivot sequenziale coincide con ASA17**: stessi pivot, stesse iterate.
3. **Con i parametri di Huang** (`z = w = A^T v`) si ottengono le iterate di Huang a blocchi con
   `block = 2`, qualunque sia la scalatura. Huang a blocchi non ne ha bisogno, perché usa due
   lunghezze di passo.
4. **La scalatura con i residui è instabile.** In ASA17, se `|r2| << |r1|`, `c` e `a2` scalata sono
   quasi parallele e si perde un fattore circa `|r1/r2|` di accuratezza (in AMP04 il contrario). Un
   residuo nullo in teoria e pari a 1e-17 in pratica rovina il passo.
5. **Rimedio: una rotazione di Givens.** Con `rho = hypot(r1, r2)`:
   `c = (r1 a2 - r2 a1)/rho` (residuo 0) e `d = (r1 a1 + r2 a2)/rho` (residuo `rho`). I vettori di
   scala sono ortonormali, il costo è lo stesso e il caso "un residuo nullo" non è più speciale. È la
   scelta predefinita; `PairScaling::Residuals` riproduce gli articoli.
6. **Il pivot a minore massimo di AMP04 è meno accurato di quello sequenziale.** x si muove lungo una
   riga di H che la ricerca, fatta un passo dopo, spesso non elimina. Le iterate crescono con n e si
   perdono cifre (tabella sotto).

## 3. Correzioni agli algoritmi stampati

Le formule sono tutte leggibili nelle immagini delle pagine. Quattro però vanno corrette:

| dove | stampato | corretto |
|---|---|---|
| AMP04 (3.8)-(3.9) e passo 7 | `M` = valore assoluto del minore | minore **con segno**, altrimenti `w^T e = -1` |
| AMP04 Alg. 2, passo 4 | `beta = r_{2i+1}(x_i)` | `beta = r_{2i+2}(x_i)`, come nell'Alg. 1 |
| ASA17 Remark 2.9 e 3.2 | `w = 1/(sign(t) t)` | `w = 1/t`, altrimenti `w^T t = -1` se `t < 0` |
| ASA17 passi 2(d) e 6(d) | se i due residui sono nulli, si salta alla coppia successiva | H va aggiornata comunque |

L'ultimo è un errore sostanziale: x è giusto che resti fermo, ma senza aggiornare H i passi seguenti
violano le due equazioni. Basta `x0 = 0` con `b1 = b2 = 0`: in una prova 10 x 10 l'algoritmo
stampato lascia un residuo di 0.38, quello corretto di 3e-16.

Inoltre l'analisi di stabilità di ASA17 (sez. 4) assume `V = I`. I vettori di scala effettivi sono
quelli del punto 1, che non sono ortogonali: la conclusione di "perturbazione minima del residuo" non
vale per l'algoritmo com'è scritto. L'ipotesi di ortogonalità vale invece con la rotazione.

## 4. Risultati (un core)

**Costo**, moltiplicazioni / n^3 con n = 400:

| m | ASA17 | AMP04 sequenziale | AMP04 minore massimo | formula ASA17 | formula AMP04 |
|---|---|---|---|---|---|
| 200 | 0.171 | 0.172 | 0.315 | 0.167 | 1.083 |
| 400 | 0.341 | 0.343 | 0.508 | 0.333 | 1.417 |

La formula di ASA17, `n m^2 - 2/3 m^3`, è confermata: è il costo dell'implicit LX ordinario. I
17/12 n^3 di AMP04 dipendono dalla memorizzazione densa di H, non dal metodo: con `H_1 = I` in forma
compressa, e senza ricalcolare un prodotto già noto, anche AMP04 (pivot sequenziale) costa `n^3/3`.

**Sistemi casuali**, n = 1000 (mediana di 5):

| metodo | errore | secondi |
|---|---|---|
| ASA17, scalatura dell'articolo | 2.3e-12 | 0.150 |
| ASA17, rotazione | 5.1e-13 | 0.152 |
| AMP04, scalatura e pivot dell'articolo | 6.7e-08 | 0.286 |
| AMP04, rotazione e pivot sequenziale | 3.4e-13 | 0.146 |
| implicit LX (un'equazione) | 3.2e-13 | 0.176 |
| Huang modificato, blocco 2 | 1.5e-13 | 2.463 |
| Huang modificato, blocco 64 | 1.4e-13 | 0.445 |
| LAPACK dgesv | 9.1e-13 | 0.041 |

**Un residuo piccolo** (`delta`, l'altro di ordine 1; A ben condizionata, n = 100): equazione 2 per
ASA17, equazione 1 per AMP04.

| delta | 1e-2 | 1e-4 | 1e-8 | 1e-12 | 1e-16 | 0 |
|---|---|---|---|---|---|---|
| ASA17, articolo | 2.5e-15 | 1.5e-13 | 1.9e-09 | 2.3e-05 | 1.2e-01 | 6.7e-16 |
| AMP04, articolo | 2.9e-15 | 2.7e-13 | 1.1e-09 | 2.0e-05 | 1.3e-01 | 7.6e-16 |
| entrambi, rotazione | 6e-16 | 6e-16 | 6e-16 | 6e-16 | 6e-16 | 6e-16 |

**Pivot nell'aggiornamento di rango due** (rotazione, mediana di 11 sistemi con soluzione in [-1, 1]);
"max x" è la componente più grande di tutte le iterate:

| n | sequenziale: max x | errore | minore massimo: max x | errore |
|---|---|---|---|---|
| 100 | 6 | 1.6e-14 | 16 | 4.9e-14 |
| 400 | 17 | 6.9e-14 | 2.0e+03 | 1.0e-11 |
| 800 | 26 | 5.1e-13 | 9.8e+04 | 2.0e-09 |

## 5. Conclusioni

- Con la rotazione e il pivot sequenziale il metodo è accurato quanto l'implicit LX e ha lo stesso
  costo. L'aggiornamento di rango due è un po' più rapido in questa misura (0.146 s contro 0.176 s),
  probabilmente perché attraversa la memoria la metà delle volte, come fa in grande `blocked_lx.hpp`.
- **Non confermiamo** la maggiore accuratezza dichiarata da AMP04 rispetto a Huang, Huang modificato e
  LX: nelle nostre prove l'algoritmo com'è scritto è il meno accurato. L'articolo non riporta tabelle,
  quindi non possiamo ripetere i suoi esperimenti.
- Huang modificato a blocchi è circa due volte più accurato sui sistemi casuali e dà la soluzione di
  norma minima, ma con blocco 2 è molto più lento.
- Interesse soprattutto teorico: per la velocità conviene `solve_implicit_blocked`, per l'accuratezza
  Huang modificato.

**Nota su Huang a blocchi.** Nella tabella 3 del benchmark `solve_block_huang` con blocco 64 perde
accuratezza sui sistemi mal condizionati (errore 1.2e-5 a cond 1e10, contro 1.4e-7 con blocco 1 o 2): dentro
il blocco le righe non venivano riproiettate contro la base precedente. La misura è anteriore alla
correzione, descritta in `docs/IMPLICIT_QR_BLOCK_HUANG.md` (PR 22), che riporta il blocco 64 all'accuratezza
del blocco 1.
