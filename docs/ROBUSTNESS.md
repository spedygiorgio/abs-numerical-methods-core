# Robustezza: che cosa è stato controllato, trovato e corretto

Dicembre 2026, prima della versione 2.1.0. L'obiettivo era trovare le risposte sbagliate date come buone, l'errore
peggiore per una libreria numerica. Il test permanente è `cpp/tests/test_robustness.cpp`: 175 controlli, 96 dei
quali falliscono sul codice precedente.

## 1. Come

- **Test casuali.** Matrici piccole a coefficienti interi, con equazioni ripetute, nulle o contraddittorie. Per gli
  interi la risposta giusta è nota senza arrotondamenti, oppure la soluzione si verifica da sola: una soluzione
  ottima ha i moltiplicatori, un sistema impossibile ha la sua prova.
- **Unità di misura.** Moltiplicare i dati per 1e-300 ... 1e300 non deve cambiare la risposta.
- **Matrici di rango noto**, prodotto di due matrici casuali, fino a 600 x 600.
- **Analisi statica** (gcc, clang-tidy, cppcheck): nessun errore reale. **Sanitizer** di memoria e di comportamento
  indefinito: nessun errore. **Copertura**: i test eseguono il 98% delle righe.

## 2. Il rango

Il difetto più importante. Un'equazione è dipendente quando la sua parte nuova è minore di `dep_tol` volte la sua
norma. Se però una delle equazioni precedenti aveva una parte nuova di 1e-5, il rumore delle successive vale circa
eps / 1e-5 = 2e-11 e supera la soglia di 1e-11: il rumore viene preso per un'equazione e la soluzione è sbagliata.

Alzare la soglia sposta il problema sulle matrici mal condizionate. Il rimedio è l'**ordine**: una parte nuova
piccola è spesso un caso dovuto all'ordine. L'equazione aspetta che siano elaborate tutte le altre, poi viene
riesaminata con soglie via via minori (`defer_lx` in `cpp/src/scalar.hpp`). Così le equazioni
con una parte nuova grande vengono prima, e il rumore che arriva a quelle dubbie resta piccolo.

Per Huang la parte nuova può solo diminuire, perché la proiezione è ortogonale. Per l'implicit LX la proiezione è
obliqua e la parte nuova può anche crescere. Il codice non presuppone che diminuisca: ogni equazione viene accettata
o scartata secondo la parte nuova che ha in quel momento. Che questo basti è una misura (sotto), non un teorema.

Ranghi sbagliati su matrici casuali n x n di rango 2n/3, con la soglia predefinita:

| n | prima, `absp_dsolve` | ora: `dsolve`, `dminnorm`, `dlstsq`, `dnullspace` |
|---|---|---|
| 100 | 5 su 4000 | 0 su 20 000 |
| 300 | 3 su 400 | 0 su 4000 |
| 600 | 11 su 200 (misura di un altro esperimento) | 0 su 500 |

Il tempo non cambia (n = 1500: 0,11 s contro 0,12 s) e neppure la precisione sulle matrici mal condizionate di rango
pieno (Hilbert, Vandermonde, condizionamento da 1e6 a 1e12).
Su alcune matrici vere, con molte equazioni dubbie, il tempo invece raddoppia (`docs/MEASUREMENTS.md`, sezione 3).

I flussi di equazioni non possono riordinare. Lì la soglia predefinita passa a 1e-10:

| ranghi sbagliati | soluzione di base, 1e-11 | 1e-10 | norma minima, 1e-11 | 1e-10 |
|---|---|---|---|---|
| n = 100, 3000 matrici | 6 | 0 | 2 | 0 |
| n = 200, 500 matrici | 3 | 1 | 1 | 1 |

Il controllo della tabella dei flussi modificabili dopo ogni modifica costa poco. Sostituire una riga, un thread,
millisecondi (mediana di 40):

| m x n | senza controllo (prima) | con il controllo |
|---|---|---|
| 400 x 400 | 0,7 | 0,8-0,9 |
| 800 x 800 | 2,9 | 3,0-3,4 |
| 800 x 1600 | 4,5 | 5,7-6,0 |

L'errore dei flussi diventa quindi raro, ma non impossibile. Chi ha già tutte le equazioni usi `absp_dsolve`.

**Precisione singola** (dalla 2.2.0). L'eps è 5e8 volte più grande e le soglie sono state misurate di nuovo, su matrici casuali reali e
complesse di rango ridotto e di rango pieno. Il rumore dell'implicit LX cresce con il numero dei passi, quello di Huang quasi
no, perché ripete le proiezioni:

| ranghi sbagliati, matrici reali di rango ridotto | LX, 1e-5 | 1e-4 | 3e-4 | 1e-3 | Huang, 1e-5 | 3e-5 |
|---|---|---|---|---|---|---|
| n = 30, 1000 matrici | 0 | 0 | 0 | 0 | 0 | 0 |
| n = 100, 150 matrici | 4 | 0 | 0 | 0 | 0 | 0 |
| n = 300, 12 matrici | 11 | 1 | 0 | 0 | 0 | 0 |

Con n = 1200, due sole matrici per caso, l'LX sbaglia ancora qualche rango a 3e-4 e, su matrici complesse, a 1.2e-3. Da qui le soglie
predefinite: 2e-6 min(m,n), almeno 2e-5, per l'LX; 3e-5 per Huang. Il prezzo è che una matrice di rango pieno con condizionamento sopra
circa 1e4 può essere dichiarata di rango incompleto: per quelle serve la doppia precisione, o `dep_tol` più piccolo.

## 3. Gli altri difetti corretti

| Dove | Che cosa succedeva |
|---|---|
| tutte le funzioni | con dati sopra 1e155 o sotto 1e-160 i quadrati uscivano dai limiti: rango 0, a volte con esito positivo |
| `absp_dlp` | costi o termini noti molto piccoli: un punto lontano dall'ottimo dato come ottimo (costi per 1e-9: errore 0,3) |
| `absp_dkkt` | `Z'GZ` singolare, ma calcolata come 1e-16: soluzione dell'ordine di 1e16 con esito positivo |
| disuguaglianze | un'incognita fissata dalle equazioni: falsa prova che il sistema è impossibile |
| flussi modificabili | dopo il passaggio per una matrice mal condizionata restavano errori di 1e-8, e due equazioni uguali sembravano indipendenti |
| `absp_dstochastic`, metodi con punto iniziale | falsa incompatibilità con un punto iniziale lontano, o con un'equazione certa fra equazioni aleatorie |
| motore generico | una contraddizione in un'equazione in unità piccole era nascosta dal termine noto grande di un'altra |

Corretti dopo la 2.1.0 (issue #40), con prove in `test_robustness.cpp`:

| Dove | Che cosa succedeva |
|---|---|
| `absp_dfeasible`, `absp_dqp` | la violazione accettata era relativa a 1 + \|b\| + \|x\|: con dati sotto circa 1e-10 una risposta sbagliata era data come buona |
| `absp_dqp` con `G` mal condizionata | il percorso passa lontano dalla soluzione e i suoi errori facevano sembrare impossibili vincoli compatibili: 665 casi su 3000 con condizionamento 1e8 e tutti i vincoli per l'origine, ora 0 |

Il tratto comune di quasi tutti: si confrontava un errore con la grandezza sbagliata. Un numero è "zero" rispetto
alla grandezza dei **termini che si sono sommati** per ottenerlo, non rispetto al risultato né ad altre equazioni.

Dopo le correzioni, con numeri casuali nuovi: 8000 sistemi lineari, 16 000 problemi con vincoli (disuguaglianze,
quadratici, KKT, lineari), 3000 sequenze di modifiche, 12 000 sistemi aleatori e 3000 sistemi interi, senza errori.

## 4. Limiti che restano

- Un condizionamento sopra circa 1e12 può essere dichiarato rango incompleto: serve `dep_tol` più piccolo.
- `absp_isolve` risponde "nessuna soluzione intera" appena un'equazione lo dimostra, anche se una successiva
  contraddice le altre e non esiste neppure una soluzione reale.
- I metodi delle sole intestazioni C++ mantengono l'ordine dato: per il rango vale quanto detto dei flussi.
