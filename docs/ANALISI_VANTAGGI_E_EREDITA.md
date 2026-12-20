# Metodi ABS oggi: dove servono, cosa manca, chi può raccoglierne l'eredità

Documento di lavoro, 20 dicembre 2026. Basato sui benchmark del pacchetto `absla` (README su `main`,
PR #1 e PR #2 non ancora unite, risultati in `docs/results/`) e su una ricerca sul web (arXiv,
editori, siti universitari, GitHub). Le affiliazioni vengono dalle pubblicazioni citate e possono
essere cambiate: vanno verificate prima di scrivere a qualcuno.

## In breve

1. **Precisione:** il pacchetto ABS è alla pari con LAPACK/Eigen (entro un fattore 2-3 sull'errore)
   per LU implicito, QR implicito e minimi quadrati. Non c'è un vantaggio, ma neanche una perdita.
2. **Velocità su problemi densi "una tantum":** ABS perde. Era 8-10 volte più lento di LAPACK, dopo
   la versione a blocchi con thread è 1,3 volte più lento. Su matrici sparse perde nettamente
   (20-140 volte più lento di UMFPACK), perché le direzioni di ricerca si riempiono (P = U^-1).
3. **Vantaggi dimostrati, in nicchie precise:**
   * **equazioni che arrivano una alla volta** (streaming): 100-1000 volte meno lavoro per
     aggiornamento rispetto a rifare la fattorizzazione;
   * **pochi vincoli e moltissime incognite** (m << n): la versione a memoria limitata risolve
     problemi 100 x 1.000.000 che con l'Abaffiano denso richiederebbero 8 TB, con la stessa memoria
     della LQ di LAPACK (ma 1,5-4 volte più lenta);
   * **robustezza dei metodi iterativi:** ABS-CG, ABS-LSQR e ABS-Craig convergono dove CG, LSQR e
     Craig classici si bloccano per perdita di ortogonalità (fino a 10 volte meno iterazioni).
     Però CG/Craig con ri-ortogonalizzazione completa esplicita ottengono lo stesso risultato con
     metà memoria e metà tempo;
   * **sottoprodotti gratuiti:** base del nucleo, soluzione generale x + H^T q, rango, inversa
     implicita, tutto dallo stesso passo che risolve.
4. **Scoperta più importante della ricerca:** il metodo **PLSS** di Brust e Saunders (Stanford,
   SIAM J. Sci. Comput. 2023) e il suo seguito del 2024 sono, a tutti gli effetti, il metodo ABS di
   Huang scalato con v_i = residuo. Il loro articolo non cita la letteratura ABS. L'equivalenza è
   verificata numericamente in `scripts/plss_equivalence.py` (iterate uguali a 2e-13). Il filone
   moderno "sketch-and-project" e "Kaczmarz" (molto attivo, soprattutto in Cina e negli USA) sta
   riscoprendo idee ABS: è lì che l'eredità ha più probabilità di essere raccolta.
5. **Chi lavora ancora esplicitamente sugli ABS:** pochissimi. Il gruppo iraniano (Golpar-Raboky,
   Mahdavi-Amiri: ABS interi e fattorizzazioni, ultimo lavoro 2022) e Abaffy a Budapest con Moriggia
   a Bergamo (ri-ortogonalizzazione "twice is enough", ultimo lavoro 2024). Su arXiv non esiste
   nessun articolo ABS dopo il 2009. Su GitHub non esiste nessun altro codice ABS oltre al nostro.

---

## Parte 1. Confronto critico con i metodi classici

### 1.1 Tabella riassuntiva

| Problema | Metodo classico di riferimento | Risultato ABS (nostri benchmark) | Verdetto |
|---|---|---|---|
| Sistema denso quadrato, una volta | LAPACK `dgesv` (LU, BLAS-3) | Errore uguale entro 2-3x; LX a blocchi + 4 thread 0,27 s contro 0,20 s (n = 2000) | **Parità di precisione, più lento** |
| Minimi quadrati densi | `dgels`, Eigen QR | QR implicito e MGS (A5) uguali a Householder; A1/A3 perdono come cond^2 (come nel 1993) | **Parità** con gli algoritmi giusti |
| Rango deficitario, soluzione di norma minima | SVD (`dgelsd`) | MGS trova il rango esatto e la soluzione di norma minima a 2e-13 | **Parità**, più economico della SVD |
| Equazioni che arrivano in streaming | Rifattorizzare, oppure QR con Givens | 0,1-0,2 ms per equazione contro 11-165 ms (n = 1000) | **Vantaggio chiaro** contro il ricalcolo; pari contro un QR con aggiornamento, ma senza codice aggiuntivo |
| Pochi vincoli, molte incognite (m << n) | LQ di LAPACK | Stessa memoria, 1,5-4x più lento; possibile solo grazie alla memoria limitata | **Parità di memoria**, vantaggio solo se le righe non si possono tenere tutte |
| SPD mal condizionato (spettro di Strakos) | CG | ABS-CG 205 iterazioni contro 2051 (cond 1e6); converge dove CG si blocca | **Vantaggio su CG puro**, ma CG + ri-ortogonalizzazione fa lo stesso a metà costo |
| Poisson 2D (CG senza problemi) | CG, Eigen CG | Stesse iterazioni, 25-100x più tempo, 131 MB contro 0,5 MB | **Svantaggio netto** |
| Non simmetrico | GMRES, BiCGSTAB | ABS-GMRES = GMRES al doppio del costo | **Nessun vantaggio** |
| Minimi quadrati sparsi | LSQR | ABS-LSQR converge in 532-804 iterazioni dove LSQR non converge in 10.000 | **Il vantaggio più chiaro**, da confrontare ancora con LSMR e LSQR ri-ortogonalizzato |
| Craig (norma minima) | CGNE/Craig | ABS-Craig converge in al più m passi dove Craig fallisce | **Vantaggio su Craig puro**, pari con ri-ortogonalizzazione |
| Sistemi sparsi diretti | UMFPACK, Eigen SparseLU | 20-140x più lento, fill-in da 2 a 1000 volte maggiore | **Svantaggio netto** (strutturale) |
| KKT densi | LU sul sistema completo, QR nello spazio nullo | Corretto ma 1,5-4x più lento | **Nessun vantaggio** in velocità |
| KKT sparsi, pochi vincoli | UMFPACK | CG proiettato con proiettore di Huang: fino a 3x meno memoria, 4-20x più lento | **Svantaggio** finché manca un precondizionatore |

### 1.2 Lettura onesta

* **Dove ABS non vincerà mai:** fattorizzazione diretta di matrici sparse. È un limite strutturale:
  le direzioni di ricerca del LU implicito sono le colonne di U^-1, che si riempiono anche se A è a
  banda. Nessun ordinamento lo risolve (AMD aiuta 8-14 volte, ma partiamo da 100-1000 volte peggio).
  Conviene dirlo chiaramente nella documentazione e non investirci altro tempo.
* **Dove ABS è "corretto ma non migliore":** problemi densi una tantum, GMRES, KKT densi. Qui il
  valore è didattico e di unificazione: un solo motore e una scelta di parametri per metodo.
* **Dove ABS ha un vantaggio reale:** (a) problemi in cui le equazioni arrivano o cambiano nel tempo;
  (b) robustezza in aritmetica finita dei metodi di Krylov, perché l'Abaffiano conserva la
  terminazione finita; (c) quando servono insieme soluzione, rango e base del nucleo. Il punto (b) va
  presentato con onestà: lo stesso effetto si ottiene con la ri-ortogonalizzazione esplicita, che è
  più economica. L'argomento ABS diventa forte solo se si mostra un caso in cui la ri-ortogonalizzazione
  esplicita non basta, oppure in cui la forma ABS costa meno (vedi 1.3, idea A).

### 1.3 Opportunità di miglioramento (non ancora provate)

In ordine di rapporto tra probabilità di successo e lavoro.

**A. Collegare ABS al filone "sketch-and-project" (PLSS, Kaczmarz a blocchi).** È l'opportunità più
promettente. PLSS con sketch dei residui coincide con Huang scalato con v = r (verificato). Quindi:
* implementare PLSS e la variante con sketch di colonne identità nel pacchetto (sono una riga di
  parametri `v`), e rifare i loro esperimenti contro LSQR e LSMR;
* provare **v casuali** (gaussiani, o righe campionate come in Kaczmarz randomizzato): un "ABS
  randomizzato" con la terminazione finita garantita dall'Abaffiano. Nessuno dei due filoni lo ha
  fatto in modo sistematico con tutte le sottoclassi ABS;
* scrivere una breve nota (arXiv) "PLSS is a scaled ABS method": è un risultato pulito, utile e
  citabile, e mette la letteratura ABS sotto gli occhi della comunità che oggi è più attiva.

**B. ABS non lineare contro Kaczmarz non lineare.** Dal 2022 sono usciti molti lavori sui metodi di
Kaczmarz non lineari (es. arXiv 2209.06082, 2503.10172). Il metodo ABS di Huang non lineare
(math/0106029) è la loro versione "con memoria". Un confronto diretto su sistemi non lineari
sottodeterminati è nuovo e pubblicabile. Serve recuperare o riscrivere il codice Fortran del 2001.

**C. Precondizionamento.** Il CG proiettato per KKT sparsi (PR #2) perde solo perché non è
precondizionato. Il proiettore di Huang si combina con un precondizionatore (es. Cholesky incompleto
di G, o il "constraint preconditioner"). È il passo necessario perché il risultato sui KKT sparsi
diventi competitivo.

**D. Precisione mista.** Il LU implicito a blocchi in `float` (o su GPU) seguito da raffinamento
iterativo in `double` (già presente: `refine`). È la tecnica che oggi rende competitivi i solutori
diretti (Higham, Carson). Per ABS non è mai stata provata.

**E. Rimozione di equazioni (downdating).** Oggi aggiungiamo equazioni una alla volta. Toglierle
(finestra mobile su dati in streaming, vincoli attivi che si disattivano in un metodo di insieme
attivo) renderebbe ABS utile per regressione online e programmazione quadratica. L'algebra del
downdating dell'Abaffiano non è nel pacchetto e, per quanto trovato, nemmeno nella letteratura recente.

**F. ABS intero (equazioni diofantee, forma di Smith e di Hermite).** È l'unico filone ABS ancora
attivo (gruppo iraniano). Nessuna libreria numerica moderna lo offre. Con aritmetica a precisione
arbitraria (GMP/FLINT) si potrebbe confrontare con PARI e FLINT sulla forma normale di Hermite.
Nicchia piccola, ma senza concorrenza ABS.

**G. Riciclo di sottospazi e più termini noti.** L'Abaffiano finale contiene una base del nucleo e
le direzioni coniugate: riusarle per sequenze di sistemi con la stessa matrice o matrici vicine
(come fanno i metodi di Krylov con "recycling") è un uso naturale non ancora provato.

**H. Diffusione.** Binding Python (pybind11) e un pacchetto Julia (oppure contributi a Krylov.jl)
sono il modo più rapido per farlo usare a qualcuno. Senza questi, nessuno proverà il codice.

**I. Benchmark su matrici reali.** La collezione SuiteSparse non era raggiungibile dalla macchina di
build. Il benchmark legge già file `.mtx`: basta scaricarli sul PC di Giorgio e lanciarlo.

---

## Parte 2. Chi lavora sui metodi ABS o potrebbe raccoglierne l'eredità

### 2.1 Ricercatori ABS ancora attivi (pubblicazioni ABS dopo il 2015)

| Chi | Affiliazione (dalla pubblicazione) | Lavori recenti | Perché è rilevante |
|---|---|---|---|
| **József Abaffy** (coautore originale) | Óbuda University, Institute of Applied Mathematics, Budapest | "Twice is enough method for A^T A conjugate directions and for biconjugate directions", Miskolc Math. Notes 25 (2024), con V. Moriggia ([PDF](https://aisberg.unibg.it/retrieve/39eb6168-32da-415b-958a-0fc5043855b5/MMN.2024.4418_TwiceIsEnough.pdf)); "Reprojection of the conjugate directions in the ABS class" Parte I, Acta Polytechnica Hungarica 13(3) 2016 ([PDF](https://epa.hu/02400/02461/00065/pdf/EPA02461_acta_polytechnica_hungarica_2016_03_007-024.pdf)) e Parte II, WP Unibg 1/2017 ([PDF](https://aisberg.unibg.it/bitstream/10446/86246/1/Binder_wp_meq_q1-2017.pdf)) | È la persona viva che conosce meglio i codici originali; ha codice MATLAB recente (vedi 3.2) |
| **Vittorio Moriggia** | Università di Bergamo, Dipartimento di Scienze Economiche | Coautore di Abaffy 2024 | Contatto a Bergamo, possibile custode di archivi del dipartimento |
| **Szabina Fodor** | Corvinus University di Budapest (da verificare) | "Reorthogonalization methods in ABS classes", Acta Polytechnica Hungarica 12(6), 2015, con Abaffy | Ha lavorato sulla stessa linea della ri-ortogonalizzazione |
| **Effat Golpar-Raboky** | University of Qom, Iran | "A generalization of the ABS algorithms and its application to some special real and integer matrix factorizations", Iranian J. Numer. Anal. Optim. 12(2), 2022 ([link](https://doaj.org/article/761a864fe37b495b8af4cdf3e8cba14e)); "Rank reduction processes for solving linear Diophantine systems and integer factorizations: a review", Bull. Iranian Math. Soc. 46 (2020) ([link](https://link.springer.com/article/10.1007/s41980-019-00282-8)); "On generalized Schur complement...", J. Math. Modeling 10(1) 2022 | La ricercatrice ABS più attiva oggi; ABS intero e fattorizzazioni |
| **Nezam Mahdavi-Amiri** | Sharif University of Technology, Teheran | Coautore dei lavori sopra; coautore della review ABSPACK 2002 ([dblp](https://dblp.org/pers/m/Mahdavi=Amiri:Nezam.html)) | Ha formato una scuola ABS in Iran (Esmaeili, Golpar-Raboky, Khorramizadeh) |
| **Mostafa Khorramizadeh** | Shiraz University of Technology (da verificare) | ABS interi, sistemi diofantei perturbati di rango uno ([econbiz](https://www.econbiz.de/Record/an-efficient-algorithm-for-solving-rank-one-perturbed-linear-diophantine-systems-using-rosser-s-approach-khorramizadeh-mostafa/10009017285)) | Allievo della scuola iraniana |
| **Aurél Galántai** | Óbuda University, Budapest | "The rank reduction procedure of Egerváry", CEJOR 2010 ([PDF](http://www.inf.u-szeged.hu/~csendes/EgervarySI/GalantaiFinal.pdf)); libro "Projectors and Projection Methods" (Kluwer 2004); "Extended rank reduction formulas containing Wedderburn and ABS rank reducing processes", LAA 2013 ([link](https://www.sciencedirect.com/science/article/pii/S0024379513005508)) | Il teorico di riferimento sull'eredità di Egerváry; coautore con Spedicato del working paper 2007 sui metodi non lineari |

Gruppi storici, attività recente non trovata:
* **Praga, Istituto di Informatica dell'Accademia Ceca delle Scienze:** Ladislav Lukšan, con
  Ctirad Matonoha e Jan Vlček, mantiene ancora il sistema di ottimizzazione Fortran **UFO** (versione
  2024, [descrizione](https://www.cs.cas.cz/matonoha/download/2025_SNA.pdf), [pagina](https://www.cs.cas.cz/~luksan/ufo.html)).
  Lukšan è coautore degli esperimenti ABSPACK del 2001. La mail a Lukšan è già in bozza: se non
  risponde, Matonoha è il contatto alternativo.
* **Dalian University of Technology:** Xia Zunquan, Zhang Liwei, Feng Enmin. Libro in cinese
  "Introduction to ABS Methods in Optimization" (Dalian UT Press, 1998). Nessuna attività ABS recente
  trovata.
* **Elena Bodon, Antonino Del Popolo** (Bergamo, autori ABSPACK): nessuna attività recente trovata.

### 2.2 Comunità che potrebbero raccogliere l'eredità (non lavorano su ABS, ma su idee equivalenti)

| Chi | Dove | Perché |
|---|---|---|
| **Johannes J. Brust e Michael A. Saunders** | Saunders: Stanford, Systems Optimization Laboratory (autore di LSQR, LSMR, MINRES). Brust: UC San Diego all'epoca del PLSS | Il loro **PLSS** (SIAM J. Sci. Comput. 45, 2023, [arXiv 2207.07615](https://arxiv.org/abs/2207.07615), codice su [GitHub](https://github.com/johannesbrust/PLSS)) e "Structured Sketching for Linear Systems" ([arXiv 2407.00746](https://arxiv.org/abs/2407.00746), 2024) sono metodi ABS scalati senza citarli. Sono il pubblico ideale per una nota sull'equivalenza, e Saunders è la persona più autorevole al mondo su LSQR/Craig, cioè proprio i metodi su cui ABS ha mostrato il vantaggio maggiore |
| **Comunità "sketch-and-project" e Kaczmarz randomizzato** | Es. Gower e Richtárik ("Randomized Iterative Methods for Linear Systems", [arXiv 1506.03296](https://arxiv.org/abs/1506.03296)); molti gruppi cinesi su Kaczmarz greedy, a blocchi e non lineare (es. [arXiv 2209.06082](https://arxiv.org/abs/2209.06082), [2503.10172](https://arxiv.org/abs/2503.10172), [2511.12885](https://arxiv.org/abs/2511.12885)); rassegna in [arXiv 2401.02842](https://arxiv.org/abs/2401.02842) | Kaczmarz è "ABS senza memoria"; Huang è "Kaczmarz con memoria completa". La versione a memoria limitata del nostro pacchetto sta esattamente in mezzo |
| **Manutentori di Krylov.jl** (JuliaSmoothOptimizers) | Dominique Orban (Polytechnique Montréal) e Alexis Montoison | La libreria open source di riferimento per LSQR, LSMR, CRAIG, CG: il posto naturale dove ABS-LSQR e ABS-Craig potrebbero entrare come varianti robuste |
| **Eredità di Egerváry in Ungheria** | Gruppo di Galántai e Abaffy (Óbuda); numero speciale di CEJOR dedicato a Egerváry (2010) | Interesse storico e matematico: ABS discende dal processo di riduzione del rango di Egerváry (1955) |

### 2.3 Progetti open source

Su GitHub non esiste nessun altro codice ABS (ricerca per "Abaffy", "Abaffian", "ABS Huang",
"implicit LX" a dicembre 2026: l'unico risultato è questo repository). PLSS di Brust è l'unico
codice moderno che implementa, senza saperlo, un metodo ABS.

---

## Parte 3. Dove cercare altro vecchio codice

| Fonte | Cosa potrebbe esserci | Come recuperarlo |
|---|---|---|
| **IAC-CNR, Roma** ("Mauro Picone"), serie *Monografie di Software Matematico* n. 21 (1983) e n. 33 (1984) | Listati Fortran dei primi codici ABS (già in `papers/WISHLIST.md`, priorità 1 e 2) | Biblioteca dell'IAC-CNR o prestito interbibliotecario tramite Bicocca (catalogo ACNP) |
| **Abaffy, Óbuda University** | Codice MATLAB recente per 22 algoritmi coniugati ABS e per i metodi biconiugati; l'articolo del 2024 dice che il codice è nell'appendice del working paper "Abaffy ATA ABS CD 2019", indicato come `http://users.nik.uni-obuda.hu/kissdani/publications//Abaffy ATA ABS CD 2019.pdf` (link stampato, forse non più attivo) | Chiedere direttamente ad Abaffy, oppure cercare il file sul sito di Dániel Kiss (Óbuda) o su Internet Archive |
| **Lukšan, Praga** | Codici ABSPACK usati negli esperimenti 2001 (math/0105074-0105076) e, probabilmente, i Fortran 77 non lineari di math/0106029 | Mail già in bozza; alternativa Matonoha. La distribuzione di UFO (`ufodis.html`, file `ufolg.tar.gz`) va controllata: non risulta che contenga ABS, ma contiene le routine di algebra lineare del gruppo |
| **Università di Bergamo** | Listati ABSPACK di Elena Bodon, working paper del Dipartimento (archivio Aisberg), materiale di Spedicato | Moriggia come contatto interno; archivio Aisberg (aisberg.unibg.it) per i working paper; biblioteca (bibeco-desk, già contattata) |
| **Hatfield / University of Hertfordshire**, Numerical Optimisation Centre | Abaffy (1987) Report 192, "package for sparse linear systems using six algorithms in the ABSg class" | I report NOC di Hatfield finanziati dall'esercito USA sono in parte su DTIC (es. [ADA235911](https://apps.dtic.mil/sti/pdfs/ADA235911.pdf), che cita gli algoritmi ABS); cercare il Report 192 su DTIC e chiedere all'archivio dell'University of Hertfordshire |
| **Dalian University of Technology** | Codici dei lavori cinesi (Xia, Zhang, Feng), libro del 1998 | Biblioteca di Dalian UT; difficile senza un contatto |
| **Tesi di dottorato iraniane** (Sharif, Qom) | Implementazioni di ABS interi e scalati | Chiedere a Golpar-Raboky o Mahdavi-Amiri |
| **Netlib** | Nessun codice ABS trovato (ricerca testuale senza risultati) | Si può ancora provare il NA-Digest per annunci dei convegni ABS (Bergamo, Cina) |

Nessuna di queste persone è stata contattata. Le bozze di email vanno preparate solo su richiesta
di Giorgio e inviate da lui.

## Fonti principali

* Benchmark: `README.md` su `main`, PR [#1](https://github.com/spedygiorgio/abs-numerical-methods/pull/1)
  e [#2](https://github.com/spedygiorgio/abs-numerical-methods/pull/2), `docs/results/`.
* Brust, Saunders, *PLSS: A Projected Linear Systems Solver*, SIAM J. Sci. Comput. 45 (2023),
  [arXiv 2207.07615](https://arxiv.org/abs/2207.07615).
* Abaffy, Moriggia, Miskolc Math. Notes 25 (2024) 5-19, [real.mtak.hu](https://real.mtak.hu/id/eprint/196488).
* Golpar-Raboky, Mahdavi-Amiri, Bull. Iranian Math. Soc. 46 (2020), [Springer](https://link.springer.com/article/10.1007/s41980-019-00282-8).
* Galántai, *The rank reduction procedure of Egerváry*, CEJOR 18 (2010), [Springer](https://link.springer.com/article/10.1007/s10100-009-0124-0).
* Voce Wikipedia [ABS methods](https://en.wikipedia.org/wiki/ABS_methods).
