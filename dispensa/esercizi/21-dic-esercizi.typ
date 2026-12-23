#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#let must = text(fill: rgb("#c58b00"), size: 13pt)[★★★]
#let opt = text(fill: luma(140), size: 13pt)[★★]

#align(center)[
  #text(size: 18pt, weight: "bold")[Esercizi — lunedì 21 dicembre]
  #v(0.2em)
  Recupero: metodi diretti per sistemi lineari. Solo quello che serve davvero.
]

#nota(titolo: "il piano")[
  - *Mattina* (circa 3h): tutti gli esercizi #must, nell'ordine. Gli #opt solo se ti avanza tempo.
  - *Sera:* teoria del condizionamento (capitolo 5) e quiz.
  - Per le sostituzioni all'indietro dentro `meg` usa pure `x = triu(A)\b`: oggi non serve riscrivere `backsub`.
  - Le *soluzioni* sono in fondo a questo file, dall'ultima pagina in poi. Non sbirciare prima di aver finito ogni esercizio.
  - Gli esercizi saltati dei fogli del 19 e del 20 (B3, B4, B5, B6 del 19; A, B1, C1, C3, D1, E1 del 20) li puoi *ignorare*: i loro concetti li hai già fissati con i quiz e le note di laboratorio.
]

#table(columns: (auto, auto, 1fr, auto), inset: 5pt, stroke: 0.4pt + luma(180),
  table.header([], [*Es.*], [*Contenuto*], [*Tempo*]),
  must, [1], [MEG con e senza pivotazione: quando il MEG si ferma], [40 min],
  must, [2], [espivot: la pivotazione salva l'accuratezza], [30 min],
  must, [3], [`[L,U,P] = lu(A)` e soluzione con $L bold(y) = P bold(b)$, $U bold(x) = bold(y)$], [30 min],
  must, [4], [Cholesky e verifica che la matrice sia sdp], [30 min],
  must, [5], [Tridiagonale con `spdiags` e formato sparse], [20 min],
  opt, [6], [`forsub` e `backsub` scritte da te], [20 min],
)

= #must Esercizio 1 — Quando il MEG si ferma

$ A = mat(1, 1, 3; 2, 2, 2; 3, 6, 4), quad bold(b) = mat(5; 6; 13). $
+ Calcola `det(A)` e i minori principali `det(A(1:k,1:k))`, con $k = 1, 2, 3$. Cosa prevede il teorema di terminazione del MEG senza pivotazione?
+ Scrivi `x = meg(A,b)` (senza pivotazione) seguendo l'algoritmo della dispensa: tripla `for` su `k`, `i`, `j` e alla fine `x = triu(A)\b`. Dopo il calcolo di `mik` aggiungi `fprintf('k=%d i=%d mik=%g\n',k,i,mik)`. Lancialo: cosa esce, e perché?
+ Copia `meg` in `meg_pivot.m` e aggiungi all'inizio del ciclo su `k`:
  ```matlab
  [~,r] = max(abs(A(k:n,k)));  r = r + k - 1;
  A([k r],:) = A([r k],:);     b([k r]) = b([r k]);
  ```
  Risolvi e annota i moltiplicatori. Hanno modulo $<= 1$?

_Indizio:_ guarda il minore di ordine 2, poi calcola a mano la riga 2 dopo il primo passo.

= #must Esercizio 2 — espivot

$ A = mat(1, 1 + 0.5 dot 10^(-15), 3; 2, 2, 20; 3, 6, 4), quad bold(b) = mat(5 + 0.5 dot 10^(-15); 24; 13), quad bold(x)_"es" = mat(1; 1; 1). $
+ Risolvi con `meg` e con `meg_pivot`, usando `format long e`.
+ Calcola l'errore relativo `norm(x - xes)/norm(xes)` in entrambi i casi.
+ Quale moltiplicatore è responsabile del disastro? Scrivi in un commento il *meccanismo*: da dove nasce il pivot piccolo, e cosa succede quando un numero enorme moltiplica valori già arrotondati.

= #must Esercizio 3 — LU di MATLAB con pivotazione

Matrice e termine noto dell'esercizio 1.
+ `[L,U,P] = lu(A)`. Stampa `P`: quali righe sono state scambiate? Controlla `norm(L*U - P*A)`.
+ Risolvi $A bold(x) = bold(b)$ con `y = L\(P*b); x = U\y;`. È la sequenza che userai all'esame.
+ Ora prendi un secondo termine noto, `c = [1; 0; 0]`. Risolvi $A bold(w) = bold(c)$ *riusando* `L`, `U` e `P`, senza rifattorizzare. Scrivi in un commento perché conviene e quanto si risparmia (in termini di $n$).
+ Calcola $det(A)$ come `det(P)*prod(diag(U))` e confrontalo con `det(A)`. Perché serve `det(P)`?

_Indizio:_ $P A = L U$, quindi $det(P) det(A) = det(U)$, e $det(P) = plus.minus 1$.

= #must Esercizio 4 — Cholesky

$ A = mat(6, 1, -2, 2, 1; 1, 3, 1, -2, 0; -2, 1, 4, -1, -1; 2, -2, -1, 4, 2; 1, 0, -1, 2, 3), quad bold(b) = mat(15; 2; 3; 21; 21). $
+ Verifica che $A$ sia simmetrica: `norm(A - A')`.
+ Verifica che sia definita positiva in *due* modi: tutti gli autovalori positivi (`eig`), e criterio di Sylvester (ciclo su `det(A(1:k,1:k))`).
+ Risolvi con `R = chol(A); y = R'\b; x = R\y;`. Riconosci la soluzione?
+ Verifica a mano che `R(1,1)` $= sqrt(a_11)$ e `R(1,2)` $= a_12 \/ r_11$.

_Indizio:_ $R$ è triangolare *superiore* e vale $R^T R = A$, quindi il primo sistema è con $R^T$.

= #must Esercizio 5 — `spdiags` e formato sparse

+ Costruisci la tridiagonale $n = 3000$ con 2 sulla diagonale e $-1$ sopra e sotto:
  ```matlab
  n = 3000; e = ones(n,1);
  S = spdiags([-e 2*e -e], [-1 0 1], n, n);
  F = full(S);  b = ones(n,1);
  ```
  Controlla con `spy(S)` che sia davvero tridiagonale.
+ Confronta la memoria (`whos S F`) e il tempo (`tic; x = S\b; toc` contro `F\b`).
+ Scrivi in un commento perché il formato sparse conviene sia in memoria sia in tempo.
+ Prova `cond(S)`: cosa dice MATLAB? Che alternativa hai?

_Indizio:_ alcune funzioni non accettano matrici sparse. Ripassa la tabella del capitolo 4.

= #opt Esercizio 6 — Sostituzioni scritte da te (solo se avanza tempo)

Scrivi `x = forsub(L,b)` e `x = backsub(U,b)` e verifica il risultato con `\`:
$ L = mat(2, 0, 0, 0; 1, 1, 0, 0; 3, 2, 4, 0; 0, -1, 1, 3), med bold(b) = mat(2; 2; 9; 3), quad U = mat(1, 1, 3, 0; 0, 1, 2, -1; 0, 0, 4, 1; 0, 0, 0, 3), med bold(b) = mat(2; 0; 6; 6). $

_Indizio:_ `x = zeros(n,1)`, e la sommatoria si scrive `L(i,1:i-1)*x(1:i-1)` (rispettivamente `U(i,i+1:n)*x(i+1:n)`).

#pagebreak()

#align(center, text(size: 16pt, weight: "bold")[Soluzioni])

== Esercizio 1
- $det(A) = 12 != 0$. I minori principali valgono $1$, $det mat(1, 1; 2, 2) = 0$ e $12$: il teorema *non garantisce* la terminazione senza pivotazione.
- `meg(A,b)` produce `x = [NaN; NaN; NaN]`. Dopo il passo 1 la riga 2 è $(0, 0, -4)$, quindi $a_22 = 0$ e $m_32 = 3\/0 =$ `Inf`; poi tutto diventa `NaN`. *Nessun messaggio d'errore*: in MATLAB lo scalare diviso zero restituisce `Inf`.
- `meg_pivot`: $bold(x) = (1, 1, 1)^T$, con moltiplicatori $m_21 = 2\/3$, $m_31 = 1\/3$ e $m_32 = 1\/2$, tutti con modulo $<= 1$. Al passo 1 la riga 3, che ha il pivot 3, diventa la prima.

== Esercizio 2
#table(columns: (auto, 1.4fr, auto, 1fr), inset: 4pt,
  table.header([], [*$bold(x)$*], [*Errore rel.*], [*Moltiplicatori*]),
  [senza piv.], [$(-4, 6, 1)$], [$4.08$ (408%)], [$2$, $3$, $-3.38 dot 10^15$],
  [con piv.], [$(1 + 2 dot 10^(-15), 1 - 9 dot 10^(-16), 1)$], [$1.15 dot 10^(-15)$], [$2\/3$, $1\/3$, $1\/2$],
)
*Meccanismo:* al passo 1, $a_22 = 2 - 2(1 + 0.5 dot 10^(-15)) approx -10^(-15)$ per cancellazione (in macchina vale $-8.9 dot 10^(-16)$). Allora $m_32 = a_32 \/ a_22 approx -3.4 dot 10^15$ moltiplica valori già arrotondati: un errore dell'ordine di $epsilon_M approx 10^(-16)$ viene amplificato di circa $10^15$ e diventa $O(1)$. Con la pivotazione $|m_(i k)| <= 1$ e l'amplificazione non c'è.

== Esercizio 3
$ P = mat(0, 0, 1; 0, 1, 0; 1, 0, 0), quad L = mat(1, 0, 0; 2\/3, 1, 0; 1\/3, 1\/2, 1), quad U = mat(3, 6, 4; 0, -2, -2\/3; 0, 0, 2). $
- Le righe 1 e 3 sono scambiate. `norm(L*U - P*A)` $approx 0$.
- $bold(x) = (1, 1, 1)^T$.
- Secondo sistema: con `w = U\(L\(P*c))` si ottiene $bold(w) = (-1\/3, -1\/6, 1\/2)^T$. Riusare la fattorizzazione costa solo $2n^2$ (due sistemi triangolari) invece di $2/3 n^3 + 2n^2$, perché *la LU non dipende dal termine noto*.
- `prod(diag(U))` $= 3 dot (-2) dot 2 = -12$ e `det(P)` $= -1$ (un solo scambio), quindi $det(A) = (-1)(-12) = 12$. Serve `det(P)` perché $P A = L U$ implica $det(P) det(A) = det(U)$, e ogni scambio di righe cambia il segno del determinante.

== Esercizio 4
- `norm(A - A')` $= 0$. Autovalori: $0.0449$, $2.343$, $3.148$, $5.233$, $9.231$, tutti $> 0$. Minori principali: $6, 17, 46, 55, 16$, tutti $> 0$. Quindi $A$ è sdp.
- $bold(x) = (1, 2, 3, 4, 5)^T$.
- $r_11 = sqrt(6) = 2.449490$ e $r_12 = 1\/sqrt(6) = 0.408248$.

== Esercizio 5
- Memoria: `S` occupa circa 170 kB (8998 elementi non nulli), `F` occupa $3000^2 dot 8$ byte $= 72$ MB.
- Tempo: `S\b` impiega millisecondi, `F\b` decimi di secondo. Il backslash sparse riconosce la struttura a banda e lavora solo sugli elementi non nulli; quello pieno fa una LU da circa $2/3 n^3 approx 1.8 dot 10^10$ operazioni.
- `cond(S)` dà errore: `cond` non è definita per matrici sparse. Le alternative sono `cond(full(S))`, se la memoria lo permette, oppure `condest(S)` (una stima, in norma 1).

== Esercizio 6
- `forsub`: $bold(x) = (1, 1, 1, 1)^T$.
- `backsub`: $bold(x) = (-1, 0, 1, 2)^T$.
