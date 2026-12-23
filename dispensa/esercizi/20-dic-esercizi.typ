#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#align(center)[
  #text(size: 18pt, weight: "bold")[Esercizi — domenica 20 dicembre]
  #v(0.2em)
  Sistemi lineari: metodi diretti (più il recupero del 19)
]

#nota(titolo: "come lavorare")[
  - Mattina: dal foglio del 19 almeno *B1* e *B5* (circa 1h). Pomeriggio: questo foglio (circa 4h).
  - Oggi le function le *scrivi tu*: `forsub.m`, `backsub.m`, `meg.m`, `meg_pivot.m`, `lufact.m`. All'esame userai quelle del sito, ma riscriverle una volta fissa per sempre gli indici dei cicli.
  - Ogni risultato va verificato con il backslash `\` di MATLAB, usando `norm(x - xbs)` (deve uscire circa $10^(-15)$).
  - Le soluzioni sono in `20-dic-soluzioni.pdf`. Aprile solo dopo aver finito ogni parte.
]

= Parte 0 — Teoria su carta (15 min)

#domanda[
  Senza appunti: _Fattorizzazione LU: definizione, ipotesi di esistenza, algoritmo, come si usa per risolvere $A bold(x) = bold(b)$, costo. Perché e quando conviene rispetto al MEG?_ Poi confronta la tua risposta con la sezione 4.4.
]

= Parte A — Sistemi triangolari (30 min)

== A1. Sostituzioni in avanti
Scrivi `x = forsub(L,b)`, con `n = length(b)` e un ciclo `for i = 1:n`. Per la sommatoria usa il prodotto riga per colonna `L(i,1:i-1)*x(1:i-1)`. Risolvi
$ L = mat(2, 0, 0, 0; 1, 1, 0, 0; 3, 2, 4, 0; 0, -1, 1, 3), quad bold(b) = mat(2; 2; 9; 3). $

_Indizio:_ inizializza `x = zeros(n,1)`, così il prodotto con `x(1:0)` vuoto vale 0 al primo passo e non serve un caso a parte.

== A2. Sostituzioni all'indietro
Scrivi `x = backsub(U,b)` con `for i = n:-1:1` e risolvi
$ U = mat(1, 1, 3, 0; 0, 1, 2, -1; 0, 0, 4, 1; 0, 0, 0, 3), quad bold(b) = mat(2; 0; 6; 6). $

_Indizio:_ la sommatoria è `U(i,i+1:n)*x(i+1:n)`.

= Parte B — MEG e pivotazione (1h15)

== B1. MEG senza pivotazione
Scrivi `x = meg(A,b)`, cioè riduzione più `backsub(triu(A),b)`, con il ciclo su `j` da `k+1`. Risolvi
$ A = mat(10, 4, 3, -2; 2, 20, 20, -1; 3, -6, 4, 3; -3, 0, 3, 1), quad bold(b) = mat(5; 24; 13; -2). $
Aggiungi dopo il calcolo di $m_(i k)$ la riga `fprintf('k=%d, i=%d, mik=%13.6e\n',k,i,mik)` e annota i moltiplicatori.

== B2. Quando il MEG si ferma
$ A = mat(1, 1, 3; 2, 2, 2; 3, 6, 4), quad bold(b) = mat(5; 6; 13). $
+ Calcola `det(A)` e i minori principali `det(A(1:k,1:k))` per $k = 1, 2, 3$. Cosa prevede il teorema di terminazione?
+ Lancia `meg(A,b)`. Cosa esce, e perché?
+ Scrivi `meg_pivot.m`: cerca il pivot con `[~,r] = max(abs(A(k:n,k))); r = r+k-1;` e scambia le righe con `A([k r],:) = A([r k],:)` (stessa cosa per `b`). Risolvi e stampa i moltiplicatori.

_Indizio:_ guarda il minore di ordine 2. Per la riduzione basta la riga 2 dopo il primo passo.

== B3. espivot: la pivotazione salva l'accuratezza
$ A = mat(1, 1 + 0.5 dot 10^(-15), 3; 2, 2, 20; 3, 6, 4), quad bold(b) = mat(5 + 0.5 dot 10^(-15); 24; 13), quad bold(x)_"es" = mat(1; 1; 1). $
+ Risolvi con `meg` e con `meg_pivot`, usando `format long e`.
+ Calcola l'errore relativo `norm(x - xes)/norm(xes)` in entrambi i casi.
+ Stampa i moltiplicatori. Quale è il responsabile? Scrivi in un commento il *meccanismo*.

= Parte C — Fattorizzazione LU (1h)

== C1. `lufact` senza pivotazione
Scrivi `[L,U] = lufact(A)` partendo dal MEG: togli `b`, salva $a_(i k) = a_(i k) \/ a_(k k)$ al posto del moltiplicatore e alla fine estrai `L = tril(A,-1) + eye(n)` e `U = triu(A)`. Sulla matrice di B1:
+ verifica `norm(L*U - A)`;
+ risolvi $A bold(x) = bold(b)$ con `forsub` e `backsub` e confronta con B1.

== C2. `lufact` con pivotazione e comando `lu`
+ Aggiungi la pivotazione a `lufact`, con un input `piv` (0 o 1) e un output `P` inizializzato a `eye(n)`. Verifica `norm(L*U - P*A)`.
+ Usala sulla matrice di B2: che $P$ ottieni? Risolvi con $L bold(y) = P bold(b)$ e $U bold(x) = bold(y)$.
+ Rifai con `[L,U,P] = lu(A)` di MATLAB, poi `y = L\(P*b); x = U\y;`.
+ Sulla matrice di B1 la pivotazione scambia qualche riga? Guarda la prima colonna e spiega.

== C3. Più termini noti: misura il vantaggio
Con `n = 1000`, `A = rand(n) + n*eye(n)` e `B = rand(n,200)` (200 termini noti):
+ con un ciclo `for j = 1:200`, risolvi `x = A\B(:,j)` e prendi il tempo con `tic`/`toc`;
+ fai `[L,U,P] = lu(A)` *una volta*, poi nel ciclo `x = U\(L\(P*B(:,j)))`. Prendi il tempo;
+ confronta i rapporti con la stima teorica: $200 dot 2/3 n^3$ contro $2/3 n^3 + 200 dot 2n^2$.

_Indizio:_ il backslash su una matrice piena rifà ogni volta la fattorizzazione, mentre su $L$ e $U$ triangolari esegue solo sostituzioni.

= Parte D — Determinante, inversa, Cholesky (45 min)

== D1. Determinante e inversa con la LU
Matrice di B1.
+ Calcola $det(A)$ come `prod(diag(U))` dalla tua LU senza pivotazione e confronta con `det(A)`.
+ Con la pivotazione, usando la matrice di B2: che relazione c'è tra `prod(diag(U))`, `det(P)` e `det(A)`?
+ Calcola $A^(-1)$ colonna per colonna: LU una volta, poi `for j = 1:n` risolvi con $bold(e)_j$ = `I(:,j)`. Confronta con `inv(A)`.
+ Verifica che `X*b` coincida con la soluzione di B1. Quale dei due modi è più economico, e di quanto?

== D2. Cholesky
$ A = mat(6, 1, -2, 2, 1; 1, 3, 1, -2, 0; -2, 1, 4, -1, -1; 2, -2, -1, 4, 2; 1, 0, -1, 2, 3), quad bold(b) = mat(15; 2; 3; 21; 21). $
+ Verifica che $A$ sia sdp in due modi: con `eig` e con il criterio di Sylvester (ciclo sui minori principali).
+ Risolvi con `R = chol(A); y = R'\b; x = R\y;`. Riconosci la soluzione?
+ Controlla a mano che `R(1,1)` $= sqrt(a_11)$ e `R(1,2)` $= a_12 \/ r_11$.

= Parte E — Fill-in e sparse (30 min)

== E1. La matrice "a freccia"
$n = 10$, $a_(i i) = i$, prima riga e prima colonna uguali a 1, $b_i = i$.
+ Costruiscila *senza cicli* con `A = diag(1:n); A(1,:) = 1; A(:,1) = 1;`.
+ Modifica una copia del MEG in `meg_spy` per disegnare `spy(A)` prima e `spy(U)` dopo, con `subplot(1,2,·)`. Conta `nnz` in entrambi.
+ Permuta con `q = colperm(A)`, risolvi il sistema permutato e ricostruisci `x(q) = xp`. Quanti elementi non nulli ha ora $U$? La soluzione coincide con quella non permutata?

_Indizio:_ guarda dove `colperm` sposta la riga e la colonna piene.

== E2. Formato sparse
+ Costruisci la tridiagonale $n = 3000$ con 2 sulla diagonale e $-1$ sopra e sotto: `e = ones(n,1); S = spdiags([-e 2*e -e],[-1 0 1],n,n);`, poi `F = full(S)`.
+ Confronta la memoria con `whos S F` e il tempo di `S\b` contro `F\b` con `b = ones(n,1)`.
+ Commenta perché il formato sparse conviene sia in memoria sia in tempo.
