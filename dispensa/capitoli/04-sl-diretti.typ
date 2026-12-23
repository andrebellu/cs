#import "../ambienti.typ": *

= Sistemi lineari: metodi diretti

== Il problema

Dati i coefficienti $a_(i j)$ e i termini noti $b_i$, con $i, j = 1, dots, n$, si cercano $x_1, dots, x_n$ tali che
$ A bold(x) = bold(b), quad A = mat(a_11, dots, a_(1n); dots.v, , dots.v; a_(n 1), dots, a_(n n)) in RR^(n times n), quad bold(x), bold(b) in RR^n. $

#teorema(titolo: "esistenza e unicità",
  ipotesi: [$A bold(x) = bold(b)$ sistema lineare quadrato di dimensione $n$.],
  tesi: [Le seguenti proprietà sono *equivalenti*, cioè ognuna implica tutte le altre:
    + esiste un'unica soluzione $bold(x)$ di $A bold(x) = bold(b)$;
    + $det(A) != 0$ ($A$ è *non singolare*);
    + esiste $A^(-1)$ con $A A^(-1) = A^(-1) A = I$ ($A$ è *invertibile*);
    + $"rank"(A) = n$ (le colonne, o le righe, di $A$ sono linearmente indipendenti);
    + $A bold(x) = bold(0) => bold(x) = bold(0)$.
  ])

#esempio(titolo: "rete idrica")[
  In ogni condotto vale la legge di Poiseuille, $Q_(i j) = alpha_(i j) (p_i - p_j)$ con $alpha_(i j) = pi r_(i j)^4 \/ (8 mu L_(i j))$. In ogni nodo interno vale il bilancio $sum_(j in N_i) Q_(i j) = 0$. Sostituendo le pressioni note si ottiene un sistema lineare $4 times 4$ nelle pressioni incognite $p_2, p_3, p_4, p_5$.
]

#table(columns: (auto, 1fr, 1fr), inset: 5pt,
  table.header([], [*Metodi diretti*], [*Metodi iterativi*]),
  [Definizione], [forniscono la soluzione esatta, a meno degli errori di arrotondamento, in un *numero finito* di operazioni], [calcolano $bold(x) = lim_(k -> oo) bold(x)^((k))$; in pratica ci si ferma con un test d'arresto (err $< epsilon$)],
  [Errore relativo], [$norm(bold(x) - hat(bold(x))) \/ norm(bold(x)) <= C epsilon_M$], [$norm(bold(x) - hat(bold(x))) \/ norm(bold(x)) <= C epsilon_M + epsilon$],
  [Come operano], [modificano $A$ e $bold(b)$ fino a un sistema equivalente $tilde(A) bold(x) = tilde(bold(b))$ più semplice], [non modificano $A$ e $bold(b)$: usano $A$ solo in prodotti matrice-vettore],
)
Qui $bold(x)$ è la soluzione esatta, $hat(bold(x))$ quella numerica ed $epsilon$ la tolleranza del test d'arresto.

== Sistemi triangolari

#definizione(titolo: "matrici triangolari")[
  $A$ è *triangolare inferiore* se $a_(i j) = 0$ per $j > i$, e *triangolare superiore* se $a_(i j) = 0$ per $i > j$. In entrambi i casi $det(A) = a_11 a_22 dots.h a_(n n)$, quindi
  $ det(A) != 0 quad <=> quad a_(i i) != 0 quad forall i = 1, dots, n. $
]

#algoritmo(titolo: "sostituzioni in avanti (forsub), L triangolare inferiore")[
  for i = 1 : n \
  #h(1.5em) xᵢ = ( bᵢ − Σⱼ₌₁^(i−1) Lᵢⱼ xⱼ ) / Lᵢᵢ \
  end
]

#algoritmo(titolo: "sostituzioni all'indietro (backsub), U triangolare superiore")[
  for i = n : −1 : 1 \
  #h(1.5em) xᵢ = ( bᵢ − Σⱼ₌ᵢ₊₁ⁿ uᵢⱼ xⱼ ) / uᵢᵢ \
  end
]

#teorema(tipo: "Costo", titolo: "sostituzioni",
  ipotesi: [Sistema triangolare $n times n$ non singolare.],
  tesi: [
    Alla riga $i$ servono $(i-1)$ moltiplicazioni, $(i-2)$ somme, 1 sottrazione e 1 divisione, cioè $2i - 1$ operazioni. In totale
    #chiave[$ sum_(i=1)^n (2i - 1) = 2 (n(n+1))/2 - n = n^2 "operazioni elementari". $]
    Lo stesso vale per le sostituzioni all'indietro.
  ])

In MATLAB, quando la matrice è triangolare, `\` esegue proprio le sostituzioni in avanti o all'indietro. Per sapere le dimensioni dentro una function si usano `[n,m] = size(L)` oppure `n = length(b)`.

== Metodo di eliminazione di Gauss (MEG)

*Obiettivo:* trasformare $A bold(x) = bold(b)$ in un sistema triangolare superiore $U bold(x) = tilde(bold(b))$ equivalente, e risolverlo con le sostituzioni all'indietro.

#definizione(titolo: "principi di equivalenza")[
  + Se si sostituisce un'equazione con una *combinazione lineare* di sé stessa e di un'altra equazione del sistema, si ottiene un sistema equivalente.
  + Se si *scambiano* due o più righe tra loro, si ottiene un sistema equivalente.
]

#esempio[
  $A = mat(2, 0, 3; 2, 1, -1; 4, -2, 1)$ e $bold(b) = (5, 2, 3)^T$.
  - Passo $k = 1$: $R_2 <- R_2 - 1 dot R_1$ e $R_3 <- R_3 - 2 R_1$ danno $mat(2, 0, 3; 0, 1, -4; 0, -2, -5)$ e $(5, -3, -7)^T$.
  - Passo $k = 2$: $R_3 <- R_3 + 2 R_2$ dà $U = mat(2, 0, 3; 0, 1, -4; 0, 0, -13)$ e $tilde(bold(b)) = (5, -3, -13)^T$.
]

#algoritmo(titolo: "MEG (riduzione) + sostituzioni all'indietro (meg.m)")[
  for k = 1 : n−1 #h(2em) (passo = indice della colonna da azzerare) \
  #h(1.5em) [eventuale pivotazione per righe] \
  #h(1.5em) for i = k+1 : n #h(2em) (indice di riga) \
  #h(3em) mᵢₖ = aᵢₖ / aₖₖ #h(2em) (moltiplicatori) \
  #h(3em) for j = k+1 : n #h(2em) (indice di colonna) \
  #h(4.5em) aᵢⱼ = aᵢⱼ − mᵢₖ aₖⱼ #h(2em) (riga i − mᵢₖ · riga k) \
  #h(3em) end \
  #h(3em) bᵢ = bᵢ − mᵢₖ bₖ \
  #h(1.5em) end \
  end \
  U = triu(A); x = backsub(U, b)
]
Il ciclo su $j$ può partire da $k+1$ invece che da $1$, perché a sinistra della diagonale interessa solo che gli elementi siano nulli.

#teorema(tipo: "Costo", titolo: "MEG",
  ipotesi: [$A in RR^(n times n)$ senza struttura particolare.],
  tesi: [
    $ "riduzione:" quad 2/3 n^3 + 1/2 n^2 - 7/6 n, quad quad "MEG + sostituzioni:" quad 2/3 n^3 + 3/2 n^2 - 7/6 n. $
    #chiave[$ "costo del MEG" = O(n^3) approx 2/3 n^3 $]
  ])

#definizione(titolo: "minore principale")[
  Il *minore principale di ordine* $k <= n$ di $A$ è il determinante della sottomatrice formata dalle prime $k$ righe e dalle prime $k$ colonne di $A$. Per $A in RR^(3 times 3)$ sono $a_11$, $det mat(a_11, a_12; a_21, a_22)$ e $det(A)$.
]

#teorema(titolo: "terminazione del MEG senza pivotazione",
  ipotesi: [$A in RR^(n times n)$ con $det(A) != 0$ e *tutti i minori principali non nulli*.],
  tesi: [Il MEG senza pivotazione arriva a terminazione senza divisioni per zero.],
  corpo: [_Controesempio:_ $A = mat(2, 2, 3; 2, 2, 1; 1, 3, 2)$ ha $det(A) != 0$, ma il minore di ordine 2 è nullo: dopo il passo 1 si ottiene $a_22 = 0$ e il MEG si ferma. Basta scambiare $R_2 <-> R_3$ per proseguire.])

=== Pivotazione per righe

Al passo $k$, prima di calcolare i moltiplicatori:
#chiave[
  cerco $r$, con $k <= r <= n$, tale che $|a_(r k)| = max_(k <= i <= n) |a_(i k)|$, e scambio la riga $r$ con la riga $k$, sia in $A$ sia in $bold(b)$.
]

Dopo lo scambio $|a_(k k)| = max_(k <= i <= n) |a_(i k)|$, quindi $|m_(i k)| <= 1$. Poiché $m_(i k)$ moltiplica elementi $a_(k j)$ già modificati e quindi affetti da arrotondamento, *moltiplicatori limitati da 1 tengono limitata la propagazione degli errori*.

#teorema(titolo: "terminazione con pivotazione",
  ipotesi: [$A in RR^(n times n)$ con $det(A) != 0$.],
  tesi: [Il MEG con pivotazione per righe arriva a terminazione, cioè costruisce $U$ triangolare superiore, senza divisioni per zero.],
  corpo: [Il backslash `\` di MATLAB usa *sempre* la pivotazione.])

#esempio(titolo: "vantaggi della pivotazione (espivot)")[
  $A = mat(1, 1 + 0.5 dot 10^(-15), 3; 2, 2, 20; 3, 6, 4)$, con $bold(b)$ scelto in modo che la soluzione esatta sia $bold(x) = (1, 1, 1)^T$.
  - *Senza* pivotazione il MEG termina, ma dà $bold(x) approx (-4, 6, 1)$, con errore relativo del *408%*. I moltiplicatori sono $m_21 = 2$, $m_31 = 3$ e $m_32 approx -3.4 dot 10^15$: è quest'ultimo a far esplodere gli errori.
  - *Con* pivotazione i moltiplicatori sono $2\/3$, $1\/3$ e $1\/2$, e l'errore relativo è circa $10^(-15)$.
  Anche quando il MEG termina senza pivotazione, conviene sempre pivotare.
]

== Fattorizzazione LU

#definizione(titolo: "fattorizzazione LU")[
  Data $A in RR^(n times n)$ non singolare, si cercano $L$ triangolare inferiore e $U$ triangolare superiore tali che $A = L U$. Le coppie possibili sono infinite: si sceglie quella con $l_(i i) = 1$ per $i = 1, dots, n$.
]

#teorema(titolo: "esistenza della LU",
  ipotesi: [$A in RR^(n times n)$ con $det(A) != 0$ e tutti i minori principali non nulli.],
  tesi: [
    Posto $U$ = la matrice triangolare superiore ottenuta alla fine del MEG e
    $ L = mat(1, , 0; , dots.down, ; m_(i k), , 1), $
    con $m_(i k)$ i moltiplicatori del MEG sotto la diagonale, si ha $L U = A$.
  ])

#algoritmo(titolo: "fattorizzazione LU senza pivotazione (lufact.m)")[
  for k = 1 : n−1 \
  #h(1.5em) for i = k+1 : n \
  #h(3em) aᵢₖ = aᵢₖ / aₖₖ #h(2em) (salvo il moltiplicatore al posto dello zero) \
  #h(3em) for j = k+1 : n \
  #h(4.5em) aᵢⱼ = aᵢⱼ − aᵢₖ aₖⱼ \
  #h(3em) end \
  #h(1.5em) end #h(2em) (b non si modifica) \
  end \
  U = triu(A); L = tril(A,−1) + eye(n)
]

*Uso:* $A bold(x) = bold(b) <=> L U bold(x) = bold(b) <=> cases(L bold(y) = bold(b) quad "(sostituzioni in avanti)", U bold(x) = bold(y) quad "(sostituzioni all'indietro)")$.

#table(columns: (1fr, 1fr), inset: 5pt,
  table.header([*MEG*], [*LU*]),
  [riduzione: $2/3 n^3 + 1/2 n^2 - 7/6 n$], [fattorizzazione: $2/3 n^3 - 1/2 n^2 - 7/6 n$],
  [$U bold(x) = tilde(bold(b))$: $n^2$], [$L bold(y) = bold(b)$: $n^2$ e $U bold(x) = bold(y)$: $n^2$],
  [*totale* $2/3 n^3 + 3/2 n^2 - 7/6 n$], [*totale* $2/3 n^3 + 3/2 n^2 - 7/6 n$],
)
Per un solo sistema i due costi coincidono.

#teorema(tipo: "Perché e quando", titolo: "LU conviene rispetto al MEG",
  ipotesi: [Si devono risolvere *due o più sistemi con la stessa matrice*: $A bold(x) = bold(b)$, $A bold(w) = bold(c)$, …],
  tesi: [
    - Con il MEG, che modifica insieme $A$ e il termine noto, si spende $(2/3 n^3 + dots) dot 2 approx 4/3 n^3$.
    - Con la LU la fattorizzazione si fa *una volta sola*, perché non dipende dal termine noto (circa $2/3 n^3$), e poi ogni sistema costa $2n^2$ (due sistemi triangolari). In totale $2/3 n^3 + 4n^2$.
  ])

=== LU con pivotazione

Per ogni $A$ non singolare si può fare la LU con pivotazione per righe. Gli scambi si memorizzano in una *matrice di permutazione* $P$ (l'identità con le righe scambiate), che parte da $P = I$.

#algoritmo(titolo: "LU con pivotazione")[
  P = I \
  for k = 1 : n−1 \
  #h(1.5em) cerco r: |aᵣₖ| = max over k ≤ i ≤ n of |aᵢₖ|; scambio riga r ↔ riga k in A e in P \
  #h(1.5em) for i = k+1 : n \
  #h(3em) aᵢₖ = aᵢₖ / aₖₖ \
  #h(3em) for j = k+1 : n: aᵢⱼ = aᵢⱼ − aᵢₖ aₖⱼ \
  #h(1.5em) end \
  end \
  U = triu(A); L = tril(A,−1) + eye(n)
]

#chiave[$ L U = P A, quad A bold(x) = bold(b) <=> P A bold(x) = P bold(b) <=> L U bold(x) = P bold(b) <=> cases(L bold(y) = P bold(b), U bold(x) = bold(y)) $]

$P$ è non singolare e *ortogonale*: $P^(-1) = P^T$. In MATLAB, con un vettore di permutazione `q`, si ha `A(q,:)` $= P A$, `A(:,q)` $= A P^T$, `A(q,q)` $= P A P^T$ e `b(q)` $= P bold(b)$.

```
[L,U,P] = lu(A);     % la lu di MATLAB pivota sempre
y = L\(P*b);         % L y = P b
x = U\y;             % U x = y
```

== Inversa e determinante tramite LU

#teorema(tipo: "Costo", titolo: [calcolo di $A^(-1)$],
  ipotesi: [$A in RR^(n times n)$ invertibile, senza struttura particolare.],
  tesi: [
    $A X = I <=> A bold(x)_j = bold(e)_j$ per $j = 1, dots, n$, con $bold(e)_j$ il $j$-esimo vettore della base canonica e $bold(x)_j$ la $j$-esima colonna di $X = A^(-1)$. Si fa la LU *una volta sola* ($approx 2/3 n^3$), poi per ogni $j$ si risolvono $L bold(y) = P bold(e)_j$ e $U bold(x)_j = bold(y)$ ($2n^2$ ciascuno). Il totale è
    #chiave[$ 2/3 n^3 + n dot 2n^2 = 8/3 n^3 $]
  ],
  corpo: [*Per calcolare $bold(x) = A^(-1) bold(b)$ non si calcola $A^(-1)$* ($8/3 n^3$): basta risolvere $A bold(x) = bold(b)$ ($2/3 n^3$).])

#teorema(tipo: "Costo", titolo: [calcolo di $det(A)$],
  ipotesi: [$A = L U$ con $l_(i i) = 1$.],
  tesi: [
    Poiché $det(B C) = det(B) det(C)$,
    $ det(A) = det(L) det(U) = 1 dot u_11 u_22 dots.h u_(n n), $
    con un costo di circa $2/3 n^3$ (contro $n!$ della regola di Laplace).
  ],
  corpo: [Con pivotazione $det(P) = plus.minus 1$ (il segno dipende dal numero di scambi).])

== Matrici simmetriche definite positive e Cholesky

#definizione(titolo: "matrice sdp")[
  $A in RR^(n times n)$ è *simmetrica definita positiva* (sdp) se
  + $A = A^T$;
  + $bold(x)^T A bold(x) > 0$ per ogni $bold(x) in RR^n$, $bold(x) != bold(0)$.
]

#teorema(tipo: "Criteri", titolo: "come riconoscere una sdp",
  ipotesi: [$A$ simmetrica.],
  tesi: [
    - *Autovalori*: se $lambda_i (A) > 0$ per ogni $i$, allora $A$ è sdp.
    - *Criterio di Sylvester*: se tutti i minori principali sono strettamente positivi, allora $A$ è sdp.
  ],
  corpo: [In MATLAB si controllano `A == A'` (o `norm(A-A')`) ed `eig(A) > 0`. In alternativa `[R,p] = chol(A)` restituisce `p = 0` se e solo se $A$ è sdp.])

#teorema(titolo: "fattorizzazione di Cholesky",
  ipotesi: [$A in RR^(n times n)$ simmetrica definita positiva.],
  tesi: [
    Esiste $R in RR^(n times n)$ triangolare superiore tale che
    #chiave[$ R^T R = A, quad "costo" approx 1/3 n^3 $]
    cioè *metà* di MEG e LU.
  ],
  corpo: [
    $A bold(x) = bold(b) <=> R^T R bold(x) = bold(b) <=> cases(R^T bold(y) = bold(b), R bold(x) = bold(y))$, due sistemi triangolari.

    *Idea dell'algoritmo:* si confrontano gli elementi di $R^T R$ con quelli di $A$, sfruttando gli zeri. Ad esempio $r_11 dot r_11 = a_11$ dà $r_11 = sqrt(a_11)$, e $r_11 r_12 = a_12$ dà $r_12 = a_12 \/ r_11$. Così si trova la prima riga di $R$, e poi via via tutti gli elementi, usando quelli già calcolati.
  ])

```
R = chol(A);    % R'*R = A
y = R'\b;       % R^T y = b
x = R\y;        % R x = y
```

== Fill-in e matrici sparse

#definizione(titolo: "matrice sparsa e fill-in")[
  $A$ è *sparsa* se il numero di elementi non nulli è piccolo rispetto al numero totale. Il *fill-in* è la comparsa, durante il MEG (o la LU), di elementi non nulli in $U$ dove l'elemento corrispondente di $A$ era nullo. *Tutti i metodi diretti trasformano $A$ in una matrice con più elementi non nulli.*
]

#esempio(titolo: "fill-in (sl_fillin_meg)")[
  $a_(i i) = i$ e prima riga e prima colonna uguali a 1, con $n = 10$: $A$ ha 28 elementi non nulli, $U$ ne ha 55 (si visualizza con `spy`). Permutando righe e colonne con `q = colperm(A)`, che sposta in fondo le righe e colonne più piene, si risolve $(P A P^T)(P bold(x)) = P bold(b)$ e $U$ ha solo 19 elementi non nulli.
  ```
  q = colperm(A); Ap = A(q,q); bp = b(q);
  xp = meg(Ap,bp); x = zeros(n,1); x(q) = xp;   % P x = xp
  ```
]

*Formato sparse in MATLAB.* Si memorizzano solo gli elementi non nulli: si risparmiano memoria (per `west0479`, $479 times 479$, 34 kB contro 1.8 MB) e tempo nei prodotti matrice-vettore.
#table(columns: (auto, 1fr), inset: 4pt, stroke: 0.4pt + luma(180),
  [`A = sparse(n)`, `speye(n)`], [matrice nulla o identità in formato sparso],
  [`A = spdiags([e,2*e,-3*e],[-4,0,10],n,n)`], [matrice per diagonali (diagonale 0 = principale, positive sopra, negative sotto), con `e = ones(n,1)` colonna],
  [`sparse(A)`, `full(A)`], [conversione da full a sparse e viceversa],
  [`spy(A)`, `nnz(A)`], [pattern e numero di elementi non nulli],
  [non ammessi su sparse], [`cond(A)`, `norm(A)` (2-norma), `eig(A)` (fino a R2021)],
)

== Domande di teoria possibili

#domanda[
  - Metodo di eliminazione di Gauss: algoritmo, costo computazionale, condizioni di terminazione (minori principali), pivotazione per righe e perché limita la propagazione degli errori.
  - Fattorizzazione LU: definizione, teorema di esistenza, algoritmo, uso per risolvere $A bold(x) = bold(b)$. *Perché e quando conviene rispetto al MEG?* LU con pivotazione ($L U = P A$).
  - Costo delle sostituzioni in avanti e all'indietro ($n^2$), da ricavare.
  - Calcolo di $A^(-1)$ e di $det(A)$ con la LU, con i costi. Perché non si calcola $A^(-1)$ per risolvere un sistema?
  - Matrici sdp: definizione e criteri. Fattorizzazione di Cholesky: enunciato, costo, uso.
  - Fill-in: cos'è e come si riduce.
]
