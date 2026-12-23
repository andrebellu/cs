#import "../ambienti.typ": *

= Sistemi lineari: metodi iterativi

Un metodo iterativo costruisce una successione $bold(x)^((k))$ con $lim_(k -> oo) bold(x)^((k)) = bold(x)$, soluzione di $A bold(x) = bold(b)$, e si ferma con un test d'arresto. Non modifica $A$: la usa solo in *prodotti matrice-vettore*. Per questo conviene quando $A$ è grande e sparsa, dove un metodo diretto soffrirebbe di fill-in.

I metodi *di tipo gradiente* costruiscono
#chiave[$ bold(x)^((k+1)) = bold(x)^((k)) + alpha_k bold(d)^((k)), quad k >= 0, $]
dove $bold(d)^((k)) in RR^n$ è la *direzione di discesa* e $alpha_k in RR$ il *passo* lungo quella direzione. Il metodo è definito da come si scelgono $bold(d)^((k))$ e $alpha_k$.

== Il sistema come problema di minimo

#definizione(titolo: "forma quadratica associata")[
  Per $A in RR^(n times n)$ sdp e $bold(b) in RR^n$, si definisce $Phi : RR^n -> RR$
  $ Phi(bold(x)) = 1/2 bold(x)^T A bold(x) - bold(x)^T bold(b). $
  Per $n = 2$, $Phi(bold(x)) = 1/2 (a_11 x_1^2 + 2 a_12 x_1 x_2 + a_22 x_2^2) - x_1 b_1 - x_2 b_2$ è un *paraboloide* (rivolto verso l'alto, perché $A$ è sdp), le cui isolinee sono ellissi.
]

#teorema(tipo: "Proprietà", titolo: "minimo del paraboloide = soluzione del sistema",
  ipotesi: [$A$ sdp.],
  tesi: [
    $ nabla Phi(bold(x)) = A bold(x) - bold(b), quad "quindi" quad nabla Phi(bold(x)) = bold(0) <=> A bold(x) = bold(b). $
    *Il punto di minimo del paraboloide è la soluzione di $A bold(x) = bold(b)$.*
  ],
  corpo: [Il gradiente $nabla Phi(bold(x)) = (partial Phi \/ partial x_1, dots, partial Phi \/ partial x_n)^T$ punta nella direzione di massima crescita di $Phi$ a partire da $bold(x)$, ed è nullo nel vertice.])

#definizione(titolo: "residuo e direzione di discesa")[
  - *Residuo* al passo $k$: $bold(r)^((k)) = bold(b) - A bold(x)^((k)) = -nabla Phi(bold(x)^((k)))$. Se $bold(x)^((k)) = bold(x)$, il residuo è nullo.
  - $bold(d)^((k))$ è una *direzione di discesa* per $Phi$ se $(nabla Phi(bold(x)^((k))))^T bold(d)^((k)) < 0$ quando $nabla Phi(bold(x)^((k))) != bold(0)$, e $bold(d)^((k)) = bold(0)$ quando $nabla Phi(bold(x)^((k))) = bold(0)$. Geometricamente, forma un angolo ottuso con il gradiente.
]

== Metodo del gradiente

*Direzione:* quella di massima discesa, $bold(d)^((k)) = -nabla Phi(bold(x)^((k))) = bold(r)^((k))$. È una direzione di discesa perché $(bold(d)^((k)))^T nabla Phi(bold(x)^((k))) = -norm(nabla Phi(bold(x)^((k))))^2 < 0$.

*Passo:* si sceglie $alpha_k$ che minimizza $Phi$ lungo la retta, $Phi(bold(x)^((k)) + alpha_k bold(d)^((k))) = min_(alpha in RR) Phi(bold(x)^((k)) + alpha bold(d)^((k)))$. La funzione $phi(alpha) = Phi(bold(x)^((k)) + alpha bold(d)^((k)))$ è una parabola con concavità verso l'alto: il minimo è il vertice, cioè la radice di $phi'(alpha) = 0$:
#chiave[$ alpha_k = ((bold(d)^((k)))^T bold(r)^((k))) / ((bold(d)^((k)))^T A bold(d)^((k))) $]

*Aggiornamento del residuo senza un secondo prodotto:* $bold(r)^((k+1)) = bold(b) - A bold(x)^((k+1)) = bold(b) - A bold(x)^((k)) - alpha_k A bold(d)^((k)) = bold(r)^((k)) - alpha_k A bold(d)^((k))$. Il prodotto $bold(v) = A bold(d)^((k))$ si calcola una volta e si riusa.

#algoritmo(titolo: "gradiente (gradiente.m)")[
  Input: A (sdp), b, x0, tol, kmax #h(1em) Output: x, res, k, resv \
  x = x0; r = b − A x; d = r; k = 0; res = ‖r‖/‖b‖; resv = [res] \
  while k < kmax & res > tol \
  #h(1.5em) v = A d #h(2em) (l'unico prodotto matrice-vettore) \
  #h(1.5em) α = (dᵀ r)/(dᵀ v) \
  #h(1.5em) x = x + α d \
  #h(1.5em) r = r − α v \
  #h(1.5em) d = r \
  #h(1.5em) res = ‖r‖/‖b‖; resv = [resv; res]; k = k+1 \
  end
]

- *Test d'arresto:* residuo normalizzato $norm(bold(r)^((k)))_2 \/ norm(bold(b))_2 < "tol"$. `resv` contiene la storia di convergenza, da disegnare con `semilogy`.
- *Costo:* un prodotto matrice-vettore per iterazione, cioè $approx n^2$ operazioni per una matrice piena (proporzionale ai nnz per una sparsa). Il costo totale è circa (numero di iterazioni) $times n^2$.

#teorema(titolo: "convergenza del gradiente",
  ipotesi: [$A in RR^(n times n)$ sdp, $bold(b) in RR^n$.],
  tesi: [
    Per ogni $bold(x)^((0)) in RR^n$ il metodo del gradiente converge alla soluzione $bold(x)$ di $A bold(x) = bold(b)$, e
    #chiave[$ norm(bold(x) - bold(x)^((k)))_A <= ((K(A) - 1) / (K(A) + 1))^k norm(bold(x) - bold(x)^((0)))_A quad forall k >= 1, $]
    dove $norm(bold(v))_A = sqrt(bold(v)^T A bold(v))$ (una norma, perché $A$ è sdp).
  ],
  corpo: [
    Con $rho = (K(A) - 1)\/(K(A) + 1)$ si ha $0 <= rho < 1$. Più $rho$ è piccolo, cioè più $K(A)$ è vicino a 1 (invece che a 100 o a 1000), più la convergenza è veloce. Se $K(A)$ cresce, $rho -> 1$ e la velocità del metodo crolla. Convergenza *globale*: vale per ogni $bold(x)^((0))$, a differenza di Newton.
  ])

#nota(titolo: "il limite del gradiente")[
  Due residui consecutivi sono ortogonali, $bold(r)^((k+1)) perp bold(r)^((k))$ (e quindi $bold(d)^((k+1)) perp bold(d)^((k))$), ma $bold(r)^((k+1))$ non è ortogonale a *tutti* i residui precedenti. Il percorso procede a zig-zag tra le isolinee e può richiedere molte iterazioni.

  _Esempio (gradiente_iso):_ $A = mat(10, 6; 6, 6)$, $bold(b) = (11, 2)^T$, $bold(x)^((0)) = (-40, 50)^T$, tolleranza $10^(-10)$: *78 iterazioni* per un sistema $2 times 2$.
]

== Metodo del gradiente coniugato (GC)

Stessa forma $bold(x)^((k+1)) = bold(x)^((k)) + alpha_k bold(d)^((k))$, stesso passo $alpha_k$ del gradiente. Cambia *solo la direzione*:
#chiave[$ bold(d)^((0)) = bold(r)^((0)), quad bold(d)^((k+1)) = bold(r)^((k+1)) - beta_k bold(d)^((k)), quad beta_k = ((A bold(d)^((k)))^T bold(r)^((k+1))) / ((bold(d)^((k)))^T A bold(d)^((k))) $]
Se fosse $beta_k = 0$ si ritroverebbe il gradiente.

#algoritmo(titolo: "gradiente coniugato (gradiente_coniugato.m)")[
  x = x0; r = b − A x; d = r; k = 0; res = ‖r‖/‖b‖; resv = [res] \
  while k < kmax & res > tol \
  #h(1.5em) v = A d \
  #h(1.5em) α = (dᵀ r)/(dᵀ v) \
  #h(1.5em) x = x + α d \
  #h(1.5em) r = r − α v \
  #h(1.5em) β = (vᵀ r)/(dᵀ v) #h(2em) (con il nuovo r) \
  #h(1.5em) d = r − β d \
  #h(1.5em) res = ‖r‖/‖b‖; resv = [resv; res]; k = k+1 \
  end
]
Il costo per iterazione è lo stesso del gradiente: un solo prodotto matrice-vettore.

#teorema(tipo: "Proprietà", titolo: "perché il GC è migliore",
  ipotesi: [$A$ sdp, direzioni costruite come sopra.],
  tesi: [
    Per ogni $k >= 0$:
    + $(bold(d)^((k+1)))^T A bold(d)^((j)) = 0$ per $j = 0, dots, k$: le direzioni sono *$A$-coniugate*. Poiché $A$ è non singolare, ${bold(d)^((0)), dots, bold(d)^((n-1))}$ è una *base* di $RR^n$.
    + $(bold(r)^((k+1)))^T bold(d)^((j)) = 0$ per $j = 0, dots, k$: il residuo è ortogonale a *tutte* le direzioni già calcolate.
  ],
  corpo: [Per $k = n - 1$, $bold(r)^((n))$ è ortogonale a tutti i vettori di una base di $RR^n$, quindi $bold(r)^((n)) = bold(b) - A bold(x)^((n)) = bold(0)$: $bold(x)^((n))$ è la soluzione esatta.])

#teorema(titolo: "convergenza del gradiente coniugato",
  ipotesi: [$A in RR^(n times n)$ sdp, $bold(b) in RR^n$.],
  tesi: [
    Per ogni $bold(x)^((0)) in RR^n$ il GC converge alla soluzione di $A bold(x) = bold(b)$ *al più in $n$ iterazioni*, in assenza di errori di arrotondamento. Inoltre, per ogni $k >= 1$,
    #chiave[$ norm(bold(x) - bold(x)^((k)))_A <= (2 c^k) / (1 + c^(2k)) norm(bold(x) - bold(x)^((0)))_A, quad c = (sqrt(K(A)) - 1) / (sqrt(K(A)) + 1). $]
  ],
  corpo: [
    - Conta $sqrt(K(A))$ al posto di $K(A)$: sperimentalmente, fissata la tolleranza, il numero di iterazioni è proporzionale a $sqrt(K(A))$.
    - Se $K(A) >> 1$, in aritmetica di macchina il GC può richiedere *più* di $n$ iterazioni.
    - Poiché in aritmetica esatta termina in un numero finito di passi, il GC è di fatto un *metodo diretto*. Lo si usa però come metodo iterativo quando $n$ è molto grande, fermandolo con il test sul residuo.
  ])

#esempio(titolo: "gc_iso, stesso sistema di gradiente_iso")[
  $A = mat(10, 6; 6, 6)$, $bold(b) = (11, 2)^T$, $bold(x)^((0)) = (-40, 50)^T$: il GC converge in *2 iterazioni* ($= n$), contro le 78 del gradiente. Le direzioni non sono ortogonali, ma $A$-coniugate.
]

== Matrici non sdp: Bi-CGStab

Per $A$ non singolare generica, il gradiente e il GC *non hanno garanzia di convergenza*: possono convergere per particolari $bold(x)^((0))$, ma non per ogni scelta. Si usano generalizzazioni del GC (metodi di Krylov): *GMRES* (Generalized Minimal Residual) e *Bi-CGStab* (Bi-Conjugate Gradient Stabilized).
- Bi-CGStab richiede *2* prodotti matrice-vettore per iterazione (il GC ne richiede 1). Applicato a una matrice sdp, si ritrova il GC.
- Chiamata: `[x,res,iter,resv] = bcgstab(A,b,x0,tol,kmax)`.
- _Esempio (esercizio_iter1):_ una matrice $5 times 5$ non simmetrica, con tolleranza $10^(-12)$: gradiente e GC non convergono (i residui crescono invece di calare), Bi-CGStab converge in 5 iterazioni.

== Confronto e scelta

#table(columns: (auto, 1fr, 1fr, 1fr), inset: 5pt,
  table.header([], [*Gradiente*], [*Gradiente coniugato*], [*Bi-CGStab*]),
  [Condizioni], [$A$ sdp], [$A$ sdp], [$A$ non singolare],
  [Convergenza], [per ogni $bold(x)^((0))$; fattore $(K-1)\/(K+1)$], [al più $n$ iterazioni (aritmetica esatta); fattore con $sqrt(K)$], [non garantita in generale; qui in $<= n$ iterazioni],
  [Iterazioni], [crescono come $K(A)$], [crescono come $sqrt(K(A))$], [—],
  [Costo per iterazione], [1 prodotto $A bold(d)$ ($approx n^2$ pieno)], [1 prodotto $A bold(d)$], [2 prodotti],
)

*Diretti o iterativi?* Per $A$ piena e $n$ moderato si usa un metodo diretto (LU, Cholesky, `\`), che costa $O(n^3)$ una volta e fornisce l'errore $approx C epsilon_M$. Per $A$ grande e sparsa conviene un iterativo: usa $A$ solo nei prodotti (circa nnz operazioni l'uno), non crea fill-in, e si ferma alla tolleranza voluta. L'errore finale è $approx C epsilon_M + epsilon$.

Le function del corso `gradiente`, `gradiente_coniugato` e `bcgstab` hanno tutte la firma `[x, res, k, resv] = metodo(A, b, x0, tol, kmax)`. La storia di convergenza si disegna con `semilogy((0:k)', resv)`, perché `resv` contiene anche il residuo iniziale.

== Domande di teoria possibili

#domanda[
  - Metodi di tipo gradiente: idea, legame tra $A bold(x) = bold(b)$ e il minimo di $Phi(bold(x)) = 1/2 bold(x)^T A bold(x) - bold(x)^T bold(b)$, definizione di direzione di discesa.
  - *Metodo del gradiente:* scelta di $bold(d)^((k))$ e di $alpha_k$ (ricavare $alpha_k$), algoritmo, costo per iterazione, teorema di convergenza in funzione di $K(A)$, limiti.
  - *Gradiente coniugato:* differenza con il gradiente, proprietà delle direzioni ($A$-coniugate, residuo ortogonale), perché termina in al più $n$ passi, teorema di convergenza, perché conviene.
  - Cosa fare se $A$ non è sdp? Quando conviene un metodo iterativo rispetto a uno diretto?
]
