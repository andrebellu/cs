#import "../ambienti.typ": *

= Sistemi di equazioni non lineari

== Il problema

#definizione(titolo: "sistema non lineare")[
  Dati $n$ funzioni $f_i : RR^n -> RR$, si cerca $bold(alpha) in RR^n$ tale che
  $ bold(F)(bold(x)) = bold(0), quad bold(F)(bold(x)) = mat(f_1 (x_1, dots, x_n); dots.v; f_n (x_1, dots, x_n)), quad bold(0) = mat(0; dots.v; 0). $
]

#esempio(titolo: "il sistema di riferimento (essisnl)")[
  $ cases(x^2 - y^2 = 1, x^2 + y^2 - 2x = 3) quad <=> quad cases(f_1 (x_1, x_2) = x_1^2 - x_2^2 - 1 = 0, f_2 (x_1, x_2) = x_1^2 + x_2^2 - 2x_1 - 3 = 0) $
  Ogni equazione è una superficie $z = f_i (x_1, x_2)$. Le radici sono le intersezioni delle *curve di livello a quota zero* (un'iperbole e una circonferenza): due radici semplici e una doppia (dove le curve sono tangenti), quattro contando la molteplicità.
]

*Localizzazione grafica (passo obbligato).* Si disegnano le superfici e le curve di livello a quota $0$:
```
[x1,x2] = meshgrid(-3:.1:3);
z1 = f1(x1,x2);  z2 = f2(x1,x2);
meshc(x1,x2,z1)                          % superficie + curve di livello
contour(x1,x2,z1,[0 0],'b'); hold on
contour(x1,x2,z2,[0 0],'r')              % radici = intersezioni
```

== Il metodo di Newton per sistemi

#definizione(titolo: "matrice Jacobiana")[
  Per $bold(F) in C^1$, la *matrice Jacobiana* $J_F (bold(x)) in RR^(n times n)$ ha componenti
  $ (J_F (bold(x)))_(i j) = (partial f_i) / (partial x_j) (bold(x)), $
  cioè la riga $i$ contiene il gradiente di $f_i$. Per essisnl:
  $ J_F (x_1, x_2) = mat(2x_1, -2x_2; 2x_1 - 2, 2x_2). $
]

Il passo da 1D a $n$D sostituisce $f'$ con $J_F$, e la divisione con l'inversa:
#chiave[
  $ bold(x)^((0)) "dato", quad bold(x)^((k+1)) = bold(x)^((k)) - (J_F (bold(x)^((k))))^(-1) bold(F)(bold(x)^((k))), quad k >= 0 $
]

#nota(titolo: "non si calcola mai l'inversa")[
  Si pone $bold(y) = bold(x)^((k+1)) - bold(x)^((k))$, $A = J_F (bold(x)^((k)))$ e $bold(b) = -bold(F)(bold(x)^((k)))$. Ogni iterazione richiede di
  + risolvere il *sistema lineare* $A bold(y) = bold(b)$ ($A$ matrice $n times n$, $bold(b)$ e $bold(y)$ vettori colonna), in MATLAB `y = A\b`;
  + aggiornare $bold(x)^((k+1)) = bold(x)^((k)) + bold(y)$.
  Risolvere il sistema costa meno che calcolare $A^(-1)$ e moltiplicarla per $bold(b)$.
]

#algoritmo(titolo: "Newton per sistemi (newtonsys.m)")[
  Input: F (function handle vettoriale colonna), JF (function handle della Jacobiana), x0 (colonna), tol, kmax \
  Output: z, k, res, ERR \
  k = 0; err = tol + 1; ERR = [ ] \
  while k < kmax & err >= tol \
  #h(1.5em) A = JF(x0); b = -F(x0) \
  #h(1.5em) y = A \\ b #h(2em) (risolvo il sistema lineare) \
  #h(1.5em) xnew = x0 + y \
  #h(1.5em) err = ‖y‖₂ = ‖xnew − x0‖₂; ERR = [ERR; err] \
  #h(1.5em) k = k+1; x0 = xnew \
  end \
  z = x0; res = ‖F(z)‖
]
Il test d'arresto è sull'*incremento* misurato con la norma euclidea $norm(bold(v))_2 = sqrt(sum_(i=1)^n v_i^2)$ (`norm(y)`). Il residuo si misura con $norm(dot)_2$ nella versione degli appunti, con $norm(dot)_oo = max_i |v_i|$ (`norm(f(z),inf)`) in `newtonsys.m`.

#teorema(titolo: "convergenza di Newton per sistemi",
  ipotesi: [
    - $B subset RR^n$ aperto *convesso* (per ogni $bold(x), bold(y) in B$ il segmento che li congiunge è contenuto in $B$);
    - $bold(F) in C^1(B)$, ed esiste $bold(alpha) in B$ con $bold(F)(bold(alpha)) = bold(0)$;
    - esiste una palla $B_r (bold(alpha))$ tale che $J_F (bold(x))$ è invertibile per ogni $bold(x) in B_r (bold(alpha))$.
  ],
  tesi: [
    Per ogni $bold(x)^((0)) in B_r (bold(alpha))$ sufficientemente vicino ad $bold(alpha)$, la successione di Newton converge ad $bold(alpha)$. Se inoltre tutte le derivate parziali seconde di $bold(F)$ sono continue:
    - se $bold(alpha)$ è radice *semplice*, la convergenza è di *ordine 2*;
    - se $bold(alpha)$ è radice *multipla*, la convergenza è di *ordine 1*.
  ],
  corpo: [La convergenza è *locale*: $bold(x)^((0))$ va scelto vicino alla radice voluta, ed è per questo che si localizzano prima le radici con un grafico.])

#nota(titolo: "costo di un'iterazione")[
  Ogni iterazione richiede di valutare $bold(F)$ ($n$ funzioni), valutare $J_F$ ($n^2$ derivate parziali) e risolvere un sistema lineare $n times n$, che è la parte dominante per $n$ grande (con il MEG l'ordine è $n^3$, vedi capitolo 4). Il calcolo della Jacobiana a mano e il suo costo sono le motivazioni di Broyden.
]

#esempio(titolo: "essisnl, risultati")[
  Con tolleranza $10^(-8)$:
  - $bold(x)^((0)) = (1, 1)$: converge a $(2, sqrt(3))$, radice semplice, con convergenza quadratica;
  - $bold(x)^((0)) = (2, -1)$: converge a $(2, -sqrt(3))$, radice semplice, con convergenza quadratica;
  - $bold(x)^((0)) = (-2, -2)$: converge a $(-1, 0)$, radice doppia (punto di tangenza), con convergenza *lineare* e molte più iterazioni.
  Nel grafico `semilogy` degli errori la curva lineare è una retta, le altre sono archi di parabola.
]

== Il metodo di Broyden

In $RR^n$ il metodo delle secanti ammette molte estensioni; una è il *metodo di Broyden*. Non usa $J_F$, ma la approssima con una matrice $B_k$ aggiornata a ogni passo.

#algoritmo(titolo: "Broyden (broyden.m)")[
  dati x⁽⁰⁾ e B₀ non singolare (scelta comune: B₀ = I) \
  per k = 0, 1, ... finché ‖s‖₂ ≥ tol e k < kmax: \
  #h(1.5em) risolvo Bₖ s = −F(x⁽ᵏ⁾) \
  #h(1.5em) x⁽ᵏ⁺¹⁾ = x⁽ᵏ⁾ + s \
  #h(1.5em) Bₖ₊₁ = Bₖ + F(x⁽ᵏ⁺¹⁾) sᵀ / (sᵀ s)
]

#chiave[
  $ B_(k+1) = B_k + (bold(F)(bold(x)^((k+1))) bold(s)^T) / (bold(s)^T bold(s)), quad bold(s) = bold(x)^((k+1)) - bold(x)^((k)) $
]

- Chiamata: `[z,k,res,ERR] = broyden(fun, B0, x0, tol, kmax, pflag)`. `ERR(k)` è $norm(bold(x)^((k+1)) - bold(x)^((k)))_2$ e `res` è $norm(bold(F)(bold(z)))_2$. I valori di default sono `tol = 1e-8` e `kmax = 50`.
- *Ordine di convergenza* $1 < p < 2$ (per radici semplici), come le secanti in 1D.
- Come Newton, la convergenza è *locale*: $bold(x)^((0))$ deve essere sufficientemente vicino alla soluzione.

#esempio(titolo: "geolocalizzazione GNSS")[
  Quattro satelliti a distanza $r_S = 42168$ km mandano coordinate sferiche $(theta, phi, r)$ e istanti di invio $t_S$; il ricevitore registra gli istanti di ricezione $t_R$. Con $c = 299792$ km/s e un errore di sincronizzazione incognito $delta$, le incognite $(x_R, y_R, z_R, delta)$ risolvono
  $ sqrt((x_(S_i) - x_R)^2 + (y_(S_i) - y_R)^2 + (z_(S_i) - z_R)^2) = c(t_(R_i) - t_(S_i)) + c delta, quad i = 1, dots, 4. $
  Le coordinate cartesiane si ottengono con $x = r sin theta cos phi$, $y = r sin theta sin phi$ e $z = r cos theta$ ($theta$ colatitudine, $phi$ longitudine). Si risolve con Broyden (tolleranza $10^(-9)$, kmax $= 100$), prendendo come $bold(x)^((0))$ la proiezione di un satellite sulla Terra ($r_T = 6371$ km). Con alcuni satelliti si converge, con altri no: la convergenza è locale.
]

== Domande di teoria possibili

#domanda[
  - *Metodo di Newton per sistemi*: formulazione, come si ricava a partire dal caso scalare, algoritmo (perché si risolve $A bold(y) = bold(b)$ invece di invertire $J_F$), teorema di convergenza, test d'arresto e costo per iterazione. È tra le domande d'esempio di `modalita_esame.txt`.
  - Cos'è la matrice Jacobiana e come si costruisce.
  - Metodo di Broyden: idea, formula di aggiornamento, ordine di convergenza, confronto con Newton.
  - Perché serve localizzare le radici prima di applicare Newton? Come si fa in MATLAB per $n = 2$?
]
