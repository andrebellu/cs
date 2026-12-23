#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#let must = text(fill: rgb("#c58b00"), size: 13pt)[★★★]
#let opt = text(fill: luma(140), size: 13pt)[★★]

#align(center)[
  #text(size: 18pt, weight: "bold")[Esercizi — martedì 22 dicembre]
  #v(0.2em)
  Metodi iterativi: gradiente, gradiente coniugato, Bi-CGStab
]

#nota(titolo: "prima di iniziare (5 min)")[
  - Copia in `utilities/` da `Settimana7.zip`: `gradiente.m`, `gradiente_coniugato.m`, `bcgstab.m`. Tutte hanno la firma `[x, res, k, resv] = metodo(A, b, x0, tol, kmax)`.
  - `res` è il residuo normalizzato $norm(bold(b) - A bold(x))\/norm(bold(b))$ finale, `resv` la sua storia (residuo iniziale compreso), `k` il numero di iterazioni.
  - Il grafico della storia di convergenza: `semilogy((0:k)', resv)`. `resv` ha `k+1` elementi.
  - Per avere risultati confrontabili con le soluzioni usa `x0 = zeros(n,1)`. Il laboratorio usa `rand`: con gradiente e GC il numero di iterazioni non cambia, ma la soluzione differisce nelle ultime cifre.
]

#nota(titolo: "la teoria minima che ti serve oggi")[
  - Gradiente e GC funzionano per $A$ *simmetrica definita positiva* (sdp). Convergono per *ogni* $bold(x)^((0))$.
  - *Gradiente*: il numero di iterazioni cresce come $K(A)$. Fattore di riduzione $(K - 1)\/(K + 1)$.
  - *GC*: converge in al più $n$ iterazioni (aritmetica esatta), e il numero di iterazioni cresce come $sqrt(K(A))$.
  - Entrambi costano *un prodotto matrice-vettore* per iterazione. Bi-CGStab ne costa due, ma funziona anche per $A$ non sdp.
]

#table(columns: (auto, auto, 1fr, auto), inset: 5pt, stroke: 0.4pt + luma(180),
  table.header([], [*Es.*], [*Contenuto*], [*Tempo*]),
  must, [1], [Gradiente sulla matrice 5×5 sdp], [30 min],
  must, [2], [GC sulla stessa matrice: confronto delle storie di convergenza], [20 min],
  must, [3], [Dipendenza da $K(A)$: tridiagonale con `spdiags`, $n$ crescente], [45 min],
  opt, [4], [Matrice non simmetrica: gradiente, GC e Bi-CGStab], [25 min],
  opt, [5], [Il sistema $2 times 2$ dello zig-zag (78 contro 2 iterazioni)], [15 min],
  opt, [6], [Stile tema d'esame: sdp, inversa con Cholesky, $K(A)$ e stima dell'errore], [30 min],
)

= #must Esercizio 1 — Metodo del gradiente

$ A = mat(6, 1, -2, 2, 1; 1, 3, 1, -2, 0; -2, 1, 4, -1, -1; 2, -2, -1, 4, 2; 1, 0, -1, 2, 3), quad bold(b) = mat(15; 2; 3; 21; 21). $
È la matrice sdp dell'esercizio di Cholesky di ieri, con soluzione esatta $bold(x) = (1, 2, 3, 4, 5)^T$.
+ Risolvi con `gradiente`, con `x0 = zeros(5,1)`, `tol = 1e-12` e `kmax = 500`. Stampa `k`, `res` e l'errore relativo rispetto a `xex = (1:5)'`.
+ Il test d'arresto è stato soddisfatto? Come lo capisci dall'output?
+ Ripeti con `kmax = 5000`. Quante iterazioni servono davvero?
+ Disegna `resv` con `semilogy`. Che forma ha la curva, e cosa ti dice?

_Indizio:_ se `k == kmax` il metodo si è fermato per il limite di iterazioni, non per la tolleranza: `res` sarà ancora sopra `tol`.

= #must Esercizio 2 — Gradiente coniugato e confronto

Stessa matrice e stessi dati.
+ Risolvi con `gradiente_coniugato`. Quante iterazioni? Confronta il numero con la dimensione $n = 5$.
+ Disegna sullo *stesso* grafico `semilogy` le storie di convergenza del gradiente (quello con `kmax = 5000`) e del GC, con legenda.
+ Calcola `cond(A)`. Con questo valore, quale dei due metodi dovrebbe soffrire di più? È coerente con quello che vedi?

= #must Esercizio 3 — Quanto conta $K(A)$

La tridiagonale $n times n$ con 2 sulla diagonale e $-1$ sopra e sotto ha un $K(A)$ che cresce come $n^2$.
+ Con un ciclo su `n = [25 50 100 200]`, costruisci `A` con `spdiags` (come ieri), `b = ones(n,1)` e `x0 = zeros(n,1)`. Usa `tol = 1e-8` e `kmax = 200000`.
+ Per ogni `n` salva in vettori: `cond(full(A))`, il numero di iterazioni del gradiente e quello del GC.
+ Stampa una tabella con `fprintf`: `n`, $K(A)$, $sqrt(K(A))$, iterazioni del gradiente, iterazioni del GC.
+ Calcola i rapporti `kgrad./KA` e `kgc./sqrt(KA)`. Come si comportano al crescere di `n`? Cosa conferma?

_Indizio:_ `cond` non accetta matrici sparse: usa `cond(full(A))`. Le function del corso accettano `A` sparsa, e il prodotto `A*d` è proprio dove il formato sparse fa risparmiare.

= #opt Esercizio 4 — Matrice non sdp

$ A = mat(6, 1, -2, 2, 1; 0, -3, 3, -2, 1; 2, 0.5, 5, -1, -2; 0, 1, 2, -3, 2; 0.5, -1, 1, 0.4, 2), quad bold(b) = mat(15; 0; 4; 6; 13.1). $
+ $A$ è simmetrica? Allora cosa garantisce la teoria per gradiente e GC?
+ Risolvi con `gradiente`, `gradiente_coniugato` e `bcgstab` (con `tol = 1e-12` e `kmax = 500`). Stampa `k` e `res` di ciascuno.
+ Le tre storie di convergenza su un unico `semilogy`. Commenta.
+ Guarda bene `res` di gradiente e GC: cosa contiene? Perché il ciclo si è fermato prima di `kmax`?

_Indizio:_ ripensa alla trappola 3 delle note di laboratorio.

= #opt Esercizio 5 — Lo zig-zag del gradiente

$A = mat(10, 6; 6, 6)$, $bold(b) = (11, 2)^T$, `x0 = [-40; 50]`, `tol = 1e-10`, `kmax = 100`.
+ Risolvi con gradiente e GC. Quante iterazioni per ciascuno?
+ $K(A)$ è piccolo: perché allora il gradiente impiega così tanto per un sistema $2 times 2$?
+ (Facoltativo) In `Settimana7.zip` ci sono `gradiente_iso.m` e `gc_iso.m`, che disegnano anche il percorso delle iterate sulle isolinee. Lanciali e guarda la differenza.

= #opt Esercizio 6 — Stile tema d'esame

$ A = mat(10^5, 5, 2, 1; 5, 10, -4, 0; 2, -4, 8, -1; 1, 0, -1, 2). $
+ Verifica che $A$ sia simmetrica e definita positiva (con gli autovalori).
+ Calcola $A^(-1)$ colonna per colonna con la fattorizzazione di Cholesky: `R = chol(A)` una volta, poi per ogni `j` risolvi con la colonna $j$ dell'identità, usando `R'\` e `R\`.
+ Confronta con `inv(A)`: calcola `norm(A1 - inv(A))`. Sono uguali? Fino a che precisione?
+ Calcola `KA = cond(A)` e la stima dell'errore relativo `KA*eps/2`. Commenta il valore di $K(A)$: da cosa dipende così grande?

#pagebreak()

#align(center, text(size: 16pt, weight: "bold")[Soluzioni])

== Esercizio 1
- Con `kmax = 500`: `k = 500` e `res` $approx 8.2 dot 10^(-6)$, quindi il test *non* è soddisfatto: il metodo si è fermato per il limite di iterazioni. Lo capisci da `k == kmax` e da `res > tol`.
- Con `kmax = 5000`: `k = 2095` iterazioni, `res` $approx 9.95 dot 10^(-13)$, errore relativo $approx 10^(-11)$.
- Grafico: una *retta* in `semilogy` (dopo un breve tratto iniziale), quindi convergenza lineare con fattore costante. La pendenza è piccola perché $K(A) approx 206$, quindi $(K - 1)\/(K + 1) approx 0.99$: si guadagna pochissimo a ogni passo.

== Esercizio 2
- GC: *5 iterazioni* $= n$, con `res` $approx 5 dot 10^(-14)$ ed errore relativo $approx 2.5 dot 10^(-14)$. In aritmetica esatta il GC termina in al più $n$ passi, e qui lo fa davvero.
- `cond(A)` $approx 205.6$. Il gradiente dipende da $K approx 206$, il GC da $sqrt(K) approx 14$; in più il GC ha il limite di $n = 5$ passi. Il confronto è netto: 2095 iterazioni contro 5, allo stesso costo per iterazione.

== Esercizio 3
#table(columns: 5, inset: 4pt, align: center,
  table.header([$n$], [$K(A)$], [$sqrt(K(A))$], [it. gradiente], [it. GC]),
  [25], [273], [16.5], [2524], [13],
  [50], [1054], [32.5], [9762], [25],
  [100], [4134], [64.3], [38446], [50],
  [200], [16373], [128.0], [152562], [100],
)
- `kgrad./KA` $approx 9.2$–$9.3$, *costante*: le iterazioni del gradiente crescono come $K(A)$. Raddoppiando $n$, $K$ quadruplica e anche le iterazioni.
- `kgc./sqrt(KA)` $approx 0.78$, *costante*: le iterazioni del GC crescono come $sqrt(K(A))$. Raddoppiando $n$ si raddoppiano.
- Con $n = 200$ il gradiente impiega circa 1500 volte più iterazioni del GC. Il GC qui converge in $n\/2$ passi, sotto il limite teorico $n$: il termine noto `ones` è simmetrico rispetto al centro e il problema "vede" solo metà delle direzioni.

== Esercizio 4
- $A$ *non è simmetrica*, quindi non è sdp: per gradiente e GC non c'è nessuna garanzia di convergenza.
- Gradiente e GC *divergono*: i residui crescono (gradiente circa $1.5 dot 10^7$ dopo 10 iterazioni; GC circa $3 dot 10^5$ dopo 20) fino a `Inf` e poi `NaN`. A quel punto `res > tol` è falso con `res = NaN`, e il ciclo si ferma senza errori (gradiente dopo circa 297 iterazioni, GC dopo circa 44): *trappola 3*. Se stampi `res` vedi `NaN`.
- Bi-CGStab converge in *5 iterazioni* ($<= n$) alla soluzione $(1, 2, 3, 4, 5)^T$.

== Esercizio 5
- Gradiente: *78 iterazioni*. GC: *2 iterazioni* ($= n$). La soluzione è $(2.25, -1.91667)^T$.
- $K(A) approx 8.5$ è piccolo, ma il fattore $(K - 1)\/(K + 1) approx 0.79$ va moltiplicato per sé stesso molte volte per scendere da $10^0$ a $10^(-10)$: circa $10 \/ |log_10 0.79| approx 98$ passi nel caso peggiore. Geometricamente due direzioni consecutive del gradiente sono ortogonali, e le iterate fanno zig-zag tra le ellissi. Le direzioni del GC sono $A$-coniugate, e in 2D bastano due passi.

== Esercizio 6
- Simmetrica; autovalori $1.77$, $5.08$, $13.16$, $10^5$, tutti positivi: sdp.
- `norm(A1 - inv(A))` $approx 10^(-16)$: non identiche bit per bit (`A1 == inv(A)` è falso), ma uguali fino alla precisione di macchina.
- `cond(A)` $approx 5.66 dot 10^4$, stima `KA*eps/2` $approx 6.3 dot 10^(-12)$: si perdono circa 4–5 cifre. $K(A)$ è grande perché $a_11 = 10^5$ è molto più grande degli altri elementi: $lambda_max approx 10^5$ e $lambda_min approx 1.77$, e per una sdp $K_2 (A) = lambda_max \/ lambda_min$.
