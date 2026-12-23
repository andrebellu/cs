#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#align(center)[
  #text(size: 18pt, weight: "bold")[Esercizi — sabato 19 dicembre]
  #v(0.2em)
  Equazioni non lineari (recupero di venerdì) e sistemi non lineari
]

#nota(titolo: "come lavorare")[
  - Un solo script `es19dic.m` diviso in sezioni `%%`, una per esercizio. Ogni domanda "perché" ha la risposta in un *commento*, come all'esame.
  - Usa le function del corso: `bisezione`, `newton`, `secanti`, `puntofisso`, `newtonsys`, `broyden`. Ricorda che `newton` e `newtonsys` vogliono la derivata o la Jacobiana come function handle.
  - Gli *indizi* sono in fondo a ogni esercizio: guardali solo se resti bloccato più di 10 minuti.
  - Le soluzioni numeriche sono nel file a parte `19-dic-soluzioni.pdf`. Aprilo solo alla fine di ogni parte. Il numero di iterazioni in MATLAB può differire di 1 da quello indicato.
]

= Parte 0 — Teoria su carta (20 min, senza appunti)

#domanda[
  Scrivi la risposta come all'esame: _Il metodo di Newton per sistemi non lineari: formulazione, derivazione dal caso scalare, algoritmo, teorema di convergenza, test d'arresto, costo per iterazione._ \
  Poi confrontala con la sezione 3.2 della dispensa e segna in rosso cosa mancava.
]

= Parte A — Equazioni scalari (recupero di venerdì, circa 1h30)

== A1. La boa: Newton e secanti

$f(x) = x^3 - 3 R x^2 + 4 R^3 rho_b$, con $R = 0.055$, $rho_b = 0.6$ e la radice cercata in $(0, 2R)$. Tolleranza $10^(-8)$, kmax $= 100$.
+ Disegna $f$ su $[-0.1, 0.2]$ e localizza le tre radici.
+ Calcola $f'(x)$ a mano e lancia Newton con $x^((0)) = 0$, $0.03$ e $0.01$. Annota $z$ e $k$ per ciascuno.
+ *Perché* $x^((0)) = 0$ si blocca subito? *Perché* $x^((0)) = 0.01$ porta a una radice diversa? Disegna sul grafico la tangente in $0.01$ per convincerti.
+ Lancia le secanti con $(x^((0)), x^((1))) = (0.03, 0.05)$ e confronta il numero di iterazioni con Newton. È coerente con gli ordini 2 e 1.618?

_Indizio:_ $f'(x) = 3x^2 - 6 R x$, quindi $f'(0) = 0$. Guarda dove la tangente in $0.01$ interseca l'asse $x$.

== A2. Punto fisso contro Newton sulla stessa equazione

Si vuole risolvere $x = e^(-x)$, con radice $alpha approx 0.567$.
+ *Su carta*: con $phi(x) = e^(-x)$, il metodo di punto fisso converge? Con che ordine? Stima $|phi'(alpha)|$.
+ Lancia `puntofisso` con $x^((0)) = 0.5$, tolleranza $10^(-10)$ e kmax $= 200$.
+ Applica Newton a $f(x) = x - e^(-x)$ con lo stesso $x^((0))$ e la stessa tolleranza.
+ Disegna le due storie degli incrementi su un unico `semilogy`, con legenda. Commenta la *forma* delle curve.

_Indizio:_ $phi'(x) = -e^(-x)$. Le iterate oscillano attorno ad $alpha$? Guarda il segno di $phi'(alpha)$.

== A3. Stimare sperimentalmente la costante $C$

Punto fisso con $phi(x) = cos(x)$, $x^((0)) = 1$, tolleranza $10^(-8)$ e kmax $= 200$.
+ Dopo la convergenza, calcola i rapporti `ERR(2:end)./ERR(1:end-1)` tra incrementi successivi.
+ A cosa tendono? Confronta il valore con $|phi'(alpha)| = |sin(alpha)|$.
+ Spiega in un commento perché questo conferma convergenza *lineare*.

_Indizio:_ per un metodo di ordine 1 si ha $e^((k+1)) approx C e^((k))$, con $C approx |phi'(alpha)|$, e anche gli incrementi seguono lo stesso rapporto.

= Parte B — Sistemi non lineari (oggi, circa 2h30)

== B1. essisnl, il sistema di laboratorio rifatto da te

$ cases(x_1^2 - x_2^2 = 1, x_1^2 + x_2^2 - 2x_1 = 3) $
+ Disegna con `meshgrid(-3:.1:3)` le curve di livello $0$ di $f_1$ e $f_2$ con `contour`. Quante radici ci sono? Quale è doppia, e come lo vedi?
+ Scrivi `F` e `JF` come function handle di un *unico vettore* `x` (componenti `x(1)` e `x(2)`).
+ Lancia `newtonsys` con $bold(x)^((0)) = (1, 1)$, $(2, -1)$ e $(-2, -2)$, con tolleranza $10^(-8)$ e kmax $= 50$.
+ Metti le tre storie di convergenza su un unico `semilogy` e collega ciascuna curva all'ordine dato dal teorema.

_Indizio:_ `F = @(x) [x(1)^2-x(2)^2-1; x(1)^2+x(2)^2-2*x(1)-3];`. Nella Jacobiana la riga $i$ contiene le derivate di $f_i$ rispetto a $x_1$ e a $x_2$.

== B2. Broyden: l'importanza di $B_0$

Stesso sistema, $bold(x)^((0)) = (1, 1)$, tolleranza $10^(-8)$ e kmax $= 100$.
+ Lancia `broyden` con $B_0 =$ `eye(2)`. A quale radice converge? Con quante iterazioni?
+ Ripeti con $B_0 = J_F (bold(x)^((0)))$.
+ Confronta con Newton (B1). Commenta: perché con $B_0 = I$ si può finire su una radice diversa da quella "vicina"?

_Indizio:_ con $B_0 = I$ il primo passo è $bold(s) = -bold(F)(bold(x)^((0)))$, che non ha niente a che vedere con la direzione di Newton.

== B3. Ellisse e curva trigonometrica

$ cases(4x_1^2 + x_2^2 = 4, x_1 + x_2 = sin(x_1 - x_2)) $
+ Localizza graficamente le radici in $[-2, 2]^2$.
+ Calcola la Jacobiana *a mano*. Attento alla derivata di $sin(x_1 - x_2)$ rispetto a $x_2$.
+ Trova tutte le radici con `newtonsys` (tolleranza $10^(-8)$), scegliendo $bold(x)^((0))$ dal grafico. Noti una simmetria tra le radici? Da dove viene?

_Indizio:_ riscrivi la seconda equazione come $f_2 = x_1 + x_2 - sin(x_1 - x_2) = 0$. Poi prova a sostituire $(x_1, x_2) -> (-x_1, -x_2)$ in entrambe le equazioni.

== B4. Sistema $3 times 3$ in forma di punto fisso

$ cases(x_1 = -1/81 cos(x_1) + 1/9 x_2^2 + 1/3 sin(x_3), x_2 = 1/3 sin(x_1) + 1/3 cos(x_3), x_3 = -1/9 cos(x_1) + 1/3 x_2 + 1/6 sin(x_3)) $
+ È già nella forma $bold(x) = bold(G)(bold(x))$. Itera $bold(x)^((k+1)) = bold(G)(bold(x)^((k)))$ con $bold(x)^((0)) = bold(0)$, test $norm(bold(x)^((k+1)) - bold(x)^((k)))_2 < 10^(-8)$ e kmax $= 100$ (scrivi tu il ciclo `while`, sono 6 righe).
+ Risolvi lo stesso problema con `newtonsys` applicato a $bold(F)(bold(x)) = bold(G)(bold(x)) - bold(x)$. Ti serve la Jacobiana $3 times 3$.
+ Confronta i numeri di iterazioni. Riesci a indovinare la soluzione *esatta* guardando il risultato? Verificala sostituendo nel sistema.

_Indizio:_ $J_F = J_G - I$. Sulla diagonale di $J_F$ c'è quindi un $-1$ in più.

== B5. Trappola: Jacobiana singolare

$ cases(x_1^2 + x_2^2 - 2x_1 - 2x_2 + 1 = 0, x_1 + x_2 - 2 x_1 x_2 = 0) $
+ Riconosci la prima curva: è una circonferenza. Qual è il suo centro, e qual è il raggio? Disegna entrambe le curve di livello $0$ in $[-1, 3]^2$.
+ Lancia `newtonsys` da $bold(x)^((0)) = (0.5, 0.5)$, poi da $(1.5, 1.5)$. Cosa succede? Calcola $det J_F$ in quei punti.
+ Trova le radici partendo da $(2, 0.5)$ e da $(0.5, 2)$.
+ Prova $bold(x)^((0)) = (0.2, 0.8)$ con kmax $= 100$. Converge? Quale ipotesi del teorema stai violando?

_Indizio:_ $J_F = mat(2x_1 - 2, 2x_2 - 2; 1 - 2x_2, 1 - 2x_1)$. Sulla bisettrice $x_1 = x_2$ le due righe diventano proporzionali.

== B6 (bonus). Geolocalizzazione GNSS con Broyden

I dati sono in `sisnonlin_gnss.pdf`: $theta$, $phi$, $r_S = 42168$, $t_S$, $t_R$ e $c = 299792$ km/s. Incognite $(x_R, y_R, z_R, delta)$.
+ Converti le posizioni dei 4 satelliti in coordinate cartesiane, in forma vettoriale e senza cicli.
+ Scrivi $bold(F) : RR^4 -> RR^4$ come function handle.
+ Lancia `broyden` con $B_0 =$ `eye(4)`, tolleranza $10^(-9)$ e kmax $= 100$, usando come $bold(x)^((0))$ la proiezione di ciascun satellite sulla Terra: $(6371 \/ r_S) bold(x)_(S_i)$ con $delta^((0)) = 0$.
+ Per quali satelliti converge? Verifica che $norm((x_R, y_R, z_R))_2 approx 6371$. Disegna Terra, satelliti e ricevitore con `sphere`, `surf` e `plot3`.

_Indizio:_ `F = @(x) sqrt((xs-x(1)).^2+(ys-x(2)).^2+(zs-x(3)).^2) - c*(tR-tS) - c*x(4);` con `xs`, `ys`, `zs`, `tR`, `tS` vettori colonna.

#v(1em)
#align(center, text(fill: luma(100))[A fine giornata: segna sul calendario cosa hai fatto e mandami i punti in cui i tuoi numeri non tornano.])
