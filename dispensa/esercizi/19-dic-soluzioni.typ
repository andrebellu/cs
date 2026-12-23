#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#align(center)[
  #text(size: 18pt, weight: "bold")[Soluzioni — sabato 19 dicembre]
  #v(0.2em)
  Risultati di riferimento, calcolati in doppia precisione con gli stessi algoritmi delle function del corso
]

#nota[In MATLAB il numero di iterazioni può differire di 1, e le ultime cifre del residuo di qualche ordine di grandezza: conta che coincidano $z$ (almeno 8 cifre), la radice raggiunta e il *comportamento*.]

= Parte A

== A1. La boa
#table(columns: (auto, auto, auto, 1fr), inset: 4pt,
  table.header([*Metodo*], [*Dati iniziali*], [*$k$*], [*Risultato*]),
  [Newton], [$x^((0)) = 0$], [0], [si ferma subito: $f'(0) = 0$, il passo non è definito],
  [Newton], [$x^((0)) = 0.03$], [5], [$z = 0.0623775815$],
  [Newton], [$x^((0)) = 0.01$], [6], [$z = 0.1463595047$: radice sbagliata, fuori da $(0, 2R)$],
  [Secanti], [$(0.03, 0.05)$], [5], [$z = 0.0623775815$],
  [Bisezione], [$[0, 0.11]$], [23], [$z approx 0.0624$, in accordo con la stima $k > 22.4$],
)
*Perché $0.01$ sbaglia:* $f'(0.01) = 3 dot 10^(-4) - 3.3 dot 10^(-3) < 0$ e piccola in modulo, quindi la tangente è quasi orizzontale e interseca l'asse $x$ lontano, in $x^((1)) approx 0.138$, già vicino alla radice $0.146$, verso cui Newton converge. $x^((0))$ non era "sufficientemente vicino". Qui le secanti hanno la stessa velocità di Newton: con pochissime iterazioni la differenza tra ordine 2 e ordine 1.618 si vede appena.

== A2. $x = e^(-x)$
- *Su carta:* $|phi'(alpha)| = e^(-alpha) = alpha approx 0.567 < 1$, quindi per Ostrowski c'è convergenza locale, e poiché $phi'(alpha) != 0$ è *lineare*. Inoltre $phi'(alpha) < 0$, quindi le iterate oscillano attorno ad $alpha$.
- Punto fisso: $alpha = 0.5671432904$ in *38* iterazioni.
- Newton: stesso $alpha$ in *4* iterazioni.
- Grafico: il punto fisso dà una retta in scala semilogaritmica (ordine 1), Newton un arco di parabola che crolla verso $10^(-16)$ (ordine 2).

== A3. $phi(x) = cos(x)$
- $alpha = 0.7390851366$ in *46* iterazioni.
- Rapporti tra incrementi successivi: $0.67361 dots$, costanti.
- $|phi'(alpha)| = sin(0.7390851) = 0.67361$: coincide. Il rapporto costante è la firma della convergenza lineare, con $C = |phi'(alpha)|$. Con ordine 2 il rapporto tenderebbe a 0.

= Parte B

== B1. essisnl con Newton
#table(columns: (auto, 1fr, auto, auto), inset: 4pt,
  table.header([*$bold(x)^((0))$*], [*Radice*], [*$k$*], [*Ordine osservato*]),
  [$(1, 1)$], [$(2, sqrt(3)) = (2, 1.7320508076)$, semplice], [6], [2 (parabola)],
  [$(2, -1)$], [$(2, -sqrt(3))$, semplice], [5], [2 (parabola)],
  [$(-2, -2)$], [$(-1, 0)$, *doppia*: le curve sono tangenti], [28], [1 (retta)],
)
Il residuo finale è sempre dell'ordine di $10^(-16)$. Per $(-1, 0)$ la seconda componente esce come $approx -8 dot 10^(-9)$: è l'errore tipico di una radice doppia, dell'ordine di $sqrt(epsilon_M)$.

== B2. Broyden
#table(columns: (auto, 1fr, auto), inset: 4pt,
  table.header([*$B_0$*], [*Radice raggiunta*], [*$k$*]),
  [`eye(2)`], [$(-1, 0)$: la radice doppia, *non* quella vicina a $(1,1)$], [47],
  [$J_F (bold(x)^((0)))$], [$(2, sqrt(3))$], [10],
  [Newton (per confronto)], [$(2, sqrt(3))$], [6],
)
Con $B_0 = I$ il primo passo $bold(s) = -bold(F)(1, 1) = (1, 3)$ porta lontano, perché non è un passo "alla Newton". Da lì il metodo, che converge solo localmente, finisce nel bacino della radice doppia (dove è anche lento). Con $B_0 = J_F (bold(x)^((0)))$ il primo passo coincide con quello di Newton e il metodo resta sulla radice vicina, pagando qualche iterazione in più di Newton perché ha ordine $1 < p < 2$.

== B3. Ellisse
Jacobiana: $J_F = display(mat(8x_1, 2x_2; 1 - cos(x_1 - x_2), 1 + cos(x_1 - x_2)))$ (la derivata di $-sin(x_1 - x_2)$ rispetto a $x_2$ è $+cos(x_1 - x_2)$).

Ci sono *due* radici:
$ bold(alpha)_1 = (0.9986069441, -0.1055304923), quad bold(alpha)_2 = -bold(alpha)_1 = (-0.9986069441, 0.1055304923). $
Da $(1, 0)$ e $(-1, 0)$ si converge in 4 iterazioni, da $(0.5, -1)$ e $(-0.5, 1)$ in 6. *Simmetria:* sostituendo $bold(x) -> -bold(x)$ la prima equazione non cambia, e la seconda diventa $-(x_1 + x_2) = -sin(x_1 - x_2)$, cioè la stessa. Quindi se $bold(alpha)$ è radice lo è anche $-bold(alpha)$.

== B4. Sistema $3 times 3$
- Soluzione esatta: $bold(alpha) = (0, 1\/3, 0)$. Verifica: la prima equazione dà $-1\/81 + 1\/81 + 0 = 0$, la seconda $0 + 1\/3 = 1\/3$, la terza $-1\/9 + 1\/9 + 0 = 0$.
- Punto fisso vettoriale da $bold(0)$: *20* iterazioni, con $bold(x) approx (-2.8 dot 10^(-9), 0.33333333, -3.0 dot 10^(-9))$, accurato a circa $10^(-8)$ come richiesto dalla tolleranza.
- Newton: *4* iterazioni, con errore di macchina.
- Jacobiana di $bold(F) = bold(G) - bold(x)$:
$ J_F = mat(sin(x_1)\/81 - 1, 2x_2\/9, cos(x_3)\/3; cos(x_1)\/3, -1, -sin(x_3)\/3; sin(x_1)\/9, 1\/3, cos(x_3)\/6 - 1). $

== B5. Jacobiana singolare
- Prima equazione: $(x_1 - 1)^2 + (x_2 - 1)^2 = 1$, cioè la circonferenza di centro $(1, 1)$ e raggio $1$.
- $(0.5, 0.5)$: $J_F = display(mat(-1, -1; 0, 0))$, $det = 0$. MATLAB dà il warning _"Matrix is singular"_ e restituisce `Inf`/`NaN`.
- $(1.5, 1.5)$: $J_F = display(mat(1, 1; -2, -2))$, $det = 0$, stessa cosa. In generale sulla bisettrice $det J_F = (2x - 2)(1 - 2x) - (2x - 2)(1 - 2x) = 0$.
- Le radici sono *due*, simmetriche rispetto alla bisettrice: $(1.9450268191, 0.6730071696)$ e $(0.6730071696, 1.9450268191)$, ciascuna in 4 iterazioni.
- $(0.2, 0.8)$: *non converge* in 100 iterazioni (il residuo resta circa 5). Le ipotesi violate sono $bold(x)^((0))$ "sufficientemente vicino" e $J_F$ invertibile in un intorno *lungo il percorso*: le iterate passano vicino alla bisettrice, dove $J_F$ è quasi singolare, e vengono sparate lontano.

== B6. GNSS
#table(columns: (auto, 1fr, auto), inset: 4pt,
  table.header([*$bold(x)^((0))$ dal satellite*], [*Esito*], [*$k$*]),
  [$S_1$], [converge], [circa 24],
  [$S_2$], [converge], [circa 28],
  [$S_3$], [diverge (valori $approx 10^(18)$)], [100],
  [$S_4$], [diverge], [100],
)
Posizione del ricevitore: $(x_R, y_R, z_R) approx (4162.056, 1723.980, 4504.977)$ km, con $norm(dot)_2 = 6371.000$ km, quindi è sulla superficie terrestre. L'errore di sincronizzazione è $delta approx 0$, a meno di $10^(-12)$: i dati sono sintetici. È lo stesso messaggio delle slide: Broyden converge localmente, e in alcuni casi la proiezione del satellite è un dato iniziale troppo lontano.
