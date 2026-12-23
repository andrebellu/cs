#import "ambienti.typ": *
#set page(..pagina)
#show: stile

#align(center)[
  #v(5cm)
  #text(size: 24pt, weight: "bold")[Calcolo Scientifico]
  #v(0.3em)
  #text(size: 14pt)[Dispensa riassuntiva — A.A. 2026/27]
  #v(0.6em)
  Corso della Prof.ssa Paola Gervasio, Università degli Studi di Brescia
  #v(2cm)
  #text(size: 10pt, fill: luma(90))[Basata sulle slide, sugli appunti e sulle esercitazioni del corso.]
]

#pagebreak()
#outline(depth: 2)

#heading(numbering: none, outlined: false)[Notazioni]
#table(columns: (auto, 1fr), stroke: none, inset: 4pt,
  [$beta$], [base del sistema di numerazione],
  [$t$], [numero di cifre della mantissa],
  [$epsilon_M$], [precisione di macchina (`eps` in MATLAB)],
  [$u = epsilon_M \/ 2$], [unità di arrotondamento],
  [$fl_t (x)$], [rappresentazione floating point di $x$ con $t$ cifre],
  [$alpha$], [radice (zero) di $f$, oppure punto fisso],
  [$e^((k)) = x^((k)) - alpha$], [errore al passo $k$ di un metodo iterativo],
  [$K(A)$], [numero di condizionamento della matrice $A$],
  [$h$, $H$], [passo di discretizzazione],
)

#include "capitoli/01-aritmetica.typ"
#include "capitoli/02-eq-non-lineari.typ"
#include "capitoli/03-sistemi-non-lineari.typ"
#include "capitoli/04-sl-diretti.typ"
#include "capitoli/05-condizionamento.typ"
#include "capitoli/06-sl-iterativi.typ"
// #include "capitoli/07-minimi-quadrati.typ"
// #include "capitoli/08-interpolazione.typ"
// #include "capitoli/09-quadratura.typ"
// #include "capitoli/10-derivazione.typ"
// #include "capitoli/11-edo-1.typ"
// #include "capitoli/12-edo-2.typ"
// #include "capitoli/A-formulario.typ"
// #include "capitoli/B-domande.typ"
