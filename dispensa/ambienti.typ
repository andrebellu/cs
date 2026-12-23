// ambienti.typ — stile e ambienti condivisi dalla dispensa.
// Ogni capitolo fa `#import "../ambienti.typ": *` e compila anche da solo.

#let col-def  = rgb("#1f5fa8")
#let col-teo  = rgb("#a8321f")
#let col-alg  = rgb("#2b7a3d")
#let col-nota = rgb("#7a5a12")
#let col-esa  = rgb("#5b2b7a")

#let pagina = (paper: "a4", margin: (x: 2cm, y: 2.2cm), numbering: "1")

#let stile(doc) = {
  set text(lang: "it", size: 10.5pt)
  set par(justify: true, leading: 0.62em)
  set heading(numbering: "1.1")
  show heading.where(level: 1): it => {
    pagebreak(weak: true)
    v(0.4em)
    text(size: 17pt, it)
    v(0.4em)
  }
  set math.equation(numbering: none)
  doc
}

// riquadro generico
#let _box(colore, etichetta, titolo, corpo) = block(
  width: 100%,
  inset: (x: 9pt, y: 7pt),
  radius: 3pt,
  stroke: (left: 2.5pt + colore, rest: 0.5pt + colore.lighten(55%)),
  fill: colore.lighten(93%),
  breakable: true,
)[
  #text(weight: "bold", fill: colore)[#etichetta#if titolo != none [ (#titolo)]. ]
  #corpo
]

#let definizione(titolo: none, corpo) = _box(col-def, "Definizione", titolo, corpo)
#let nota(titolo: none, corpo) = _box(col-nota, "Osservazione", titolo, corpo)
#let esempio(titolo: none, corpo) = _box(col-nota.lighten(20%), "Esempio", titolo, corpo)

// teorema con ipotesi e tesi ben separate
#let teorema(titolo: none, tipo: "Teorema", ipotesi: none, tesi: none, corpo: none) = _box(
  col-teo, tipo, titolo,
  [
    #if ipotesi != none [
      #grid(columns: (4.2em, 1fr), gutter: 6pt,
        text(weight: "bold")[Ipotesi:], ipotesi,
        text(weight: "bold")[Tesi:], tesi)
    ] else [#tesi]
    #if corpo != none [#v(3pt) #corpo]
  ],
)

// algoritmo: righe in monospazio
#let algoritmo(titolo: none, corpo) = _box(col-alg, "Algoritmo", titolo,
  [#set text(font: "DejaVu Sans Mono", size: 9pt)
   #corpo])

// formula chiave incorniciata
#let chiave(corpo) = align(center, box(
  inset: 7pt, radius: 3pt, stroke: 0.8pt + col-teo, corpo))

// domanda d'esame collegata
#let domanda(corpo) = _box(col-esa, "Domanda d'esame", none, corpo)

#let fl = math.op("fl")
