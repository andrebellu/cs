#import "../ambienti.typ": *

= Aritmetica di macchina e propagazione degli errori

== Dal problema reale alla soluzione computazionale

Il Calcolo Scientifico parte dal *modello matematico* di un problema reale e
+ formula un *modello numerico* (discreto);
+ propone metodi efficienti per calcolare la *soluzione computazionale*;
+ verifica correttezza e accuratezza del modello numerico e valida il processo confrontando i risultati al calcolatore con i dati sperimentali.

Le due quantità da tenere sotto controllo sono gli *errori* e i *costi computazionali*.

#definizione(titolo: "gli errori inevitabili")[
  Siano $x_f$ la soluzione del problema fisico, $x_m$ quella del modello matematico, $x_n$ quella del modello numerico e $x_c$ quella calcolata.
  - $e_m$ è l'*errore di modello* (tra $x_f$ e $x_m$);
  - $e_n$ è l'*errore numerico* (tra $x_m$ e $x_n$), dovuto alla discretizzazione;
  - $e_a$ è l'*errore di arrotondamento* (tra $x_n$ e $x_c$), dovuto all'aritmetica finita;
  - $e_c = e_n + e_a$ è l'*errore computazionale*.
]

#nota(titolo: "anche il costo conta")[
  Con la regola di Cramer un sistema $24 times 24$ richiede circa $3 dot 25! approx 4.65 dot 10^25$ operazioni elementari. Sul supercomputer più veloce del 2026 (circa $2.2 dot 10^18$ flops) servirebbero circa 8 mesi. Con i metodi numerici moderni lo stesso sistema si risolve in molto meno di un secondo su un laptop. Ecco perché servono algoritmi efficienti e non le sole formule "da carta e penna".
]

== Rappresentazione dei numeri

*Notazione posizionale.* Con base $beta$ e cifre $0 <= a_i <= beta - 1$:
$ x = (-1)^s sum_(i=-m)^(n) a_i beta^i, quad s in {0, 1}. $
Ad esempio $123456.789 = sum_(i=-3)^5 a_i 10^i$. Va bene nei sistemi bancari (numero fisso di cifre decimali), ma non nel Calcolo Scientifico.

*Notazione scientifica (normalizzata).*
$ x = (-1)^s dot 0.a_1 a_2 dots.h a_t dot beta^e, quad s in {0,1}, quad 0 <= a_i <= beta - 1, quad a_1 != 0, $
dove $m = a_1 a_2 dots.h a_t$ è la *mantissa*, $beta$ la *base*, $e$ l'*esponente* e $t$ il numero di cifre della mantissa.

#definizione(titolo: "sistema floating point")[
  $ bb(F)(beta, t, L, U) = { x = (-1)^s dot 0.a_1 dots.h a_t dot beta^e : s in {0,1}, thin 0 <= a_i <= beta - 1, thin a_1 != 0, thin L <= e <= U } union {0} $
  con $L < 0 < U$. I suoi elementi si chiamano *numeri macchina* (o numeri floating point).
]

#nota(titolo: "base 2")[
  Se $beta = 2$ allora $a_i in {0, 1}$ e $a_1 != 0$ implica $a_1 = 1$ sempre: la prima cifra non va memorizzata, e si guadagna un bit.
]

=== Lo standard IEEE

#table(
  columns: (auto, 1fr, 1fr),
  inset: 5pt, align: (left, center, center),
  table.header([], [*Semplice precisione* (float32)], [*Doppia precisione* (float64)]),
  [Memoria], [32 bit = 4 byte], [64 bit = 8 byte],
  [Ripartizione], [1 (segno) + 8 (esponente) + 23 (mantissa)], [1 + 11 + 52],
  [Esponente], [$-125 <= e <= 128$ ($2^8 - 2$ valori, 2 per le eccezioni)], [$-1021 <= e <= 1024$ ($2^11 - 2 = 2046$ valori)],
  [Cifre $t$], [23 bit + 1 implicito: $t = 24$], [52 bit + 1 implicito: $t = 53$],
  [Cifre decimali], [circa 6–7], [circa 15–16],
)

MATLAB lavora in doppia precisione ($beta = 2$, 8 byte per numero). Il range rappresentabile è
$ [-x_max, -x_min] union {0} union [x_min, x_max], $
con $x_min = 2.2251 dot 10^(-308)$ (`realmin`) e $x_max = 1.7977 dot 10^(308)$ (`realmax`).

- *Overflow*: $|x| > x_max$; MATLAB restituisce `Inf` (o `NaN`).
- *Underflow*: $0 < |x| < x_min$.

#esempio(titolo: [$bb(F)(2, 3, -2, 3)$])[
  Il più piccolo positivo è $x_min = 0.100 dot 2^(-2) = 1/2 dot 1/4 = 1/8$. Per $e = -2$ i numeri sono $0.100, 0.101, 0.110, 0.111$ (moltiplicati per $2^(-2)$), cioè $4/32, 5/32, 6/32, 7/32$. Per $e = -1$ si ottengono $4/16, dots, 7/16$, per $e = 0$: $4/8, dots, 7/8$; per $e = 1$: $1, 5/4, 6/4, 7/4$, e così via fino a $x_max = 0.111 dot 2^3 = 7$.

  *I numeri macchina non sono equispaziati*: la loro distanza cresce man mano che ci si allontana da zero. Qui $epsilon_M = 5/4 - 1 = 1/4$.
]

== Precisione di macchina e unità di arrotondamento

#definizione(titolo: "precisione di macchina")[
  $epsilon_M$ è la distanza tra $1$ e il numero macchina successivo a $1$.
]

#teorema(tipo: "Proposizione", titolo: [valore di $epsilon_M$],
  ipotesi: [$bb(F)$ è un sistema floating point con mantissa a $t$ cifre in base $beta$.],
  tesi: [$ epsilon_M = beta^(1-t). $],
  corpo: [
    _Motivo._ $1 = 0.10 dots.h 0 dot beta^1$ e il successivo è $0.10 dots.h 01 dot beta^1$ (con l'$1$ in posizione $t$). La differenza vale $0.0 dots.h 01 dot beta^1 = beta^(-t) dot beta^1 = beta^(1-t)$. Più grande è $t$, più piccolo è $epsilon_M$.
  ])

#definizione(titolo: "arrotondamento")[
  Per $x in RR$, $fl_t (x) in bb(F)$ è il numero macchina più vicino a $x$ (il _float_ di $x$ a $t$ cifre). L'*unità di arrotondamento* è
  $ u = epsilon_M / 2 = 1/2 beta^(1-t). $
]

#teorema(titolo: "errore di rappresentazione",
  ipotesi: [$x in RR$ con $x in [-x_max, -x_min] union [x_min, x_max]$ (né overflow né underflow).],
  tesi: [
    $ |x - fl_t (x)| <= epsilon_M / 2 |x|, quad "cioè, se" x != 0, quad (|x - fl_t (x)|) / (|x|) <= epsilon_M / 2 = u. $
  ],
  corpo: [L'*errore relativo* tra un numero reale e il suo float è al più $u$.])

#chiave[
  Doppia precisione: $epsilon_M = 2^(-52) approx 2.22 dot 10^(-16)$ (`eps`), #h(2em) $u = 2^(-53) approx 1.11 dot 10^(-16)$.
]

== Proprietà di $bb(F)$

$bb(F)$ è *simmetrico* rispetto a $0$, *limitato* (contenuto in $[-x_max, x_max]$) e *finito*. In $bb(F)$ però *non valgono più* alcune proprietà fondamentali dell'aritmetica:

+ *Non vale l'associatività* di $+$ e $times$.
  - $a = 10^308$, $b = 10^308$, $c = -4 dot 10^307$. Si ha $a + b = 2 dot 10^308 > x_max$ (overflow, MATLAB restituisce `Inf`), quindi $(a+b)+c$ non è calcolabile. Invece $b + c = 6 dot 10^307$ e $a + (b+c) = 1.6 dot 10^308 in bb(F)$.
  - Con $x = 10^(-14)$ si ottiene $(1 + (-1 + x)) / x = 0.9992$, mentre $((1 - 1) + x) / x = 1$. Su carta valgono entrambe $1$.
+ *Lo zero non è più l'unico elemento neutro della somma*: esistono $a != 0$ tali che $a + x = x$. In $bb(F)(10, 3, -3, 3)$, con $x = 0.123 dot 10^0$ e $y = 0.1 dot 10^(-3) = 0.0001 dot 10^0$, la cifra di $y$ va persa nell'allineamento e $x + y = x$.

== Propagazione degli errori di arrotondamento

Siano $x, y in RR$, $tilde(x) = fl_t (x)$ e $tilde(y) = fl_t (y)$. Il calcolatore non restituisce $x + y$ ma $fl_t (tilde(x) + tilde(y))$, perché anche la somma va arrotondata.

#teorema(tipo: "Risultato", titolo: "errore sulla somma",
  ipotesi: [$x + y != 0$.],
  tesi: [
    $ e_+ = (|(x+y) - fl_t (tilde(x) + tilde(y))|) / (|x+y|) <= (C_(x y) + 1) u, quad C_(x y) = (|x| + |y|) / (|x + y|). $
  ],
  corpo: [
    $C_(x y)$ diventa molto grande quando $|x| approx |y|$ e $x$, $y$ hanno *segno discorde*. La somma algebrica è un'*operazione instabile*: a piccoli errori sui dati (dell'ordine di $u$) possono corrispondere grandi errori sul risultato. È la *cancellazione* di cifre significative.
  ])

#esempio[
  $x = 1 + 10^(-15)$, $y = -1$: $C_(x y) approx (2 + 10^(-15))/10^(-15) approx 2 dot 10^15$, quindi $e_+ <= (2 dot 10^15 + 1) dot 10^(-16) approx 10^(-1)$, cioè un errore fino al 10%. In MATLAB si ottiene infatti $1.11 dot 10^(-15)$ invece di $10^(-15)$.
]

#teorema(tipo: "Risultato", titolo: "errore sul prodotto",
  ipotesi: [$x dot y != 0$.],
  tesi: [
    $ e_dot = (|x y - fl_t (tilde(x) dot tilde(y))|) / (|x y|) <= 3 u. $
  ],
  corpo: [Il prodotto è un'*operazione stabile*.])

== Esempi visti in laboratorio

#esempio(titolo: [cancellazione: $p(x) = (x-1)^6$])[
  Tre forme equivalenti su carta:
  $ p_1 (x) = (x-1)^6, quad p_2 (x) = x^6 - 6x^5 + 15x^4 - 20x^3 + 15x^2 - 6x + 1, $
  $ p_3 (x) = 1 + x(-6 + x(15 + x(-20 + x(15 + x(-6 + x))))) quad "(Horner)". $
  Valutate su 10000 punti in $[0.996, 1.004]$, $p_1$ è corretta, mentre $p_2$ e $p_3$ oscillano attorno a $10^(-15)$ a causa della cancellazione nelle somme di termini quasi opposti.
]

#esempio(titolo: [$e = lim_(n -> oo) (1 + 1/n)^n$])[
  Per $n <= 10^14$, $a_n = (1 + 1/n)^n$ è vicino a $e$ (con poche cifre corrette). Per $n = 10^15$ si ha $a_n > 3$, e per $n >= 10^16$ vale $1/n <= 10^(-16) < epsilon_M$, quindi $1 + 1/n = 1$ in macchina e $a_n = 1$. Il grafico si traccia con `semilogx`, usando `nn = logspace(1, M, M)`.
]

#esempio(titolo: [successione per $pi$])[
  $ f_2 = 2, quad f_(n+1) = 2^(n - 0.5) sqrt(1 - sqrt(1 - 4^(1-n) f_n^2)), quad n = 2, 3, dots $
  In teoria $f_n -> pi$. L'errore relativo $|f_n - pi| \/ pi$ scende fino a $n approx 15$ e poi risale: dentro la radice si sottraggono numeri quasi uguali. *La ricetta teorica non funziona in pratica* a causa della propagazione degli errori di arrotondamento.
]

#esempio(titolo: "determinante nullo di una matrice non singolare")[
  Una matrice $B in RR^(100 times 100)$ (`matriceB.mat`) ha tutti gli autovalori in $[10^(-6), 10^(-2)]$ e rango massimo (`rank(B) = 100`), eppure `det(B)` restituisce $0$. Il motivo è che $det(B) = product_i lambda_i$, e il prodotto parziale dei primi 86 autovalori vale già circa $2.1 dot 10^(-320) < $ `realmin` (numero denormalizzato), mentre quello dei primi 87 è $0$: si va in *underflow*. Il determinante non serve a stabilire se una matrice è singolare.
]

== Comandi MATLAB utili

#table(columns: (auto, 1fr), inset: 4pt, stroke: 0.4pt + luma(180),
  [`eps`], [precisione di macchina $epsilon_M = 2^(-52)$],
  [`realmin`, `realmax`], [$x_min$, $x_max$ in doppia precisione],
  [`format long e`], [mostra 16 cifre in notazione esponenziale],
  [`semilogy`, `semilogx`, `loglog`], [grafici con asse logaritmico; per gli errori si usa sempre `semilogy`],
  [`logspace(a, b, n)`], [$n$ punti logaritmicamente equispaziati tra $10^a$ e $10^b$],
)

== Domande di teoria possibili

#domanda[
  - Definire il sistema floating point $bb(F)(beta, t, L, U)$ e descriverne le proprietà. Quali proprietà dell'aritmetica reale non valgono più in $bb(F)$?
  - Definire precisione di macchina e unità di arrotondamento, e ricavare $epsilon_M = beta^(1-t)$. Quanto valgono in doppia precisione?
  - Stima dell'errore relativo di rappresentazione $|x - fl_t (x)| \/ |x| <= u$.
  - Propagazione degli errori nella somma e nel prodotto: perché la somma è instabile? Cos'è la cancellazione? Fare un esempio.
]
