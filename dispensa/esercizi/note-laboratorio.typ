#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#align(center)[
  #text(size: 18pt, weight: "bold")[Note di laboratorio]
  #v(0.2em)
  Cosa ho imparato facendo gli esercizi in MATLAB, un errore alla volta
]

#nota(titolo: "come usarle")[
  Prima di ogni simulazione d'esame rileggi la sezione *Trappole MATLAB*: sono errori che lo script non segnala e che costano punti.
]

= Trappole MATLAB

#teorema(tipo: "Trappola 1", titolo: "function non trovata",
  ipotesi: [`Undefined function 'newton' for input arguments of type 'function_handle'`.],
  tesi: [La chiamata è corretta, ma la function non è nel path. Si controlla con `which newton` e `pwd`, e si risolve all'inizio dello script con
    ```matlab
    addpath(fullfile(fileparts(mfilename('fullpath')), 'utilities'));
    ```
    funziona da qualunque cartella venga lanciato lo script.])

#teorema(tipo: "Trappola 2", titolo: [`x^2` invece di `x.^2`],
  ipotesi: [Una function handle valutata su un vettore, ad esempio per il `plot`.],
  tesi: [`^`, `*` e `/` sono operazioni *matriciali*. Con `x` vettore servono `.^`, `.*` e `./`. Se `x` è uno scalare l'errore non si vede, e salta fuori solo al primo grafico.])

#teorema(tipo: "Trappola 3", titolo: [`NaN` silenzioso],
  ipotesi: [Newton con $f'(x^((0))) = 0$ (boa, $x^((0)) = 0$).],
  tesi: [Nessun errore: `xnew = -Inf`, poi `NaN`. Il test `NaN >= tol` è falso, quindi il ciclo si ferma e restituisce `z = NaN` con `k = 2`. *Controlla sempre l'output*. Una divisione per zero tra scalari in MATLAB dà `Inf` e non un errore (lo stesso succede nel MEG senza pivotazione con $a_(k k) = 0$).])

#teorema(tipo: "Trappola 4", titolo: "variabili rimaste nel workspace",
  ipotesi: [In A3 ho usato `ERR` invece di `ERR_pf`.],
  tesi: [`ERR` era rimasto da A1 (storia delle secanti): lo script è girato *senza errori* ma con dati sbagliati. Le soluzioni sono due: un nome distinto per ogni esercizio (`_pf`, `_nw`, …), oppure `clear` all'inizio di ogni sezione indipendente.])

#teorema(tipo: "Trappola 5", titolo: "ordine degli output",
  ipotesi: [Function non del corso con gli output in un altro ordine (ad es. `[zero,res,niter]` contro `[z,k,res]`).],
  tesi: [All'esame ci sono le function del sito: `secanti`, non `secant`. *Imparare a memoria le firme*:
    #table(columns: (auto, 1fr), inset: 4pt, stroke: 0.4pt + luma(180),
      [`bisezione`], [`[z,k,res] = bisezione(f,a,b,tol,kmax)`],
      [`newton`], [`[z,k,res,ERR] = newton(f,df,x0,tol,kmax)`],
      [`secanti`], [`[z,k,res,ERR] = secanti(f,x0,x1,tol,kmax)`],
      [`puntofisso`], [`[alpha,k,ERR] = puntofisso(phi,x0,tol,kmax)`],
      [`newtonsys`], [`[z,k,res,ERR] = newtonsys(F,JF,x0,tol,kmax)`],
      [`broyden`], [`[z,k,res,ERR] = broyden(F,B0,x0,tol,kmax)`],
    )])

#teorema(tipo: "Trappola 6", titolo: "un output che si chiama come una tua variabile",
  ipotesi: [`alpha = 0.567;` e poi `[alpha,k,ERR] = puntofisso(...)`.],
  tesi: [La chiamata sovrascrive il valore. Usa nomi come `alpha_stima` per i valori stimati a mano.])

#teorema(tipo: "Trappola 7", titolo: [lo spazio dentro `[ ]`],
  ipotesi: [`Error using vertcat: Dimensions of arrays being concatenated are not consistent`.],
  tesi: [Dentro `[ ]` lo spazio separa gli elementi: `x(2)^2 -2*x(1)` viene letto come *due* elementi (`x(2)^2, -2*x(1)`). Si scrive `a - b` oppure `a-b`, *mai* `a -b`. Prima di lanciare Newton conviene un controllo rapido: `F([1;1])` deve essere $2 times 1$ e `JF([1;1])` deve essere $2 times 2$.])

#teorema(tipo: "Trappola 8", titolo: [`x0_list(i)` contro `x0_list(:,i)`],
  ipotesi: [Più dati iniziali vettoriali salvati come colonne di una matrice.],
  tesi: [Con un solo indice MATLAB legge la matrice per colonne e restituisce *uno scalare*. La colonna $i$ si prende con `x0_list(:,i)`. Il numero di colonne è `size(A,2)`: `length` dà la dimensione massima.])

= Concetti capiti in laboratorio

== Sistemi non lineari (B1)

- Radice *doppia* $(-1, 0)$, dove le curve sono tangenti: Newton impiega 28 iterazioni e il grafico `semilogy` è una *retta* (ordine 1). Radici semplici $(2, plus.minus sqrt(3))$: 5–6 iterazioni, con un *arco di parabola* (ordine 2). È lo stesso teorema del caso scalare.
- Alla radice doppia l'errore finale è circa $10^(-8) approx sqrt(epsilon_M)$, ma il residuo è circa $10^(-16)$: *un residuo piccolo non garantisce un errore piccolo* quando $J_F (bold(alpha))$ è singolare (l'analogo di $f'(alpha) = 0$).



== Leggere l'ordine di convergenza

#chiave[
  #table(columns: (auto, auto, auto), inset: 6pt, stroke: none, align: (left, left, left),
    [*Ordine*], [*`semilogy(ERR)`*], [*Rapporto `ERR(k+1)/ERR(k)`*],
    [1 (lineare)], [*retta*], [costante $approx C = |phi'(alpha)| != 0$],
    [$> 1$ (Newton, secanti)], [*arco di parabola* verso il basso], [tende a $0$],
  )
]

- *Perché il rapporto funziona.* L'ordine 1 significa $e^((k+1)) approx C e^((k))$: a ogni passo l'errore viene moltiplicato per lo stesso $C$. Il rapporto tra errori consecutivi deve quindi dare $C$. Al posto dell'errore vero, che è incognito, si usano gli incrementi, che si comportano allo stesso modo.
- *Verifica di coerenza sul numero di iterazioni.* Con ordine 1 ogni passo guadagna $|log_10 C|$ cifre. Per scendere di $D$ ordini di grandezza servono circa $D \/ |log_10 C|$ iterazioni.
  - $x = e^(-x)$: $C = 0.567$, $|log_10 C| approx 0.25$, quindi $10\/0.25 = 40$ iterazioni previste (38 osservate).
  - $x = cos(x)$: $C = 0.674$, e i rapporti osservati valgono $0.6736 = sin(alpha)$.
- *Newton:* gli esponenti raddoppiano ($10^(-1), 10^(-2), 10^(-7), 10^(-15)$). Quando il test d'arresto scatta, l'errore vero è già molto sotto `tol`.

== Il punto iniziale conta (Newton)

- *Boa, $x^((0)) = 0$:* $f'(0) = 0$, il metodo *non è definito* (è violata l'ipotesi $f'(x) != 0$ vicino ad $alpha$).
- *Boa, $x^((0)) = 0.01$:* converge, ma alla *radice sbagliata* $0.146 > 2R$, che non è fisicamente accettabile. La tangente quasi orizzontale porta subito a $x^((1)) approx 0.138$, vicino alla terza radice.
- Morale: *prima si disegna $f$, poi si sceglie $x^((0))$*. La convergenza di Newton è solo *locale*, e un risultato numerico va sempre controllato con il significato fisico del problema.

== Newton contro secanti, Newton contro punto fisso

- Boa: Newton e secanti impiegano entrambi 5 iterazioni. Con così pochi passi la differenza tra ordine 2 e ordine 1.618 non si vede, ma le secanti non usano $f'$ (una sola valutazione di $f$ per passo).
- $x = e^(-x)$: punto fisso 38 iterazioni contro Newton 4, cioè circa 10 volte meno.

= Struttura di uno script d'esame

```matlab
clear; clc; close all
addpath(fullfile(fileparts(mfilename('fullpath')), 'utilities'));

%% Esercizio 1
% dati
% function handle con .^ .* ./
% grafico per localizzare le radici / capire il problema
% chiamata alla function del corso (firma giusta!)
% fprintf dei risultati
% COMMENTO: risultato + perché (teorema, ipotesi) + verifica di coerenza
```
