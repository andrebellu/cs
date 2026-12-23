#import "../ambienti.typ": *

= Equazioni non lineari

== Il problema

#definizione(titolo: "radice")[
  Sia $f : [a, b] subset RR -> RR$. Si cerca $alpha in [a, b]$ tale che $f(alpha) = 0$; $alpha$ è detta *radice* o *zero* di $f$. In generale le radici non sono calcolabili in forma chiusa, quindi si costruisce una successione $x^((k)) -> alpha$.
]

#table(columns: (1fr, auto, auto), inset: 4pt, align: (left, center, center),
  table.header([*Metodo*], [*Equazioni*], [*Sistemi*]),
  [Bisezione], [sì], [no],
  [Newton], [sì], [sì],
  [Secanti], [sì], [con varianti (Broyden)],
  [Punto fisso], [sì], [sì],
)

#definizione(titolo: "ordine di convergenza")[
  Sia ${x^((k))}_(k >= 0)$ una successione convergente ad $alpha$. La successione *converge con ordine* $p >= 1$ se
  $ exists C > 0 : quad |x^((k+1)) - alpha| <= C |x^((k)) - alpha|^p quad forall k >= k_0 >= 0. $
  Per $p = 1$ si parla di convergenza *lineare* (e serve $C < 1$), per $p = 2$ di convergenza *quadratica*. $|x^((k)) - alpha|$ è l'errore che si commetterebbe accettando $x^((k))$ come approssimazione di $alpha$.
]

#esempio(titolo: "perché l'ordine conta")[
  Con $C = 1/2$ ed errore iniziale $10^(-1)$:
  - per $p = 1$ gli errori sono $1/2 dot 10^(-1)$, poi $1/4 dot 10^(-1)$, …: si guadagna un fattore 2 per passo;
  - per $p = 2$ gli errori sono $1/2 dot 10^(-2)$, poi $1/8 dot 10^(-4)$, …: il numero di cifre corrette circa raddoppia a ogni passo.

  A ordine più alto corrisponde una convergenza più veloce, quindi meno iterazioni e un costo minore.
]

#definizione(titolo: "radice semplice e multipla")[
  $alpha$ è *radice semplice* di $f$ se $f(alpha) = 0$ e $f'(alpha) != 0$.
  $alpha$ è *radice multipla* di molteplicità $m > 1$ se $f(alpha) = f'(alpha) = dots = f^((m-1))(alpha) = 0$ e $f^((m))(alpha) != 0$. Ad esempio, se $f(alpha) = f'(alpha) = 0$ e $f''(alpha) != 0$, allora $m = 2$: il grafico è tangente all'asse $x$ e $f$ non cambia segno.
]

== Metodo di bisezione

#teorema(tipo: "Ipotesi del metodo",
  ipotesi: [$f : [a, b] -> RR$ continua, con $f(a) dot f(b) < 0$.],
  tesi: [Esiste almeno una radice in $(a, b)$, e il metodo di bisezione costruisce una successione di intervalli $I_k = [a_k, b_k]$ con $I_0 = [a, b]$, $I_(k+1) subset I_k$ e $alpha in I_k$ per ogni $k$. I punti medi $c_k = (a_k + b_k)/2$ soddisfano $lim_(k -> oo) c_k = alpha$.])

*Passo $I_k -> I_(k+1)$.* Si calcola $c_k = (a_k + b_k)\/2$, poi:
- se $f(a_k) f(c_k) < 0$, si pone $a_(k+1) = a_k$ e $b_(k+1) = c_k$;
- altrimenti, se $f(c_k) f(b_k) < 0$, si pone $a_(k+1) = c_k$ e $b_(k+1) = b_k$;
- altrimenti $f(c_k) = 0$ e $alpha = c_k$.

*Test d'arresto.* L'errore $e_k = |c_k - alpha|$ è incognito, ma si ha lo *stimatore dell'errore*
$ |c_k - alpha| <= (b_k - a_k) / 2. $
Ci si ferma quando $(b_k - a_k)\/2 < epsilon$, con $epsilon$ tolleranza (ad esempio $10^(-3)$, $10^(-8)$, $10^(-12)$).

#algoritmo(titolo: "bisezione")[
  Input: f, a, b, tol, kmax #h(1em) Output: z (appx di α), k (n. iterazioni), res = f(z) \
  c = (a+b)/2; k = 0; err = (b-a)/2 \
  while k < kmax & err >= tol \
  #h(1.5em) if f(a)·f(c) < 0 \
  #h(3em) b = c; c = (a+b)/2; k = k+1; err = (b-a)/2 \
  #h(1.5em) elseif f(b)·f(c) < 0 \
  #h(3em) a = c; c = (a+b)/2; k = k+1; err = (b-a)/2 \
  #h(1.5em) else \
  #h(3em) err = 0 #h(1em) (f(c) = 0: c è la radice) \
  #h(1.5em) end \
  end \
  z = c; res = f(z)
]

Il *residuo* $f(z)$ misura quanto bene è approssimata $alpha$: l'obiettivo è che $|"res"|$ sia il più piccolo possibile.

#teorema(tipo: "Proposizione", titolo: "numero di iterazioni",
  ipotesi: [Si usa il test d'arresto $(b_k - a_k)\/2 < epsilon$.],
  tesi: [
    Poiché $(b_k - a_k)\/2 = (b - a)\/2^(k+1)$, il test è soddisfatto quando
    #chiave[$ k > log_2 ((b - a) / epsilon) - 1. $]
    $k_min$ è il più piccolo intero maggiore di $log_2 ((b-a)\/epsilon) - 1$.
  ],
  corpo: [_Esempio:_ con $b - a = 2$ ed $epsilon = 10^(-8)$ si ha $k > 27.575 - 1 = 26.575$, quindi bastano 27 iterazioni. Il numero di iterazioni si conosce *a priori* e dipende solo da $b - a$ ed $epsilon$, non da $f$.])

#nota(titolo: "pregi e limiti")[
  Il metodo converge sempre (sotto le ipotesi) ed è robusto, ma è lento: guadagna un fattore 2 a ogni passo. Non usa informazioni su $f$ oltre al segno, non si generalizza ai sistemi e non trova radici in cui $f$ non cambia segno (molteplicità pari).
]

#esempio(titolo: "boa (esboa)")[
  L'altezza $x$ della parte sommersa di una boa sferica di raggio $R = 0.055$ e densità $rho_b = 0.6$ è la radice in $(0, 2R)$ di $f(x) = x^3 - 3x^2 R + 4R^3 rho_b$. Con $[0, 0.11]$, tolleranza $10^(-8)$ e kmax $= 100$ si ottiene $z = 0.0624$ in $k = 23$ iterazioni, in accordo con la stima $log_2 (0.11\/10^(-8)) - 1 approx 22.4$.
]

== Metodo di Newton

Sia $f in C^1(I)$, con $I$ un intervallo. Partendo da $x^((0))$, si interseca con l'asse $x$ la retta tangente a $f$ in $x^((k))$, cioè $y = f'(x^((k)))(x - x^((k))) + f(x^((k)))$.

#chiave[
  $ x^((0)) "dato", quad x^((k+1)) = x^((k)) - f(x^((k))) / (f'(x^((k)))), quad k >= 0 $
]

Tre domande: come si sceglie $x^((0))$, se $x^((k)) -> alpha$ sempre e con quale velocità, e come si arrestano le iterazioni.

*Scelta di $x^((0))$.* Se $f'(x^((k))) = 0$, $x^((k+1))$ non è definito. Bisogna garantire che $x^((0)) in I(alpha)$, con $f'(x) != 0$ per ogni $x in I(alpha) without {alpha}$, e che $x^((0))$ sia *sufficientemente vicino* ad $alpha$. Altrimenti il metodo può convergere a un'altra radice $beta$, o non convergere affatto. In pratica conviene localizzare prima le radici con un grafico (`plot`, `fplot`).

#teorema(titolo: "convergenza del metodo di Newton",
  ipotesi: [
    - $f : I subset RR -> RR$, $f in C^1(I)$, con $I$ intervallo;
    - $alpha in I$ con $f(alpha) = 0$, ed esiste un intorno $I(alpha)$ tale che $f'(x) != 0$ per ogni $x in I(alpha) without {alpha}$;
    - $x^((0)) in I(alpha)$ sufficientemente vicino ad $alpha$.
  ],
  tesi: [
    La successione $x^((k))$ di Newton converge ad $alpha$ per $k -> oo$. Se inoltre $f in C^2(I)$:
    - se $alpha$ è *radice semplice*, Newton converge con *ordine 2*;
    - se $alpha$ è *radice multipla*, Newton converge con *ordine 1*.
  ])

=== Test d'arresto

Si vorrebbe arrestare il metodo quando $|x^((k)) - alpha| < epsilon$, ma questa quantità è incognita.

#definizione(titolo: "test sul residuo")[
  Ci si ferma quando $|f(x^((k)))| < epsilon$.
  - Se $|f'(alpha)| >> 1$ (funzione ripida), il test è molto restrittivo: garantisce $|x^((k)) - alpha| << epsilon$, cioè si lavora più del necessario.
  - Se $|f'(alpha)| << 1$ (funzione piatta), $|f(x^((k)))| < epsilon$ può valere anche con $|x^((k)) - alpha| >> epsilon$: il test è poco significativo.
  - Il test è affidabile solo se $|f'(alpha)| approx 1$.
]

#definizione(titolo: "test sull'incremento")[
  Ci si ferma quando $|x^((k)) - x^((k-1))| < epsilon$. Per Newton, se $f in C^2$, si dimostra (con il teorema di Lagrange) che
  $ |x^((k)) - x^((k-1))| approx |x^((k-1)) - alpha|, $
  quindi l'incremento è un *ottimo stimatore dell'errore*.
]

#algoritmo(titolo: "Newton")[
  Input: f, df, x0, tol, kmax #h(1em) Output: z, k, res \
  k = 0; err = tol + 1 \
  while k < kmax & err >= tol \
  #h(1.5em) xnew = x0 - f(x0)/df(x0) \
  #h(1.5em) err = |xnew - x0|; k = k+1; x0 = xnew \
  end \
  z = x0; res = f(z)
]
Basta tenere in memoria due valori, $x^((k))$ e $x^((k+1))$. Ogni iterazione richiede una valutazione di $f$ e una di $f'$.

== Metodo delle secanti

Se si può valutare $f(x)$ ma non si conosce $f'$ (ad esempio perché $f$ è una "scatola nera"), si sostituisce $f'(x^((k)))$ con il rapporto incrementale. Geometricamente si usa la retta secante $f$ nei punti di ascissa $x^((k-1))$ e $x^((k))$.

#chiave[
  $ x^((0)), x^((1)) "dati", quad x^((k+1)) = x^((k)) - f(x^((k))) / ((f(x^((k))) - f(x^((k-1)))) / (x^((k)) - x^((k-1)))), quad k >= 1 $
]

#teorema(titolo: "convergenza delle secanti",
  ipotesi: [
    - $f : I subset RR -> RR$, $f in C^1(I)$;
    - $x^((0)), x^((1)) in I(alpha)$, con $f'(x) != 0$ per ogni $x in I(alpha) without {alpha}$, sufficientemente vicini ad $alpha$.
  ],
  tesi: [
    Il metodo converge ad $alpha$. Se inoltre $f in C^2(I(alpha))$:
    - se $alpha$ è semplice, converge con ordine $p = (1 + sqrt(5))\/2 approx 1.618$;
    - se $alpha$ è multipla, converge con ordine 1.
  ],
  corpo: [Ogni iterazione richiede *una sola* nuova valutazione di $f$ e nessuna di $f'$. Il test d'arresto è sull'incremento.])

#esempio(titolo: "radici multiple (esmultiple)")[
  $f(x) = sin(x - 1) - 0.5 sin(2(x - 1))$ in $[-3, 3]$ ha una radice doppia $alpha_1 = 1$ e una semplice $alpha_2 = 1 - pi approx -2.1416$. Con tolleranza $10^(-8)$:
  - verso $alpha_1$ (doppia): Newton da $x^((0)) = 0.1$ impiega 43 iterazioni, secanti da $(0.1, 0.4)$ ne impiega 61. La convergenza è lineare;
  - verso $alpha_2$ (semplice): Newton da $x^((0)) = -1.5$ impiega 5 iterazioni, secanti da $(-1.5, -1.6)$ ne impiega 6.

  *Lettura del grafico* `semilogy` degli incrementi: una *retta* indica convergenza lineare, un *arco di parabola* (rivolto verso il basso) convergenza quadratica.
]

#esempio(titolo: [boa con Newton, dipendenza da $x^((0))$])[
  Con $x^((0)) = 0$ il metodo si arresta subito perché $f'(0) = 0$. Con $x^((0)) = 0.03$ converge a $0.06237758$ in 5 iterazioni. Con $x^((0)) = 0.01$ converge in 6 iterazioni, ma alla radice $0.14635950$, che non è quella cercata ed è fuori da $(0, 2R)$.
]

== Metodi di punto fisso

#definizione(titolo: "punto fisso")[
  Sia $phi : "dom"(phi) subset RR -> RR$. $alpha in "dom"(phi)$ è *punto fisso* di $phi$ se $phi(alpha) = alpha$.
  Ponendo $f(x) = phi(x) - x$, risolvere $phi(x) = x$ equivale a risolvere $f(x) = 0$.
]

Per trovare un punto fisso si può costruire $f(x) = phi(x) - x$ e usare i metodi precedenti, oppure iterare direttamente $phi$:
#chiave[
  $ x^((0)) "dato", quad x^((k+1)) = phi(x^((k))), quad k >= 0 $
]
Geometricamente si rimbalza tra la curva $y = phi(x)$ e la bisettrice $y = x$. Se $-1 < phi'(alpha) < 0$ le iterate oscillano attorno ad $alpha$ e convergono, se $0 < phi'(alpha) < 1$ convergono in modo monotono. Se $phi'(alpha) < -1$ oppure $phi'(alpha) > 1$, le iterate si allontanano da $alpha$.

#teorema(titolo: "Ostrowski",
  ipotesi: [
    - $phi in C^1(I)$, con $I$ intervallo di $RR$, e $alpha in I$ punto fisso di $phi$;
    - $|phi'(alpha)| < 1$.
  ],
  tesi: [
    Esiste un intorno $I_delta (alpha)$ tale che, per ogni $x^((0)) in I_delta (alpha)$, la successione $x^((k+1)) = phi(x^((k)))$ converge ad $alpha$ per $k -> oo$.
    Se inoltre $phi'(alpha) != 0$, la convergenza è di *ordine 1*:
    $ exists C > 0 : |x^((k+1)) - alpha| <= C |x^((k)) - alpha| quad forall k >= 0, quad "con" C approx |phi'(alpha)|. $
  ])

#teorema(titolo: "convergenza quadratica",
  ipotesi: [$phi in C^2(I)$, $alpha in I$ punto fisso, $phi'(alpha) = 0$.],
  tesi: [
    Il metodo di punto fisso converge ad $alpha$ (per $x^((0))$ vicino) con *ordine 2*:
    $ exists C > 0 : |x^((k+1)) - alpha| <= C |x^((k)) - alpha|^2 quad forall k >= 0. $
  ])

#teorema(tipo: "Proposizione", titolo: "Newton come metodo di punto fisso",
  ipotesi: [$alpha$ radice semplice di $f$ ($f(alpha) = 0$, $f'(alpha) != 0$), con $f in C^2$.],
  tesi: [
    Newton è il metodo di punto fisso con
    $ phi_N (x) = x - f(x) / (f'(x)). $
    $alpha$ è punto fisso di $phi_N$, perché $phi_N (alpha) = alpha - 0\/f'(alpha) = alpha$, e
    $ phi'_N (x) = 1 - (f'(x)^2 - f(x) f''(x)) / (f'(x)^2) = (f(x) f''(x)) / (f'(x)^2) quad => quad phi'_N (alpha) = 0. $
    Quindi Newton è un metodo di punto fisso di *ordine 2*.
  ],
  corpo: [*Attenzione*: il metodo delle secanti *non* è interpretabile come metodo di punto fisso, perché usa due iterate precedenti.])

#algoritmo(titolo: "punto fisso")[
  Input: phi, x0, tol, kmax #h(1em) Output: alpha, k (e il vettore ERR degli incrementi) \
  k = 0; err = tol + 1 \
  while k < kmax & err >= tol \
  #h(1.5em) xnew = phi(x0); err = |xnew - x0|; k = k+1; x0 = xnew \
  end \
  alpha = x0
]

#esempio(titolo: [calcolo di $sqrt(2)$, radice positiva di $f(x) = x^2 - 2$])[
  Si considerano tre funzioni di punto fisso che ammettono tutte $sqrt(2)$ come punto fisso:
  $ phi_1 (x) = -x^2/4 + x + 1/2, quad phi_2 (x) = -x^2 + x + 2, quad phi_3 (x) = x/2 + 1/x. $
  - $phi'_2(x) = -2x + 1$, quindi $phi'_2(sqrt(2)) = 1 - 2 sqrt(2) < -1$: $phi_2$ *non converge*.
  - $phi'_1(x) = 1 - x\/2$, quindi $phi'_1(sqrt(2)) = 1 - sqrt(2)\/2 approx 0.29 != 0$: convergenza *lineare*, 23 iterazioni con $x^((0)) = 1.5$ e tolleranza $10^(-12)$.
  - $phi'_3(x) = 1\/2 - 1\/x^2$, quindi $phi'_3(sqrt(2)) = 0$: convergenza *quadratica*, 5 iterazioni.

  Newton applicato a $f(x) = x^2 - 2$ dà $x^((k+1)) = x^((k)) - ((x^((k)))^2 - 2)\/(2 x^((k))) = x^((k))\/2 + 1\/x^((k)) = phi_3 (x^((k)))$: *Newton coincide con $phi_3$*.
]

== Radici di polinomi e comandi MATLAB

*Teorema fondamentale dell'algebra.* Un polinomio di grado $n$, $p_n (x) = a_1 x^n + dots + a_n x + a_(n+1)$, ha $n$ radici complesse contate con la loro molteplicità: $p_n (x) = (x - alpha_1) dots.h (x - alpha_n)$.

#algoritmo(titolo: "Newton-Hörner")[
  dato x0, q = p_n \
  for k = 1, ..., n \
  #h(1.5em) z = newton(q, dq, x0, tol, kmax); α_k = z \
  #h(1.5em) q(x) ← q(x)/(x − α_k) (deflazione); x0 = α_k \
  end
]
È implementato nel comando `roots(a)` di MATLAB, dove `a = [a_1, ..., a_(n+1)]`.

#teorema(tipo: "Stima", titolo: "stabilità nel calcolo delle radici",
  ipotesi: [$hat(alpha)$ è la radice calcolata numericamente di $f(x) = 0$.],
  tesi: [
    $ "radice semplice:" quad (|hat(alpha) - alpha|) / (|alpha|) <= C epsilon_M, quad quad "radice di molteplicità" m: quad (|hat(alpha) - alpha|) / (|alpha|) <= C root(m, epsilon_M). $
  ],
  corpo: [
    Per $p(x) = x^4 - 3x^3 - 3x^2 + 7x + 6$ (radici semplici 2 e 3, radice doppia $-1$), `roots` calcola le radici semplici con circa 15 cifre corrette e quella doppia con circa 8 (con una parte immaginaria spuria di $10^(-8)$). Per $(x - 1)^4$ l'errore è circa $epsilon_M^(1\/4) approx 10^(-4)$.
  ])

#table(columns: (auto, 1fr), inset: 4pt, stroke: 0.4pt + luma(180),
  [`[x, fval, exitflag] = fzero(f, x0)`], [radice vicino a `x0`; `fval` è il residuo, `exitflag < 0` indica che non si è raggiunta la convergenza. *Trova solo radici reali in cui $f$ cambia segno*: fallisce per $x^2 - 3x + 4$ (radici complesse) e per $(x-3)^2$ (radice doppia).],
  [`z = roots(a)`], [tutte le radici del polinomio di coefficienti `a`],
  [Newton/secanti con $x^((0)) in CC$], [convergono anche a radici complesse: per $x^2 - 3x + 4$ con $x^((0)) = -1 + i$ si ottiene $1.5 + 1.3229 i$ (8 iterazioni con Newton, 12 con secanti)],
  [`semilogy(errore)`], [storia di convergenza degli incrementi, da cui si legge l'ordine],
)

#nota(titolo: [scelta di $x^((0))$, esercizio sul diodo])[
  $f(V_d) = (V_"in" - V_d)\/R - I_s (e^(V_d \/ V_T) - 1)$, con $V_d in [0.4, 0.65]$, contiene un'esponenziale molto ripida. Il numero di iterazioni di Newton, e il fatto stesso che converga, dipendono molto da $x^((0))$ (si provano 0.5, 0.64 e 0.4). Conviene sempre disegnare $f$ prima di scegliere il dato iniziale.
]

== Domande di teoria possibili

#domanda[
  - *Metodo di Newton*: a cosa serve, come si formula e come si ricava, proprietà di convergenza (teorema, radici semplici e multiple), test d'arresto, generalizzazione ai sistemi e costo per iterazione.
  - Metodo di bisezione: ipotesi, algoritmo, stima del numero di iterazioni, pregi e difetti.
  - Definizione di ordine di convergenza. Ordini di bisezione, Newton, secanti e punto fisso.
  - Test d'arresto sul residuo e sull'incremento: quando sono affidabili?
  - Metodi di punto fisso: teorema di Ostrowski, convergenza quadratica, Newton come metodo di punto fisso.
]
