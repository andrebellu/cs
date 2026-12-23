#import "../ambienti.typ": *

= Condizionamento di matrici e stima a priori dell'errore

Il numero di condizionamento $K(A)$ misura quanto un errore sui dati ($A$ e $bold(b)$) può *amplificarsi* sulla soluzione di $A bold(x) = bold(b)$. Vale per *ogni* metodo risolutivo, diretto o iterativo, e regola anche la velocità di convergenza dei metodi del gradiente e del gradiente coniugato (capitolo 6).

== Norme di matrice

#definizione(titolo: "norma di matrice")[
  Una norma di matrice è una funzione $norm(dot) : RR^(n times n) -> RR^+ = {x in RR : x >= 0}$ tale che
  + $norm(A) >= 0$ per ogni $A$, e $norm(A) = 0 <=> A = 0$ (positività);
  + $norm(alpha A) = |alpha| norm(A)$ per ogni $A$ e ogni $alpha in RR$ (omogeneità);
  + $norm(A + B) <= norm(A) + norm(B)$ per ogni $A, B$ (disuguaglianza triangolare).
]

#table(columns: (auto, 1fr, auto), inset: 5pt,
  table.header([*Norma*], [*Definizione*], [*MATLAB*]),
  [infinito], [$norm(A)_oo = max_(1 <= i <= n) sum_(j=1)^n |a_(i j)|$: massima somma dei moduli *per riga*], [`norm(A,inf)`],
  [uno], [$norm(A)_1 = max_(1 <= j <= n) sum_(i=1)^n |a_(i j)|$: massima somma dei moduli *per colonna*], [`norm(A,1)`],
  [due], [$norm(A)_2 = sqrt(rho(A^T A))$], [`norm(A)`],
)

#definizione(titolo: "raggio spettrale")[
  Per $B in RR^(n times n)$, con autovalori $lambda_i (B)$:
  $ rho(B) = max_(1 <= i <= n) |lambda_i (B)|. $
  Nel piano complesso è il raggio del più piccolo cerchio centrato nell'origine che contiene tutti gli autovalori di $B$.
]

== Numero di condizionamento

#definizione(titolo: "numero di condizionamento")[
  Sia $norm(dot)$ una norma di matrice e $A in RR^(n times n)$ non singolare. Il *numero di condizionamento* di $A$ rispetto a quella norma è
  #chiave[$ K(A) = norm(A) dot norm(A^(-1)), quad K(A) >= 1. $]
  $K(A) >= 1$ perché $1 = norm(I) = norm(A A^(-1)) <= norm(A) norm(A^(-1))$ (per le norme indotte, come le tre della tabella). Matrici con $K(A) >> 1$ si dicono *mal condizionate*.
]

In MATLAB: `cond(A)` calcola $K_2 (A)$ e `cond(A,1)`, `cond(A,inf)` le altre norme. *Non* accetta matrici sparse: per quelle si usa `condest(A)`, una stima di $K_1 (A)$ (oppure `cond(full(A))` se la matrice entra in memoria).

== Stima a priori dell'errore

*Il problema.* Si vuole $bold(x)$ tale che $A bold(x) = bold(b)$ ($bold(x)$ = soluzione esatta). In realtà si lavora con dati perturbati, ad esempio dagli errori di rappresentazione:
$ hat(A) = A + delta A, quad hat(bold(b)) = bold(b) + delta bold(b), $
e si trova $hat(bold(x))$, soluzione del sistema perturbato $hat(A) hat(bold(x)) = hat(bold(b))$. Si vuole stimare l'errore relativo $norm(bold(x) - hat(bold(x))) \/ norm(bold(x))$ *senza conoscere* né la soluzione esatta $bold(x)$ né quella calcolata $hat(bold(x))$.

#teorema(titolo: "stima a priori",
  ipotesi: [
    - $A in RR^(n times n)$ non singolare, $bold(b) in RR^n$;
    - perturbazioni $delta A$, $delta bold(b)$ con $norm(delta A)_2 < 1 \/ norm(A^(-1))_2$.
  ],
  tesi: [
    #chiave[$ (norm(bold(x) - hat(bold(x)))_2) / (norm(bold(x))_2) <= K(A) ((norm(delta A)_2) / (norm(A)_2) + (norm(delta bold(b))_2) / (norm(bold(b))_2)) $]
  ],
  corpo: [
    $K(A)$ è un *fattore di amplificazione* dell'errore sui dati: l'errore relativo sulla soluzione può arrivare a $K(A)$ volte l'errore relativo sui dati. La stima vale *per qualunque metodo* (diretto o iterativo), perché riguarda il problema e non l'algoritmo.
  ])

#esempio(titolo: "lettura della stima")[
  Se gli errori sui dati sono solo quelli di rappresentazione, $norm(delta A)_2 \/ norm(A)_2 + norm(delta bold(b))_2 \/ norm(bold(b))_2 approx 10^(-16)$, e $K(A) approx 10^5$, allora
  $ (norm(bold(x) - hat(bold(x)))_2) / (norm(bold(x))_2) lt.tilde 10^5 dot 10^(-16) = 10^(-11). $
  *Regola pratica:* con dati esatti fino alla precisione di macchina, si perdono circa $log_10 K(A)$ cifre significative. Con $K(A) approx 10^(16)$ non resta nessuna cifra affidabile.
]

#nota(titolo: "conseguenze")[
  - Conviene lavorare con matrici con $K(A)$ basso ed *evitare matrici mal condizionate*: nessun algoritmo, per quanto stabile, recupera le cifre che il problema stesso perde.
  - Non va confuso con la *stabilità dell'algoritmo*. La pivotazione (capitolo 4) evita che sia il MEG ad amplificare gli errori; $K(A)$ misura invece quanto è sensibile il *problema*. In espivot la matrice ha $K_2 (A) approx 63$, quindi non è mal condizionata: l'errore del 408% era tutto colpa dell'algoritmo senza pivotazione.
  - Esempio dal laboratorio: la tridiagonale `spdiags([-e 2*e -e],[-1 0 1],n,n)` con $n = 3000$ ha `condest` $approx 4.5 dot 10^6$, quindi ci si aspetta di perdere circa 6–7 cifre nel caso peggiore.
]

== Il legame con i metodi iterativi

$K(A)$ governa anche la velocità dei metodi del gradiente e del gradiente coniugato per $A$ sdp (dettagli nel capitolo 6):
- *gradiente:* l'errore si riduce a ogni passo almeno del fattore $rho = (K(A) - 1) \/ (K(A) + 1)$, con $0 <= rho < 1$. Più $K(A)$ è vicino a 1, più $rho$ è piccolo e la convergenza veloce; se $K(A)$ cresce, $rho -> 1$ e la convergenza diventa lentissima;
- *gradiente coniugato:* conta $sqrt(K(A))$ al posto di $K(A)$. Sperimentalmente, fissata la tolleranza, il numero di iterazioni è proporzionale a $sqrt(K(A))$.

== Domande di teoria possibili

#domanda[
  - Definire norma di matrice, le norme $oo$, 1, 2 e il raggio spettrale.
  - Definire il numero di condizionamento di una matrice. Perché $K(A) >= 1$? Cosa significa "matrice mal condizionata"?
  - *Stima a priori dell'errore* nella risoluzione di un sistema lineare: enunciato con ipotesi e tesi, e interpretazione di $K(A)$ come fattore di amplificazione. Esempio numerico.
  - Che differenza c'è tra un problema mal condizionato e un algoritmo instabile?
  - Come si calcola $K(A)$ in MATLAB, anche per matrici sparse?
]
