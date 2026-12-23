#import "../ambienti.typ": *
#set page(..pagina)
#show: stile
#set heading(numbering: none)
#show heading.where(level: 1): it => block(above: 1.4em, below: 0.7em, text(size: 14pt, weight: "bold", it.body))

#align(center)[
  #text(size: 18pt, weight: "bold")[Soluzioni — domenica 20 dicembre]
  #v(0.2em)
  Risultati di riferimento (doppia precisione, stessi algoritmi delle slide)
]

#nota[I tempi di C3 ed E2 dipendono dalla macchina: conta l'ordine di grandezza del rapporto, non i secondi.]

= Parte A

- *A1:* $bold(x) = (1, 1, 1, 1)^T$.
- *A2:* $bold(x) = (-1, 0, 1, 2)^T$.

Errori tipici: dimenticare `x = zeros(n,1)` (con un vettore riga il prodotto non torna), e in `backsub` usare `x(i+1:end)` su un `x` che non ha ancora la lunghezza giusta.

= Parte B

== B1
$ bold(x) = (2.737931034483, med 5.131034482759, med -3.386206896552, med 16.372413793103)^T $
in accordo con `A\b`. I moltiplicatori sono $m_21 = 0.2$, $m_31 = 0.3$, $m_41 = -0.3$, $m_32 = -0.375$, $m_42 = 0.0625$ e $m_43 = 0.25904$, tutti con modulo minore di 1 anche senza pivotazione (la prima colonna ha già il massimo in diagonale).

== B2
- $det(A) = 12 != 0$, ma i minori principali valgono $1$, $det mat(1, 1; 2, 2) = 0$ e $12$. Il teorema *non garantisce* la terminazione senza pivotazione.
- `meg(A,b)`: dopo il passo 1 la riga 2 è $(0, 0, -4)$, quindi $a_22 = 0$. Il moltiplicatore $m_32 = 3\/0 = $ `Inf` e tutto diventa `NaN`: si ottiene `x = [NaN; NaN; NaN]`. Lo scalare diviso zero *non* genera errore in MATLAB, quindi bisogna accorgersene da soli.
- `meg_pivot`: $bold(x) = (1, 1, 1)^T$, con moltiplicatori $m_21 = 2\/3$, $m_31 = 1\/3$ e $m_32 = 1\/2$ (al passo 1 si scambiano le righe 1 e 3).

== B3
#table(columns: (auto, 1.4fr, auto, 1fr), inset: 4pt,
  table.header([], [*$bold(x)$*], [*Errore rel.*], [*Moltiplicatori*]),
  [senza piv.], [$(-4.000000000000003, 6, 1)$], [$4.08$ (408%)], [$2$, $3$, $-3.38 dot 10^15$],
  [con piv.], [$(1 + 2 dot 10^(-15), 1 - 9 dot 10^(-16), 1)$], [$1.15 dot 10^(-15)$], [$2\/3$, $1\/3$, $1\/2$],
)
*Meccanismo:* dopo il passo 1 si ha $a_22 = 2 - 2(1 + 0.5 dot 10^(-15)) approx -10^(-15)$, per cancellazione (in macchina vale $-8.9 dot 10^(-16)$). $m_32 = a_32 \/ a_22$ diventa enorme e moltiplica valori già arrotondati, amplificando di circa $10^15$ un errore dell'ordine di $epsilon_M$: si ottiene un errore $O(1)$. Con la pivotazione $|m_(i k)| <= 1$ e l'amplificazione non c'è.

= Parte C

== C1
$ L = mat(1, 0, 0, 0; 0.2, 1, 0, 0; 0.3, -0.375, 1, 0; -0.3, 0.0625, 0.25904, 1), quad U = mat(10, 4, 3, -2; 0, 19.2, 19.4, -0.6; 0, 0, 10.375, 3.375; 0, 0, 0, -0.43675). $
`norm(L*U - A)` $= 0$ (o circa $10^(-15)$). Sotto la diagonale di $L$ ci sono esattamente i moltiplicatori di B1, e la soluzione coincide con quella di B1.

== C2
Matrice di B2:
$ P = mat(0, 0, 1; 0, 1, 0; 1, 0, 0), quad L = mat(1, 0, 0; 2\/3, 1, 0; 1\/3, 1\/2, 1), quad U = mat(3, 6, 4; 0, -2, -2\/3; 0, 0, 2), $
con $bold(x) = (1, 1, 1)^T$. `lu` di MATLAB dà la stessa $P$.

Sulla matrice di B1 *non ci sono scambi* ($P = I$): a ogni passo il pivot sulla diagonale è già il massimo in modulo della sua colonna (al passo 1: $|10| > |3|, |2|, |-3|$).

== C3
Stima teorica del rapporto: $(200 dot 2/3 n^3) \/ (2/3 n^3 + 400 n^2) approx 1.33 dot 10^11 \/ 1.07 dot 10^9 approx 125$. In MATLAB aspettati un vantaggio di *qualche decina di volte* per la versione con `lu`: il backslash è molto ottimizzato e multithread, quindi la teoria va presa come ordine di grandezza. Il punto da scrivere nel commento è che *la fattorizzazione non dipende dal termine noto*, quindi si fa una volta sola.

= Parte D

== D1
- Senza pivotazione (matrice di B1): `prod(diag(U))` $= 10 dot 19.2 dot 10.375 dot (-0.43675) = -870$, e `det(A)` $= -870.0000000000002$.
- Con pivotazione (matrice di B2): $P A = L U$ implica $det(P) det(A) = det(U)$. Qui `prod(diag(U))` $= -12$ e $det(P) = -1$ (un solo scambio), quindi $det(A) = -12 \/ (-1) = 12$. In generale $det(A) = plus.minus product u_(i i)$, con il segno dato dalla parità del numero di scambi.
- $A^(-1)$, prima riga: $(-0.04368, 0.03908, 0.10115, -0.35172)$. Deve coincidere con `inv(A)` a meno di circa $10^(-16)$.
- `X*b` dà la soluzione di B1. Il costo è $8/3 n^3$ contro $2/3 n^3$: *4 volte di più*, per non guadagnare nulla.

== D2
- Simmetrica: `norm(A - A')` $= 0$. Gli autovalori sono $0.0449$, $2.343$, $3.148$, $5.233$ e $9.231$, tutti positivi.
- Minori principali: $6, 17, 46, 55, 16$, tutti positivi, quindi è sdp per Sylvester.
- $bold(x) = (1, 2, 3, 4, 5)^T$.
- $r_11 = sqrt(6) = 2.449490$ e $r_12 = 1\/sqrt(6) = 0.408248$, che coincidono con `R(1,1)` e `R(1,2)`.

= Parte E

== E1
- `nnz(A)` $= 28$ e `nnz(U)` $= 55$: al passo 1 la riga 1, che è piena, viene combinata con tutte le altre e $U$ si riempie *completamente* nel triangolo superiore ($10 + 9 + dots + 1 = 55$).
- `colperm` restituisce `q = [2 3 4 5 6 7 8 9 10 1]`: la riga e la colonna piene vanno in *fondo*. La matrice permutata è "a freccia rovesciata", con la riga piena in basso. Il MEG non crea fill-in: `nnz(U)` $= 19$ (la diagonale più l'ultima colonna).
- Soluzione: $bold(x) approx (8.6117, -3.3059, -1.8706, -1.1529, -0.7223, -0.4353, -0.2302, -0.0765, 0.0431, 0.1388)^T$, uguale nei due casi una volta ricostruita con `x(q) = xp`.

== E2
- Memoria: `S` occupa circa 170 kB (8998 elementi non nulli), `F` occupa $3000^2 dot 8$ byte $= 72$ MB.
- Tempo: `S\b` richiede millisecondi, `F\b` decimi di secondo. Il backslash sparse riconosce la struttura a banda e non tocca gli zeri, mentre quello pieno fa una LU da $2/3 n^3 approx 1.8 dot 10^10$ operazioni.
