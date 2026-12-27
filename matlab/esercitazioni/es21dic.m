clear;
clc;
addpath('../utilities');

%% ES1. Quando il MEG si ferma

fprintf("\nESERCIZIO 1\n");

A = [1 1 3; 2 2 2; 3 6 4];
b = [5; 6; 13];

% Il teorema dice che se tutti i minori principali sono non nulli, 
% allora il MEG termina. Se un minore è nullo il teorema non garantisce
% niente: in questo caso il MEG si blocca davvero, 
% ma non sarebbe obbligatorio.

% Verifica i determinanti dei minori principali di testa della matrice.
minorDeterminants = arrayfun(@(k) det(A(1:k, 1:k)), 1:size(A, 1));
disp(minorDeterminants);

% 1     0    12     => il secondo minore è singolare!

x = meg(A, b);

disp(x);

% k=1 i=2 mik=2
% k=1 i=3 mik=3
% devo usare la pivotazione

x2 = meg_pivot(A, b);

disp(x2);

% k=1 i=2 mik=0.666667
% k=1 i=3 mik=0.333333
% k=2 i=3 mik=0.5

% det(A) = 12 ~= 0, ma il minore principale di ordine 2 e' nullo: il
% teorema di terminazione (condizione sufficiente) NON garantisce che il
% MEG senza pivotazione termini.
% Infatti dopo il passo 1 (m21 = 2, m31 = 3) la riga 2 diventa (0,0,-4):
% a22 = 0. Al passo 2 meg.m se ne accorge (controllo A(k,k)==0), stampa
% "minore singolare" e restituisce x = [].
% (Senza quel controllo si avrebbe m32 = 3/0 = Inf e x = NaN, senza errori.)
%
% Con pivotazione: al passo 1 si scambiano R1 e R3 (|3| e' il massimo
% della prima colonna). I moltiplicatori 2/3, 1/3, 1/2 hanno tutti modulo
% <= 1 e x = (1,1,1). Poiche' det(A) ~= 0, il MEG con pivotazione termina
% sempre.

%% ES2. espivot

fprintf("\nESERCIZIO 2\n");

A = [1, 1 + 0.5*10^(-15), 3;
    2, 2, 20;
    3, 6, 4];

b = [5 + 0.5*10^(-15);
    24;
    13];

xes = [1;
       1;
       1];

format long e
x  = meg(A, b)
x2 = meg_pivot(A, b)
format short 

fprintf('errore senza pivot: %e\n', norm(x - xes)/norm(xes))
fprintf('errore con pivot:   %e\n', norm(x2 - xes)/norm(xes))

% SENZA pivotazione: x = (-4, 6, 1), errore relativo 4.08 (408%).
% Moltiplicatori: m21 = 2, m31 = 3, m32 = -3.38e15.
% Meccanismo: al passo 1, a22 = 2 - 2*(1 + 0.5e-15) ~ -1e-15, quasi zero per
% CANCELLAZIONE (sottrazione di numeri quasi uguali). Non e' esattamente 0,
% quindi il controllo A(k,k)==0 di meg.m NON scatta e il metodo prosegue
% senza avvisi. Poi m32 = a32/a22 ~ -3.4e15 moltiplica valori a2j gia'
% affetti da arrotondamento (errore ~ eps ~ 1e-16): l'errore viene
% amplificato di ~1e15 e diventa O(1).
%
% CON pivotazione: x = (1,1,1) a meno di 1e-15, errore relativo 1.15e-15
% (dell'ordine di eps). I moltiplicatori 2/3, 1/3, 1/2 hanno modulo <= 1 e
% non amplificano gli errori.
%
% Conclusione: la pivotazione serve anche quando il MEG terminerebbe
% comunque, e il backslash di MATLAB la usa sempre.

% un pivot piccolo è pericoloso quanto un pivot nullo, ma nessuno te lo 
% segnala: il programma non si ferma e non dà avvisi, 
% semplicemente restituisce un risultato sbagliato.

%% ES3. LU di MATLAB con pivotazione

fprintf("\nESERCIZIO 3\n");

A = [1 1 3; 2 2 2; 3 6 4];
b = [5; 6; 13];
c = [1; 0; 0];

[L, U, P] = lu(A);

disp(P);

fprintf('norma: %.10f \n', norm(L*U - P*A));

y = L\(P*b);
x = U\y;

fprintf('residuo per b: %.10e\n', norm(A*x - b));
fprintf('soluzione per b:\n');
disp(x);

% P = [0 0 1; 0 1 0; 1 0 0]: righe 1 e 3 scambiate (al passo 1 il pivot di
% modulo massimo nella prima colonna e' 3, in riga 3). Al passo 2 nessuno
% scambio.
% norm(L*U - P*A) = 0: la fattorizzazione e' esatta, L*U = P*A.
% Soluzione: Ax = b <=> PAx = Pb <=> LUx = Pb <=> L y = P b, U x = y.

% Secondo termine noto c: riuso L, U, P senza rifattorizzare, perche' la
% fattorizzazione dipende solo da A e non dal termine noto.
% Costo: la LU (2/3 n^3) si fa UNA volta; ogni sistema in piu' costa solo
% 2n^2 (due sistemi triangolari) invece di 2/3 n^3 + 2n^2.
% Con m termini noti: 2/3 n^3 + 2mn^2 (LU) contro m*2/3 n^3 (MEG ripetuto).

yC = L\(P*c);
xC = U\yC;

fprintf('residuo per c: %.10e\n', norm(A*xC - c));
fprintf('soluzione per c:\n');
disp(xC);

% Determinante: PA = LU => det(P)det(A) = det(L)det(U) = 1*prod(diag(U)).
% prod(diag(U)) = 3*(-2)*2 = -12, ma det(A) = 12: il segno e' sbagliato
% perche' ogni scambio di righe cambia il segno del determinante.
% det(P) = -1 (un solo scambio), quindi det(A) = det(P)*prod(diag(U)) = 12.
% (det(P) = +-1, quindi moltiplicare o dividere per det(P) e' lo stesso.)

detA = det(A);
detAconP = det(P)*prod(diag(U));

fprintf('det(A): %.10f\n', detA);
fprintf('det(A) da LU: %.10f\n', detAconP);
fprintf('errore determinanti: %.10e\n', abs(detA - detAconP));

%% ES4. Cholesky

fprintf("\nESERCIZIO 4\n");

A = [6,  1, -2,  2,  1;
    1,  3,  1, -2,  0;
    -2,  1,  4, -1, -1;
    2, -2, -1,  4,  2;
    1,  0, -1,  2,  3];

b = [15; 2; 3; 21; 21];

% A è simmetrica?
if norm(A - A') == 0
    fprintf('la matrice è simmetrica\n')
else
    fprintf('la matrice non è simmetrica\n')
end

% controllo se la matrice è sdp tramite gli autovalori e tramite i minori
lambda = eig(A);
disp(lambda')
minori = arrayfun(@(k) det(A(1:k,1:k)), 1:size(A,1));
disp(minori)
if all(lambda > 0) && all(minori > 0)
    fprintf('la matrice e'' definita positiva\n');
    R = chol(A);
    y = R'\b;
    x = R\y;
    disp(x')
    fprintf('residuo: %e\n', norm(A*x - b));
    fprintf('R(1,1) = %f,  sqrt(a11) = %f\n', R(1,1), sqrt(A(1,1)))
    fprintf('R(1,2) = %f,  a12/r11   = %f\n', R(1,2), A(1,2)/R(1,1))
else
    fprintf('la matrice non e'' definita positiva\n');
end

% A e' simmetrica (norm(A-A') = 0) e definita positiva: autovalori
% 0.045, 2.34, 3.15, 5.23, 9.23 tutti > 0; minori principali 6, 17, 46,
% 55, 16 tutti > 0 (Sylvester). Quindi A e' sdp ed esiste R triangolare
% superiore con R'R = A (Cholesky).
% Soluzione: x = (1,2,3,4,5). Residuo ~1e-15.
% Costo: Cholesky ~1/3 n^3, cioe' meta' della LU (2/3 n^3), perche'
% sfrutta la simmetria: si calcola solo R e non due fattori distinti.
% Verifica: r11 = sqrt(6) = 2.449490, r12 = a12/r11 = 1/sqrt(6) = 0.408248.

%% ES5. spdiags e formato sparse

fprintf("\nESERCIZIO 5\n");

n = 3000; e = ones(n, 1);
S = spdiags([-e 2*e -e], [-1 0 1], n, n);
F = full(S); b = ones(n,1);

spy(S)

whos S F

fprintf('nnz(S) = %d su %d elementi (%.2f%% non zero)\n', ...
    nnz(S), numel(S), 100*nnz(S)/numel(S));

tic;
x1 = S\b;
toc;

tic;
x2 = F\b;
toc;

% cond per matrici normali condest per matrici sparse
condest(S)

% Memoria: S (sparse) 168 kB, F (full) 72 MB, circa 430 volte di meno.
% S memorizza solo i nnz = 8998 elementi (0.1% del totale) con i loro
% indici; F memorizza tutti i 3000^2 = 9e6 elementi, zeri compresi
% (8 byte ciascuno).
% Tempo: S\b ~8e-5 s, F\b ~1.6e-2 s, circa 200 volte piu' veloce. Il
% backslash sparse lavora solo sui nnz e sfrutta la struttura a banda
% (costo ~n); su F fa una fattorizzazione su tutta la matrice, con costo
% ~n^3 (Cholesky, perche' A e' sdp).
% norm(x1 - x2) ~ 1e-10: stessa soluzione.
% cond(S) da' errore: cond (come norm(.,2) ed eig) non accetta matrici
% sparse. Alternative: cond(full(S)), se la memoria lo permette, oppure
% condest(S), che e' una STIMA di K(A) in norma 1: ~4.5e6.
% Una matrice tridiagonale cosi' e' tipica dei temi d'esame (differenze
% finite): si costruisce sempre con spdiags, mai con cicli.