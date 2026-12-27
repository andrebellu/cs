clear; clc;
addpath("../utilities");

%% ES1. Metodo del gradiente

A = [ 6,  1, -2,  2,  1;
    1,  3,  1, -2,  0;
    -2,  1,  4, -1, -1;
    2, -2, -1,  4,  2;
    1,  0, -1,  2,  3 ];

b = [15;
      2;
      3;
     21;
     21];

xex = [1; 2; 3; 4; 5];

x0 = zeros(5,1);
tol = 1e-12; 
kmax = 500;

[x,res,k,~] = gradiente(A, b, x0, tol, kmax);

err_rel = norm(x - xex) / norm(xex); % 5.4185e-04
k % 500
res % 8.1855e-06 è ancora sopra a tol, quindi si è fermato perchè è arrivato al massimo di itereazioni possibili
err_rel

kmax2 = 5000;

[x2,res2,k2,resvec2] = gradiente(A, b, x0, tol, kmax2);

err_rel2 = norm(x2 - xex) / norm(xex); % 7.5233e-11
k2 % 2095
res2 % 9.9505e-13
err_rel2

figure(1); clf
semilogy(0:k2, resvec2, 'LineWidth', 1.5, 'DisplayName', 'Gradiente'); hold on
grid on; xlabel('k'); ylabel('||r^{(k)}|| / ||b||'); legend

% kmax=500: k=500=kmax e res=8.2e-6 > tol: il ciclo si e' fermato per il
% limite di iterazioni, NON per il test d'arresto (err rel 5.4e-4).
% kmax=5000: k=2095, res=9.95e-13 < tol, err rel 7.5e-11.
%
% Storia di convergenza (semilogy): dopo un calo rapido nelle prime ~10
% iterazioni, la curva e' una RETTA con pendenza molto piccola:
% convergenza lineare, con fattore di riduzione per passo vicino a 1.
% Infatti cond(A) ~ 205.5685 e (K-1)/(K+1) ~ 0.99: il gradiente guadagna
% pochissimo a ogni iterazione. La retta e' "seghettata": due direzioni
% consecutive sono ortogonali (d^(k+1) perp d^(k)), le iterate fanno
% zig-zag tra le isolinee di Phi e il residuo oscilla alternando passi
% migliori e peggiori.


%% ES2. Gradiente coniugato e confronto

% stessi dati esercizio precedente
A = [ 6,  1, -2,  2,  1;
    1,  3,  1, -2,  0;
    -2,  1,  4, -1, -1;
    2, -2, -1,  4,  2;
    1,  0, -1,  2,  3 ];

b = [15;
    2;
    3;
    21;
    21];

xex = [1; 2; 3; 4; 5];

x0 = zeros(5,1);
tol = 1e-12; 
kmax = 200;

[x,res,k,resvec] = gradiente_coniugato(A, b, x0, tol, kmax);

err_rel = norm(x - xex) / norm(xex); % 4.4728e-15
k % 5
res % 8.8352e-15
err_rel

figure(1);
semilogy(0:k, resvec, 'LineWidth', 1.5, 'DisplayName', 'Gradiente Coniugato'); hold on
grid on; xlabel('k'); legend

figure(2); clf
semilogy(0:k2, resvec2, 'o-', 0:k, resvec, 's-', 'LineWidth', 1.5); grid on
xlim([0 20]); xlabel('k'); ylabel('||r^{(k)}|| / ||b||')
legend('Gradiente', 'Gradiente coniugato')

% GC: k = 5 = n iterazioni, res = 8.8e-15, err rel = 4.5e-15.
% Gradiente: k = 2095 iterazioni per la stessa tolleranza.
% Stesso costo per iterazione (1 prodotto A*d), quindi il GC costa
% circa 400 volte meno.

% Perche': cond(A) ~ 206.
% - Gradiente: il fattore di riduzione per passo e' (K-1)/(K+1) ~ 0.99,
%   quindi la convergenza e' lineare e lentissima (retta quasi piatta).
% - GC: dipende da sqrt(K) ~ 14 invece che da K, e soprattutto, per A
%   sdp, termina in AL PIU' n = 5 iterazioni (aritmetica esatta): le
%   direzioni sono A-coniugate, cioe' una base di R^n, e il residuo al
%   passo n e' ortogonale a tutta la base, quindi nullo.
%   Qui succede proprio cosi': 5 iterazioni.

%% ES3. Quanto conta K(A)

nn = [25 50 100 200];
tol = 1e-8;
kmax = 200000;
COND = []; KS = []; KC = [];

for n = nn
    e = ones(n, 1);
    A = spdiags([-e, 2*e, -e], [-1, 0, 1], n, n);
    b = ones(n, 1);
    x0 = zeros(n, 1);

    [x,res,k,resvec] = gradiente(A, b, x0, tol, kmax);
    [~,~,kc,resvecc] = gradiente_coniugato(A, b, x0, tol, kmax);

    COND = [COND, cond(full(A))];
    KS = [KS, k];
    KC = [KC, kc];

end

% spdiags([numeri che voglio mettere], [posizione numeri], dimensione, dimensione)
% [posizione numeri]:
%   -1 sotto la diagonale principale
%    0 diagonale principale
%    1 sopra la diagonale principale


fprintf('\n    n        K(A)   sqrt(K)    it.grad   it.GC   grad/K   GC/sqrtK\n')
for i = 1:length(nn)
    fprintf('%5d %11.1f %9.1f %10d %7d %8.2f %9.2f\n', nn(i), COND(i), ...
        sqrt(COND(i)), KS(i), KC(i), KS(i)/COND(i), KC(i)/sqrt(COND(i)))
end

figure(3); clf
loglog(COND, KS, 'o-', COND, KC, 's-', 'LineWidth', 1.5); grid on
xlabel('K(A)'); ylabel('iterazioni'); legend('gradiente', 'GC', 'Location', 'northwest')

% Tridiagonale [-1 2 -1], b = ones, x0 = 0, tol = 1e-8.
%     n     K(A)   sqrt(K)   it.grad   it.GC   grad/K   GC/sqrt(K)
%    25    273.3     16.5      2524      13     9.24      0.79
%    50   1053.5     32.5      9762      25     9.27      0.77
%   100   4133.6     64.3     38458      50     9.30      0.78
%   200  16373.2    128.0    152572     100     9.32      0.78
%
% Per QUESTA matrice K(A) ~ n^2: raddoppiando n, K quadruplica.
% Gradiente: grad/K ~ 9.3 costante => le iterazioni crescono come K(A)
%   (raddoppio n -> x4 iterazioni), coerente con il fattore di
%   riduzione (K-1)/(K+1), che tende a 1 al crescere di K.
% GC: GC/sqrt(K) ~ 0.78 costante => le iterazioni crescono come
%   sqrt(K(A)) (raddoppio n -> x2 iterazioni), coerente con la stima
%   in c = (sqrt(K)-1)/(sqrt(K)+1). Qui il GC converge in n/2 passi,
%   sotto il limite teorico di n.
% Con n = 200 il gradiente fa ~1500 volte piu' iterazioni del GC, allo
% stesso costo per iterazione: per A sdp mal condizionata il GC e'
% sempre da preferire.
% Nel grafico loglog le due rette hanno pendenza 1 (gradiente) e
% 1/2 (GC).

%% ES4. Matrice non sdp

A = [ 6,   1,  -2,   2,   1;
    0,  -3,   3,  -2,   1;
    2, 0.5,   5,  -1,  -2;
    0,   1,   2,  -3,   2;
    0.5,  -1,   1, 0.4,   2];

b = [15;
    0;
    4;
    6;
    13.1];

if ~issymmetric(A)
    fprintf('la matrice non è simmetrica!\n')
end

x0 = zeros(5,1); tol = 1e-12; kmax = 500;
[xg,resg,kg,rvg] = gradiente(A,b,x0,tol,kmax);
[xc,resc,kc,rvc] = gradiente_coniugato(A,b,x0,tol,kmax);
[xb,resb,kb,rvb] = bcgstab(A,b,x0,tol,kmax);
fprintf('gradiente: k=%d res=%e\n', kg, resg)
fprintf('GC:        k=%d res=%e\n', kc, resc)
fprintf('bcgstab:   k=%d res=%e\n', kb, resb)
disp([xb, A\b]) % confronto bcgstab con il metodo diretto A\b

figure(4); clf
semilogy(0:kg, rvg, 0:kc, rvc, 0:kb, rvb, 'LineWidth', 1.5); grid on
legend('gradiente','GC','Bi-CGStab'); xlabel('k')

% A non simmetrica => non sdp: per gradiente e GC nessuna garanzia.
% Gradiente: k = kmax = 500, res = 4.7e152 -> DIVERGE (il residuo esplode
%   ma resta < realmax: si ferma per il limite di iterazioni).
% GC: k = 37, res = NaN -> DIVERGE. Il residuo arriva a Inf, poi NaN
%   (Inf/Inf); NaN > tol e' falso e il ciclo si ferma prima di kmax senza
%   errori. Fermarsi prima di kmax NON significa aver converso.
% Bi-CGStab: k = 5 (<= n), res = 8e-14, x = (1,2,3,4,5), uguale ad A\b:
%   e' il metodo giusto per una matrice non sdp.
% Regola: per capire se c'e' convergenza guardo SEMPRE res (non solo k).
