clear;
clc;
addpath(fullfile(fileparts(mfilename('fullpath')), 'utilities'));

%% Parte A - Equazioni scalari
%% A1 La boa: Newton e Secanti

% Parametri e impostazioni del metodo
R = 0.055;
pb = 0.6;
tol = 10^(-8);
kmax = 100;
a = -0.1;
b = 0.2;

% Definizione della funzione e della derivata
f = @(x) x.^3 - 3*R.*x.^2 + 4*R^3*pb;
df = @(x) 3*x.^2 - 6*R*x; % scrivo la derivata della funzione iniziale

% Grafico della funzione e retta tangente in x0 = 0.01
x = linspace(a, b, 500);
t = @(x) f(0.01) + df(0.01)*(x - 0.01);

figure(1); clf;
plot(x, f(x), 'b', 'LineWidth', 1.5); hold on; grid on;
plot([a b], [0 0], 'k')          % asse x
plot(x, t(x), 'r--')
xlabel('x'); ylabel('f(x)'); title('Boa')

% guardando il grafico le 3r sono circa in x1=-0.044 x2=0.065, x3=0.14

% Risoluzione con metodo di Newton
[z0, k0, res0] = newton(f, df, 0,    tol, kmax);
[z1, k1, res1] = newton(f, df, 0.03, tol, kmax);
[z2, k2, res2] = newton(f, df, 0.01, tol, kmax);

% Output dei risultati
fprintf('x0=0    -> z=%.10f  k=%d\n', z0, k0)
fprintf('x0=0.03 -> z=%.10f  k=%d\n', z1, k1)
fprintf('x0=0.01 -> z=%.10f  k=%d\n', z2, k2)
fprintf('df(0) = %g\n', df(0));

% x0=0    -> z=NaN  k=2
%   Il metodo di Newton non e' definito: f'(0)=0, quindi e' violata
%   l'ipotesi f'(x)~=0 in un intorno di alfa. Al primo passo
%   xnew = 0 - f(0)/0 = -Inf (f(0)>0); al secondo f(-Inf)/df(-Inf) = NaN.
%   Allora err=NaN e il test NaN>=tol e' falso, quindi il ciclo si ferma
%   senza errori: MATLAB restituisce NaN e bisogna accorgersene da soli.

% x0=0.03 -> z=0.0623775815  k=5
%   E' la radice cercata, in (0,2R)=(0,0.11). La convergenza e' rapida
%   (radice semplice, ordine 2).

% x0=0.01 -> z=0.1463595047  k=6
%   Newton converge, ma alla radice SBAGLIATA: 0.146 > 2R=0.11, quindi non
%   e' un'altezza fisicamente accettabile per la boa. In x0=0.01 f' e'
%   piccola e negativa, la tangente (in rosso nel grafico) e' quasi
%   orizzontale e taglia l'asse x in x1 ~ 0.138, vicino alla terza radice,
%   verso cui il metodo converge. x0 non era "sufficientemente vicino" ad
%   alfa, come richiede il teorema di convergenza: la convergenza di Newton
%   e' solo locale.

% 0.01 - f(0.01)/df(0.01) = 0.1379 = x1

% Risoluzione con metodo delle secanti
x0_sec=0.03;
x1_sec=0.05;

[zero,res,niter,ERR] = secant(f, x0_sec, x1_sec, tol, kmax);

fprintf('La radice trovata si trova in x=%0.10f, in %d iterazioni\n', zero, niter);
% Secanti con (x0,x1)=(0.03,0.05): z=0.0623775815 in 5 iterazioni.
%   Stessa radice e stesso numero di iterazioni di Newton con x0=0.03.
%   In teoria Newton ha ordine 2 e le secanti (1+sqrt(5))/2 ~ 1.618, ma con
%   cosi' poche iterazioni la differenza non si nota. In compenso le
%   secanti non richiedono f': ogni iterazione costa 1 sola valutazione di
%   f, contro f e f' di Newton.

%% A2 Punto fisso contro Newton sulla stessa equazione

% Parametri e impostazioni del metodo
g = @(x) exp(-x);
alpha = 0.567;

% g' = -exp(-x)