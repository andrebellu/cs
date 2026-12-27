clear;
clc;
addpath('../utilities');

%% ES1 - QUADRATURA

f = @(x) log(x + exp(-x));
a = -1; b = 4;
M = 50;                     % numero di intervalli, 51 punti
x = linspace(a, b, M+1);
y = f(x);

H = (b - a)/M;

It = trapz(x, y);           % integrale con trapezi
fprintf("Valore integrale calcolato con metodo dei trapezi %f \n", It);
fprintf("\n");

% per calcolare l'errore devo passare dalla formula:
% |I − I_T| ≤ (b − a)/12 · H² · max|f''|
% perchè non ho I_esatto, infatti è una stima non un calcolo esatto

syms x
fs  = log(x + exp(-x));
f2  = diff(fs, 2);
df2 = matlabFunction(f2);

xx  = linspace(a, b, 1000);  % genero linspace per calcolare max di f''
M2  = max(abs(df2(xx)));     % prendo max della norma

stima = (b - a)/12 * H^2 * M2;
fprintf('M = %d,   It = %.6f,   stima errore = %.3e\n', M, It, stima);
fprintf('\n');

% 1.2
tol    = 1e-5;
H_star = sqrt(12*tol  / ((b-a)*M2));
M_star = ceil((b - a) / H_star);

xs     = linspace(a, b, M_star+1);
It2    = trapz(xs, f(xs));
fprintf('M* = %d,   H* = %.4e,   It* = %.6f\n', H_star, M_star, It2);

% 1.3: le formule più accurate sono quelle di simpson composito o
% quadratura gaussiana.