clear;
clc;
addpath('../utilities');

%% ES2.1
al = 1.5;
f1 = @(x1, x2) exp(x1.^2 + x2.^2) - 2;
f2 = @(x1, x2) exp(x1.^2 - x2.^2) - al;

[X1, X2] = meshgrid(-2:0.01:2);        % griglia di punti nel piano
z1 = f1(X1, X2);                       % valori di f1 su tutta la griglia
z2 = f2(X1, X2);

figure(1); clf
contour(X1, X2, z1, [0 0], 'b', 'LineWidth', 2); hold on;
contour(X1, X2, z2, [0 0], 'r', 'LineWidth', 2);
grid on; 
xlabel('x_1'); ylabel('x_2'); 
legend('f_1 = 0', 'f_2 = 0');

% le radici sono 4, guarda le intersezioni tra le due curve

al = 1.5;
F  = @(x) [exp(x(1)^2 + x(2)^2) - 2;
           exp(x(1)^2 - x(2)^2) - al];

JF = @(x) [2*x(1)*exp(x(1)^2 + x(2)^2),   2*x(2)*exp(x(1)^2 + x(2)^2);
           2*x(1)*exp(x(1)^2 - x(2)^2),  -2*x(2)*exp(x(1)^2 - x(2)^2)];

x0 = [0.4 0.4];
tol = 1e-8;
kmax = 100;

[zero,k,res,ERR]=newtonsys(F,JF,x0,tol,kmax);
figure(1); clf;
semilogy(1:k, ERR, '-^w', 'DisplayName', 'errore', 'LineWidth', 1.5, 'MarkerSize', 8);
xlabel("K: numero iterazioni");
ylabel("Errore");
grid on;

% Newton converge in 6 iterazioni a z = (0.7412, 0.3793).
% Osservato: nel grafico semilogy la curva degli errori e' sempre piu'
% ripida e i rapporti ERR(k+1)/ERR(k)^2 si stabilizzano su circa 1.4,
% quindi l'ordine e' 2 (convergenza quadratica).
% Teoria: det(JF(z)) = -6.75 ~= 0, quindi la radice e' semplice e Newton,
% per x0 sufficientemente vicino a z, converge con ordine 2.
% Il risultato numerico conferma la teoria.