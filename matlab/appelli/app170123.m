% Tema esame 17-01-2023

clear;
clc;
addpath('../utilities');

%% ES1. Interpolazione

f = @(x) exp(-x .* cos(pi*x));
a = -3; b = 1;

% ES1.1 Polinomio globale di Lagrange

xx = linspace(a, b, 1000);
nv = 4:16;
ERR = [];

for j = 1:length(nv)
    n  = nv(j);
    xn = linspace(a, b, n+1);

    % polyfit costruisce il polinomio. Prende dei punti e trova i coefficienti
    c = polyfit(xn, f(xn), n);

    % polyval usa il polinomio. Prende i coefficienti e valuta il polinomio dove vuoi 
    pn = polyval(c, xx);

    ERR(j)  = max(abs(f(xx) - pn));
    fprintf('n = %2d   ||f - p_n||_inf = %.3e\n', n, ERR(j));

    figure(1); clf;
    plot(xx, f(xx), 'b', 'LineWidth', 1.2); hold on; % plot dell'originale
    plot(xx, pn, 'r--', 'LineWidth', 1.2);           % plot dell'interpolazione
    plot(xn, f(xn), 'wo', 'MarkerFaceColor', 'w');

    grid on; 

    legend('f', 'p_n', 'nodi');
    title(['n = ', num2str(n)]);

    pause(0.3);
end

figure(2); clf;
semilogy(nv, ERR, 'w*-', 'MarkerSize', 10); grid on;
legend('Curva degli errori');
xlabel('n'); 
ylabel('||f - p_n||_\infty');

% Gli errori ||f - p_n||_inf non tendono a zero al crescere di n: oscillano
% e nel complesso crescono (da ~7 per n=4 a ~49 per n=16, mentre
% max|f| ~ 7.6).

% Il grafico di p_16 mostra che il polinomio approssima bene f al centro
% dell'intervallo, ma presenta forti oscillazioni vicino agli estremi
% (soprattutto vicino a x = -3), dove si concentra l'errore.
% Per ridurre l'errore si possono usare i nodi di Chebyshev oppure
% l'interpolazione composita (punto 1.2).

%% ES1.2

% Calcolare n̄ dalla stima
% La stima è ‖f − p₁ᶜ‖∞ ≤ (1/8) H² ‖f″‖∞, e vuoi che sia ≤ 10⁻¹. 
% Ricavi H: H ≤ √( 8 · 10⁻¹ / ‖f″‖∞ )
% Poi passi dai sottointervalli ai nodi. Con n̄ nodi equispaziati su [a, b] 
% ci sono n̄ − 1 sottointervalli, quindi H = (b − a)/(n̄ − 1).

% Da qui n̄ − 1 ≥ (b − a)/H, cioè n̄ = ⌈(b − a)/H⌉ + 1.

% Arrotondi per eccesso, altrimenti H viene troppo grande.

g   = @(x) exp(-x*cos(pi*x));

syms x;
g2  = diff(g, x, 2);
dg2 = matlabFunction(g2);