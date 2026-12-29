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



% da finire in realtà




%% ES2

df = @(t, y) [-4*y(1) - 6*y(2);
    3*y(1) - y(2) + exp(-cos(t))];

tspan = [0, 20];
y0 = [1; 1];
h = 0.01;
Nh = (tspan(2) - tspan(1))/h;
[tn,un] = rk4(df,tspan,y0,Nh);
y1 = un(:, 1);
y2 = un(:, 2);

figure(1); clf;
plot(tn, y1, 'LineWidth', 1.5); hold on;
plot(tn, y2, 'LineWidth', 1.5); grid on;
plot(tn, un, 'w--', 'LineWidth', 2);
legend('y1', 'y2', 'RK4');
xlabel('t');
title('Grafico delle funzioni y1 e y2 ottenute tramite RK4');

% 2.2
% devo trovare gli autovalori del sistema, togliendo il termine e^(−cos t)

A = [-4 -6;
     3  -1];

lambda = eig(A)
% -2.5000 + 3.9686i
% -2.5000 - 3.9686i

abs(eig(A)) % 4.6904 entrambi

z = - 1.5 + 2.1i;
h0 = abs(z)/abs(lambda(1)) % 0.5502

% Il sistema omogeneo e' y'=A*y con autovalori -2.5 +/- 3.97i.
% La semiretta da 0 verso lambda esce dalla regione di RK4 in circa
% -1.5+2.1i: h0 = |z|/|lambda| = 0.56. RK4 e' ass. stabile per h < h0.

dfom = @(t, y) [-4*y(1) - 6*y(2);
    3*y(1) - y(2)];

h1 = 0.5; h2 = 0.6;
tspan = [0, 50];
y0 = [1; 1];

Nhom1 = fix((tspan(2) - tspan(1))/h1);
Nhom2 = fix((tspan(2) - tspan(1))/h2);

[tnom1,unom1] = rk4(dfom, tspan, y0, Nhom1);
[tnom2,unom2] = rk4(dfom, tspan, y0, Nhom2);

figure(2); clf
subplot(1,2,1)
plot(tnom1, unom1(:,1), '.-', tnom1, unom1(:,2), '.-', 'LineWidth', 1.5)
grid on; xlabel('t'); legend('y1','y2'); title('RK4, h = 0.5')

subplot(1,2,2)
plot(tnom2, unom2(:,1), '.-', tnom2, unom2(:,2), '.-', 'LineWidth', 1.5)
grid on; xlabel('t'); legend('y1','y2'); title('RK4, h = 0.6')

% per h = 0.5 è assolutamente stabile mentre per h = 0.6 no, esplode.
% Questo conferma il punto 2.2 in quanto il limite era 0.5502

Nh5 = 20/0.5;
[tn5,un5] = rk4(df, [0,20], y0, Nh5);
figure(3); clf

subplot(2,1,1)
plot(tn, un(:,1), 'b', 'LineWidth', 2)
hold on; grid on
plot(tn5, un5(:,1), 'ro--', 'LineWidth', 1.2, 'MarkerSize', 5)
ylabel('y_1'); legend('h = 0.01', 'h = 0.5')
title('RK4: soluzione con passo piccolo e grande')

subplot(2,1,2)
plot(tn, un(:,2), 'b', 'LineWidth', 2)
hold on; grid on
plot(tn5, un5(:,2), 'ro--', 'LineWidth', 1.2, 'MarkerSize', 5)
ylabel('y_2'); xlabel('t'); legend('h = 0.01', 'h = 0.5')

% Con h = 0.5 RK4 e' assolutamente stabile: gli errori iniziali si
% smorzano e da t = 7 circa coincide con la soluzione a h = 0.01.
% Nella fase iniziale pero' e' poco accurato: il passo e' troppo grande.
% Le oscillazioni che restano sono dovute al termine exp(-cos(t)).