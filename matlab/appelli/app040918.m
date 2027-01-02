clear;
clc;
addpath('../utilities');
%% ES2
f = @(x) sqrt(4 - x.^2) + cos(pi*x);        % dominio [-2, 2]
a = 0; b = 2;
xx = linspace(a, b, 1000);

% 2.1
xn = linspace(a, b, 51);                    % 51 nodi = 50 intervalli
p = interp1(xn, f(xn), xx);
err = max(abs(f(xx) - p))                   % 0.1017

figure(1); clf
plot(xx, f(xx), 'c-', 'LineWidth', 1.5); hold on; grid on
plot(xx, p, 'r--', 'LineWidth', 1.5)
xlabel('x'); ylabel('y')
title('f e interpolatore lineare composito, 51 nodi')
legend('f', 'p_1^c', 'Location', 'southwest')

figure(2); clf
plot(xx, abs(f(xx) - p), 'r', 'LineWidth', 1.5); grid on
xlabel('x'); ylabel('|f - p_1^c|')
title('Errore punto per punto, 51 nodi')
% La differenza massima (0.1017) e' vicino a x = 2, in circa x = 1.99.
% Li' f' tende a -infinito: la curva diventa verticale e un segmento non
% riesce a seguirla. f non e' di classe C^2 su [0,2], quindi la stima
% H^2/8*max|f''| non vale.

% 2.2
LPT = 10:10:500;
H = (b - a)./LPT;                             % distanza tra due nodi
ERR = [];
for n = LPT
    xnn = linspace(a, b, n+1);
    pn = interp1(xnn, f(xnn), xx);
    ERR = [ERR, max(abs(f(xx) - pn))];
end

figure(3); clf
loglog(H, ERR, 'c-', 'LineWidth', 2); hold on; grid on
loglog(H, sqrt(H), '--', 'Color', [1 0.5 0], 'LineWidth', 2)
loglog(H, H,    'm--', 'LineWidth', 1.2)
loglog(H, H.^2, 'g--', 'LineWidth', 1.2)
loglog(H, H.^3, 'r--', 'LineWidth', 1.2)
xlabel('H'); ylabel('max |f - p_1^c|')
title('Errore di interpolazione al variare di H')
legend('errore', 'H^{1/2}', 'H', 'H^2', 'H^3', 'Location', 'southeast')

% Gli errori non tendono a zero come H^2, e nemmeno come H: la curva e'
% quasi parallela ad H^(1/2), quindi l'ordine e' circa 1/2.
% L'ordine 2 richiede f di classe C^2, ma in x = 2 f' tende a -infinito.

% stima con ciclo
N = 1:1:100;
c = -1; d = 1;
tol = 1e-3;
xxn = linspace(c, d, 1000);
for n = N
    xnn = linspace(c, d, n+1);
    pn = interp1(xnn, f(xnn), xxn);
    if max(abs(f(xxn) - pn)) < tol
        fprintf('Tolleranza rispettata, n= %d\n', n); % 72
        break
    end
end

% stima con formula
% err = h^2/8 * max(abs(f''))
% (err * 8 / max)^1/2

syms x
ff = sqrt(4 - x^2) + cos(pi*x);
dff2 = diff(ff, 2);
df2 = matlabFunction(dff2);

H_star = sqrt((tol * 8)/max(abs(df2(xxn))));
M = ceil((d-c)/H_star) % 73

nodi = M + 1           % 74
% Su [-1,1] f e' di classe C^2, quindi vale la stima H^2/8*max|f''|:
% servono 73 intervalli, cioe' 74 nodi. 
% Sperimentalmente ne bastano 72 (73 nodi), 
% perche' la stima e' un caso peggiore.