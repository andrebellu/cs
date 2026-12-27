clear;
clc;
addpath('../utilities');

%% ES1

f  = @(x) atan(x).*(cos(x) - 1);
a  = -2*pi; b = 2*pi;
xx = linspace(a, b, 1000);
xt = linspace(a, b, 101); % linspace per gli errori!

nv = 6:2:20;
ERR  = zeros(size(nv));
ERRc = zeros(size(nv)); 

for i = 1:length(nv)
    n = nv(i);

    xn = linspace(a, b, n+1);
    pl = polyfit(xn, f(xn), n);
    l  = polyval(pl, xx);

    xs = -cos(pi*(0:n)/n);                    % Chebyshev su [-1, 1]
    xc = (b-a)/2*xs + (a+b)/2;                % portati su [a, b]
    pc = polyfit(xc, f(xc), n);               % come pl
    lc = polyval(pc, xx);                     % come l

    ERR(i)  = max(abs(f(xt) - polyval(pl, xt)));
    ERRc(i) = max(abs(f(xt) - polyval(pc, xt)));

    figure(1); clf;
    plot(xx, f(xx), 'b',   'LineWidth', 1.2); hold on;   % plot dell'originale
    plot(xx, l    , 'r--', 'LineWidth', 1.2);            % plot dell'interpolazione Lagrange, Equi
    plot(xx, lc   , 'g--', 'LineWidth', 1.2);            % plot dell'interpolazione Lagrange, Cheb

    plot(xn, f(xn), 'ro',  'MarkerFaceColor', 'r');
    plot(xc, f(xc), 'g^',  'MarkerFaceColor', 'g');

    grid on;

    legend('f', 'p_n su nodi equispaziati', 'p_n su nodi di Chebyshev', ...
       'nodi equispaziati', 'nodi di Chebyshev', 'Location', 'best');
    title(['n=', num2str(n)]);

    pause(0.3);
end

figure(2); clf
semilogy(nv, ERR, 'ro-', nv, ERRc, 'gs-', 'LineWidth', 1.5); grid on
legend('nodi equispaziati', 'nodi di Chebyshev', 'Location', 'southwest');
xlabel('n'); ylabel('E_n');

% Con i nodi equispaziati l'errore non tende a zero: resta di circa 0.65-0.94
% fino a n = 12 e poi cresce fino a circa 6.7 per n = 20. E' il fenomeno
% di Runge: p_n oscilla sempre di piu' vicino agli estremi di I.

% Con i nodi di Chebyshev l'errore decresce sempre, da 1.04 (n = 6) a
% circa 0.018 (n = 20), perche' i nodi sono piu' fitti agli estremi.

% I risultati riflettono la teoria: con nodi equispaziati la convergenza
% non e' garantita, mentre con nodi di Chebyshev, essendo f di classe
% C^inf su I, ||f - p_n||_inf -> 0 per n -> inf.