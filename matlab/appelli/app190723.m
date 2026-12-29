clear;
clc;
addpath('../utilities');

%% ES2

f = @(x) sqrt(1 - x.^2);
a = -.8; b = .8;
xx = linspace(a, b, 10000);

figure(1); clf;
plot(xx, f(xx), 'LineWidth', 1.5); hold on;
grid on;

% Errore ≤ C * H^2 * max|f''|
tol = 1e-3;
C = 0.125;

syms x
ff  = sqrt(1 - x^2);
ff2 = diff(ff, 2);
df2 = matlabFunction(ff2);

H = sqrt(tol/(C * max(abs(df2(xx)))));
M = ceil((b-a)/H);
N = M + 1                      % 40

xn  = linspace(a, b, N);
yn  = f(xn);                   % N nodi
y1  = interp1(xn, yn, xx);     % valori della spezzata nei punti fitti xx

plot(xx, y1, 'r--');
scatter(xn, yn);

% 2.1: dalla stima C*H^2*max|f''| <= 1e-3 ricavo H = 0.0416, quindi
% 39 intervalli e N = 40 punti. L'errore vero e' 8.6e-4 < 1e-3.

ERR = [];
Hv  = [];
for n=10:10:1000
    xnn  = linspace(a, b, n);
    ynn  = f(xnn); 
    y1n  = interp1(xnn, ynn, xx);

    ERR = [ERR, max(abs(f(xx) - y1n))];
    Hv = [Hv, (b-a)/(n-1)];    % n nodi ma n-1 intervalli
end

figure(2); clf
loglog(Hv, ERR, 'w', 'LineWidth', 2)
hold on; grid on
loglog(Hv, Hv, 'y--', 'LineWidth', 1)
loglog(Hv, Hv.^2, 'g--', 'LineWidth', 1)
loglog(Hv, Hv.^3, 'r--', 'LineWidth', 1)
legend('errore', 'H', 'H^2', 'H^3');
xlabel('H'); ylabel('errore')

% 2.2: l'errore tende a 0 ed e' parallelo ad H^2: ordine 2, come
% predetto dalla teoria, perche' f e' C^2 in [-0.8,0.8].

x2 = linspace(-2, 2, 10000);
figure(3); clf;
plot(x2, f(x2), 'LineWidth', 1.5); hold on;
grid on;

df2([0.8 0.9 0.99 0.999 1])
%  -0.0005   -0.0012   -0.0356   -1.1189   -Inf

% 2.3: in x=-1 e x=1 f ha tangente verticale: non e' derivabile e f'' e'
% illimitata, quindi f non e' C^2([-1,1]). La stima dell'errore non si
% puo' applicare: non si ricava N e l'ordine 2 non e' garantito.