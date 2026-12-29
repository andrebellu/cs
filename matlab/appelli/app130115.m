clear;
clc;
addpath('../utilities');

%% ES2

f = @(x) x.^3 + 77/18 * x.^2 + 833/144 * x + 343/144;
tspan = [-2, -0.5];

figure(1); clf;
fplot(f, tspan, 'LineWidth', 1.5); hold on; grid on
yline(0, 'r--')
xlabel('x'); ylabel('f(x)'); title('Radici di f')
radici = [-1.758, -0.7778];
scatter(radici, 0, 'y', 'filled')

tol = 1e-10;
h = 1;

% formula errore bisezione
% tol > (b-a)/2^{k+1}
% a noi serve k:
% 2^{k+1} > (b-a)/(tol)
% k+1 > log2((b-a)/tol)
% k > log2((b-a)/tol) - 1

a = -1.5; b = -0.5; % perchè h = 1 (ampiezza)

k = ceil(log2((b - a)/tol) - 1)
% k > 33

kmax = 100;
[z,kb,res]=bisezione(f,a,b,tol,kmax);
kb

% k = kb del metodo di bisezione

syms x
ff   = x^3 + 77/18 * x^2 + 833/144 * x + 343/144;
dff1 = diff(ff, 1);
df1  = matlabFunction(dff1);

% devo scegliere x0, lo prendo vicino a una delle due radici
x0v = [-1.5, -0.7];                        % uno per  radice
for x0 = x0v
    [zn, kn, resn] = newton(f, df1, x0, tol, kmax);
    fprintf('x0 = %.2f, radice = %.10f, iterazioni = %d\n', x0, zn, kn)
end

fprintf("====================================================\n");

x0v2 = [-1.1, -1.15];
for x0 = x0v2
    [zn, kn, resn] = newton(f, df1, x0, tol, kmax);
    fprintf('x0 = %.2f, radice = %.10f, iterazioni = %d\n', x0, zn, kn)
end

% x0 = -1.1 e' vicino al minimo di f, dove f' = 0: la tangente e' quasi
% orizzontale. Converge comunque a -0.778 ma piu' lentamente 
% (17 iterazioni invece di 5).

% x0 = -1.15 e' a sinistra del minimo: la tangente porta a sinistra e
% Newton converge a -1.75, anche se la radice piu' vicina e' -0.778.

% La convergenza di Newton e' locale: x0 deve essere abbastanza vicino!

% non richiesto ma per capire
figure(2); clf
xx = linspace(-3, -0.5, 500);
i = 1;
for x0 = x0v2
    x1 = x0 - f(x0)/df1(x0);                   % primo passo di Newton
    tg = @(t) f(x0) + df1(x0)*(t - x0);        % retta tangente in x0

    subplot(1,2,i)
    plot(xx, f(xx), 'b-', 'LineWidth', 1.5); hold on; grid on
    plot(xx, tg(xx), 'r-', 'LineWidth', 1.5)
    yline(0, 'm--')
    plot(x0, f(x0), 'ro', 'MarkerFaceColor', 'r')
    plot(x1, 0, 'gs', 'MarkerFaceColor', 'g', 'MarkerSize', 9)
    axis([-3, -0.5, -0.4, 0.4])
    xlabel('x'); ylabel('y')
    title(['x0 = ', num2str(x0), ', x1 = ', num2str(x1)])
    legend('f', 'tangente', 'asse x', 'x0', 'x1', 'Location', 'northwest')
    i = i + 1;
end