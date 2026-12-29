clear;
clc;
addpath('../utilities');

%% ES2

tspan = [0, 20];

x = @(t) t.*cos(t);
y = @(t) t.*sin(t);
z = @(t) t;

xx = linspace(tspan(1), tspan(2), 1000);

figure(1); clf;
plot3(x(xx), y(xx), z(xx), 'LineWidth', 1.5);
legend('Traiettoria');
xlabel('x'); ylabel('y'); zlabel('z'); title('Traiettoria del drone')
grid on;

% L si semplifica per via di come sono costruite le funzioni
% z' = 1; ^2 = 1
% y' = sin(t) + t * cos(t); ^2 = sin^2(t) + t^2*cos^2(t) + 2t sin(t)cos(t)
% x' = cos(t) - t * sin(t); ^2 = cos^2(t) + t^2*sin^2(t) - 2t sin(t)cos(t)

%   => 1 + t^2 + 1 => sqrt(2 + t^2)

f = @(t) sqrt(2 + t.^2);
L = integral(f, tspan(1), tspan(2))

% (b-a)/24 * H^2 * max|f''|
tol = 1e-2;

syms t
ff = sqrt(2 + t^2);
df2 = diff(ff, 2);
f2 = matlabFunction(df2);

a = tspan(1);
b = tspan(2);

H_star = sqrt((24 * tol)/((b-a)*max(abs(f2(xx)))));

M = ceil((b-a)/H_star);

imp  = pmedioc(f,a,b,M)

% l'approssimazione è corretta e i risultati coincidono

err  = abs(L - imp)

H    = (b-a)/M;
err2 = (b-a)/24 * H^2 * max(abs(f2(xx)))

% Errore vero 7.0e-4 <= stima 9.9e-3 <= tolleranza 1e-2: M = 154 e'
% sufficiente. La stima e' pessimista perche' usa il massimo di |f''|,
% raggiunto in t = 0, su tutto l'intervallo.