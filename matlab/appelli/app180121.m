clear;
clc;
addpath('../utilities');

%% ES2
g  = @(x) sin(2*pi*x.^2);
xn = linspace(0, 1, 5);        % 5 nodi
X  = vander(xn);
y  = g(xn)';                   % termine noto, colonna

isequal(X, X')                 % 0: non simmetrica
X(1,1)                         % 0: primo pivot nullo

% X e' piccola (5x5) e piena: conviene un metodo diretto.
% Non e' simmetrica, quindi non e' sdp: Cholesky non si puo' usare.
% X(1,1) = 0: il MEG senza pivotazione si ferma al primo passo.
% Uso quindi la fattorizzazione LU con pivotazione.

[L, U, P] = lu(X);
z = L\(P*y);                   % primo sistema: L*z = P*y
a = U\z;                       % secondo sistema: U*a = z

x1 = linspace(0, 1, 1000);
p4 = polyval(a, x1);

figure(1); clf
plot(x1, g(x1), 'w', 'LineWidth', 2, 'DisplayName', 'f(x) = sin(2\pi x^2)')
hold on; grid on
plot(x1, p4, 'r--', 'LineWidth', 2, 'DisplayName', 'p_4(x)')
plot(xx, g(xx), 'yo', 'MarkerSize', 6, 'MarkerFaceColor', 'y', 'DisplayName', 'nodi')
legend('-dynamiclegend', 'Location', 'southwest')
xlabel('x'); ylabel('y')
title('Interpolazione di Lagrange di grado 4 su 5 nodi equispaziati')
set(gca, 'FontSize', 13)

%% ES3

% 3.1: - UN solo passo perchè dipende solo da u_n
%      - ESPLICITO perchè u_{n+1} compare solo a sx dell'uguale 
%      - NON è multistep

% 3.2
a = 0; b = 5;
tspan = [a, b];
y0  = 1;
f   = @(t, y) -5*y;
yex = @(t) exp(-5*t);

Nv  = [50 100 200 400 800];        % numero di passi
H   = (b - a)./Nv;                 % h = 0.1, 0.05, 0.025, ...
ERR = zeros(size(Nv));

for j = 1:length(Nv)
    [tn, un] = metodo_2021(f, tspan, y0, Nv(j));
    ERR(j)   = max(abs(yex(tn) - un(:)));
end

figure(1); clf
loglog(H, ERR,  'o-' , 'LineWidth', 2.5); hold on;
loglog(H, H,    'y--', 'LineWidth', 1.5);
loglog(H, H.^2, 'r--', 'LineWidth', 1.5);
loglog(H, H.^3, 'g--', 'LineWidth', 1.5);
grid on; 
xlabel('h'); ylabel('e_h = max|y(t_n) - u_n|');
legend('errore', 'h', 'h^2', 'h^3', 'Location', 'southeast');

% L'ordine di accuratezza è del terzo ordine

% 3.3
% y(1) = S e y(2) = P
F      = @(t,y) [1 - 1.1*y(1)*y(2)^2;
                 1.1*y(1)*y(2)^2 - y(2)];

y0v    = [0.95, 1.02];
tspan2 = [0, 100];
h2     = 0.01;

Nh     = (tspan2(2) - tspan2(1))/h2;


[tn2,un2] = metodo_2021(F, tspan2, y0v, Nh);

figure(2); clf

plot(tn2, un2(:,1), 'LineWidth', 2, 'DisplayName', 'S(t) F6P')
hold on; grid on
plot(tn2, un2(:,2), 'LineWidth', 2, 'DisplayName', 'P(t) ADP')

legend('-dynamiclegend')
xlabel('t'); ylabel('concentrazione')
title("Grafico di concentrazione di F6P e ADP");

% Dal punto 3.2 il metodo ha ordine di convergenza 3, quindi
% max|y(t_n)-u_n| <= C*h^3, con C indipendente da h.
% Con h=0.01 si ha h^3 = 1e-6: l'errore atteso e' dell'ordine di 1e-6,
% a meno della costante C, che dipende dal problema e non e' nota.

h3     = 2;

Nh     = (tspan2(2) - tspan2(1))/h3;


[tn2,un2] = metodo_2021(F, tspan2, y0v, Nh);

figure(3); clf

plot(tn2, un2(:,1), 'LineWidth', 2, 'DisplayName', 'S(t) F6P')
hold on; grid on
plot(tn2, un2(:,2), 'LineWidth', 2, 'DisplayName', 'P(t) ADP')

legend('-dynamiclegend')
xlabel('t'); ylabel('concentrazione')
title(['Grafico di concentrazione di F6P e ADP con H = ', num2str(h3)]);

% No, h non puo' essere grande a piacere: il metodo e' esplicito,
% quindi la sua regione di assoluta stabilita' e' limitata e
% serve h < h0.