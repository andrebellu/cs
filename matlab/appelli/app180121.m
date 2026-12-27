clear;
clc;
addpath('../utilities');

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