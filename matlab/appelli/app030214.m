clear;
clc;
addpath('../utilities');

%% ES1

% 1.1

f = @(x) x.^2 - log(x) - 2;
df = @(x) 2*x - 1/x;

tspan = [0, 2];

figure(1); clf;
fplot(f, tspan); hold on;
fplot(0, tspan);
xlabel('x'); ylabel('f(x)');

% radici  (1.563,0);
%         (0.1385,0);

X0 = [0.1, 1.5];
X1 = [0.2, 1.6];

tol = 1.e-8;
nmax = 20;

choices = ["Newton", "Secanti"];
[indx, tf] = listdlg('ListString', choices, 'SelectionMode', 'single', ...
    'PromptString', 'Scegli il metodo');

if tf == 0
    disp('Operazione annullata');
else
    method = choices(indx);
end

switch method
    case "Secanti"
        for i = 1:length(X0)
            [z, k, res, ERR] = secanti(f, X0(i), X1(i), tol, nmax);
            scatter(z, res, 'filled');
        end
    case "Newton"
        for x0 = X0
            [z, k,res,err] = newton(f, df, x0, tol,nmax);
            scatter(z, res, 'filled');
        end
end

% Dal grafico: due radici in (0,2), vicine a 0.14 e 1.56.
% Per ognuna ho scelto un x0 vicino, lontano da x=1/sqrt(2)
% dove f'(x)=0. In entrambe le radici f'(alpha) ~= 0: sono semplici,
% quindi Newton converge con ordine 2.

% 1.2

phi1 = @(x) sqrt(log(x) + 2);
phi2 = @(x) exp(x.^2 - 2);

figure(2); clf
x = linspace(0.136, 2, 500);
plot(x, phi1(x), 'LineWidth', 2, 'DisplayName', '\phi_1');
hold on; grid on

plot(x, phi2(x), 'LineWidth', 2, 'DisplayName', '\phi_2');
plot(x, x, 'y--', 'DisplayName', 'y = x');

radici = [0.13793483, 1.56446226];     % dal punto 1.1
scatter(radici, radici, 60, 'filled', 'DisplayName', 'radici di (1)')

legend('-dynamiclegend')
axis([0 2 0 2])

% phi1 e phi2 intersecano y=x nelle due radici di (1): sono i punti fissi.
% Per Ostrowski il metodo converge se |phi'(alpha)|<1 e x0 e' vicino ad alpha.
% phi1: in 1.564 e' meno ripida di y=x -> converge; in 0.138 no.
% phi2: in 0.138 e' quasi piatta -> converge; in 1.564 no.
% In entrambi i casi phi'(alpha) ~= 0, quindi l'ordine e' 1.

% 1.3
% casi in cui mi aspetto convergenza
[alpha1,k1,ERR1] = puntofisso(phi1, 1.5, tol, nmax);
[alpha2,k2,ERR2] = puntofisso(phi2, 0.1, tol, nmax);
fprintf('phi1, x0=1.5:  k=%d, alpha=%.8f\n', k1, alpha1)
fprintf('phi2, x0=0.1:  k=%d, alpha=%.8f\n', k2, alpha2)

% casi in cui NON mi aspetto convergenza alla radice vicina
[alpha3,k3] = puntofisso(phi1, 0.14, tol, nmax);
[alpha4,k4] = puntofisso(phi2, 1.5,  tol, nmax);
fprintf('phi1, x0=0.14: k=%d, alpha=%.8f\n', k3, alpha3)
fprintf('phi2, x0=1.5:  k=%d, alpha=%.8f\n', k4, alpha4)

% phi1 converge solo alla radice 1.56 (sia partendo da x0 = 0.1 sia da x0 = 1.5),
% mentre phi2 converge solo alla radice 0.13 (sia partendo da x0 = 0.1 sia da x0 = 1.5).
% Sono confermate le ipotesi del punto 1.2: per ciascuna funzione una sola delle due
% radici soddisfa la condizione di convergenza |phi'(alpha)| < 1 (punto attrattivo),
% mentre l'altra è repulsiva (|phi'(alpha)| > 1), quindi anche partendo vicino a
% quest'ultima il metodo si allontana e converge all'altra soluzione.