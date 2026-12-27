% Tema esame 27-01-2017

clear;
clc;
addpath('../utilities');

%% ES1.1 Newton
f = @(x) x.^3 + 3*x.^2 - 8;
df = @(x) 3*x.^2 + 6*x;

a = -3; b = 3;
x = linspace(a, b, 1000);
tol = 1.e-8;
Nh = 60;

% plot figura per la stima del valore alpha
figure(1); clf; 
plot(x, f(x), 'g-', 'LineWidth', 1.5); hold on;
alpha_g = 1.36;                        % stima letta dal grafico
plot(alpha_g, 0, 'r*', 'MarkerFaceColor', 'r', 'MarkerSize', 7);
xlabel('x');
ylabel('y');
title('Localizzazione grafica della radice (stima) \approx 1.36');
grid on;

x0 = 1; 
% x0: numero all'interno dell'intervallo rispettando il 
% criterio di convergenza, la derivata prima in x0 deve essere diversa da
% 0 e sufficientemente vicina ad alpha.
% Scelgo un intervallo che non contenga 0 o -2.

% I(alpha) = (0, 3]
[z, k, res, ERR] = newton(f, df, x0,    tol, Nh);
plot(z, 0, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 7);


% rappresentazione errori per iterazione
figure(2); clf;
semilogy(1:k, ERR, 'o-'); grid on
xlabel('k (iterazioni)'); ylabel('errori sull''incremento');

fprintf('\n===== Es. 1.1 - Metodo di Newton =====\n');
fprintf('x0          = %g\n', x0);
fprintf('radice      = %.15f\n', z);
fprintf('iterazioni  = %d\n', k);
fprintf('residuo     = %.2e\n', res);

fprintf('\n  k      ERR(k)       ERR(k+1)/ERR(k)^2\n');
for j = 1:k-1
    fprintf('%3d   %10.3e   %10.4f\n', j, ERR(j), ERR(j+1)/ERR(j)^2);
end
fprintf('%3d   %10.3e\n', k, ERR(k));
fprintf('Costante teorica |f''''(alpha)|/(2|f''(alpha)|) = %.4f\n', abs(6*z+6)/(2*abs(df(z))));
fprintf('\n======================================\n');


%% ES1.2 Punto Fisso
phi1 = @(x) (2*x.^3 + 3*x.^2 + 8)/(3*x.^2 + 6*x);
phi2 = @(x) (-x.^2 + 4*x + 8)/(x.^2 + 2*x + 4);

Nh = 100;
tol=1e-8;
x0 = 1;

[alpha1,k1,ERR1] = puntofisso(phi1, x0, tol, Nh);
alpha1

[alpha2,k2,ERR2] = puntofisso(phi2, x0, tol, Nh);
alpha2

figure(3); clf;
semilogy(1:k1, ERR1, 'b-', 'LineWidth', 1.5);
hold on;
semilogy(1:k2, ERR2, 'r-', 'LineWidth', 1.5);
legend('\phi_1', '\phi_2');
grid on;
xlabel('numero di iterazioni');
ylabel("errore sull'incremento");

fprintf('\n===== Es. 1.2 - Metodo del punto fisso =====\n');
fprintf('x0 = %g,  tol = %.0e,  kmax = %d\n\n', x0, tol, Nh);
fprintf('         radice               iterazioni   ultimo ERR\n');
fprintf('phi1   %.15f   %5d       %.2e\n', alpha1, k1, ERR1(end));
fprintf('phi2   %.15f   %5d       %.2e\n', alpha2, k2, ERR2(end));

% phi1: ordine 2 -> ERR(k+1)/ERR(k)^2 circa costante
fprintf('\nphi1:   k      ERR(k)      ERR(k+1)/ERR(k)^2\n');
for j = 1:k1-1
    fprintf('      %3d   %10.3e   %10.4f\n', j, ERR1(j), ERR1(j+1)/ERR1(j)^2);
end

% phi2: ordine 1 -> ERR(k+1)/ERR(k) circa costante (solo le ultime 5 righe)
fprintf('\nphi2:   k      ERR(k)      ERR(k+1)/ERR(k)\n');
for j = max(1, k2-5):k2-1
    fprintf('      %3d   %10.3e   %10.4f\n', j, ERR2(j), ERR2(j+1)/ERR2(j));
end
fprintf('\n============================================\n');

% preferisco phi_1 perchè a parità di tolleranza abbiamo meno iterazioni e
% un errore più piccolo

% la phi1 è la stessa del metodo di newton, infatti risulta x - f(x)/f'(x)

%% ES2
% ES2.1 Simmetria
format long e;

A = [
    324,  -45,  246, -162,   -9;
    -45, 1048,  442,   96,  113;
    246,  442,  435, -183,   30;
    -162,   96, -183,  387,   60;
    -9,  113,   30,   60,   20
    ];

b = [
    615;
    2736;
    1838;
    -360;
    247
    ];

if issymmetric(A)
    fprintf("La matrice A è simmetrica\n")
else
    fprintf("La matrice A non è simmetrica\n")
end

lambda = eig(A);
fprintf('autovalori: %s\n', mat2str(lambda', 4));

if all(eig(A) > 0)
    fprintf("La matrice ha tutti gli autovalori strettamente positivi\n")
else
    fprintf("La matrice non ha tutti gli autovalori strettamente positivi\n")
end

% La matrice A è simmetrica
% La matrice ha tutti gli autovalori strettamente positivi
% perché: "A = Aᵀ e λ_min ≈ 1.76·10⁻³ > 0, quindi A è simmetrica definita positiva.

% Essendo la matrice sdp, il miglior metodo risulta Cholesky

[R, p] = chol(A);
display(R);

if p == 0
    y = R' \ b;
    x = R \ y;
    display(x);
end

% ES2.3 Gradiente e gradiente coniugato

x0 = rand(length(b), 1);
tol = 1e-8;
Nh = 500;

metodi = {'Gradiente', 'Gradiente coniugato', 'Entrambi'};
[scelta, ok] = listdlg('ListString', metodi, 'SelectionMode', 'single', 'PromptString', ...
'Scegli il metodo:', 'ListSize', [200 80]);
if ~ok
    error('Nessun metodo scelto');
end

fprintf('\n========== Es. 2.3 ==========\n');
switch scelta
    case 1
        [xg, resg, kg, resvg] = gradiente(A, b, x0, tol, Nh);
        fprintf('Gradiente:     k = %3d, res = %.2e\n', kg, resg);
        fprintf('xg = \n');
        disp(xg);

    case 2
        [xc, resc, kc, resvc] = gradiente_coniugato(A, b, x0, tol, Nh);
        fprintf('Grad. coniug.: k = %3d, res = %.2e\n', kc, resc);
        fprintf('xc = \n');
        disp(xc);

    case 3
        [xg, resg, kg, resvg] = gradiente(A, b, x0, tol, Nh);
        [xc, resc, kc, resvc] = gradiente_coniugato(A, b, x0, tol, Nh);

        fprintf('Gradiente:     k = %3d, res = %.2e\n', kg, resg);
        fprintf('xg = \n');
        disp(xg);

        fprintf('Grad. coniug.: k = %3d, res = %.2e\n', kc, resc);
        fprintf('xc = \n');
        disp(xc);
end
fprintf('\n=============================\n');

figure(4); clf;
semilogy(0:kg, resvg, 'b-', 'LineWidth', 1.5); hold on;
semilogy(0:kc, resvc, 'r-', 'LineWidth', 1.5);
legend("Gradiente", "Gradiente coniugato");
xlabel("k (iterazioni)");
ylabel("residuo");
title("Confronto residuo gradiente - gradiente coniugato");
grid on;

% Gradiente: il gradiente quasi non avanza. 
% Il residuo si blocca intorno a 10⁻⁴ 
% e il metodo si ferma a kmax = 500 senza convergere.

% GC: converge in 7 iterazioni. 
% La teoria dice al più n (in questo caso 5), 
% e i 2 in più sono dovuti agli errori di arrotondamento.

% Conclusione: è meglio il GC. Costa lo stesso per iterazione e converge, il gradiente no.

% ES2.5 Condizionamento e stima dell'errore
KA = cond(A);
stima = KA * eps;
fprintf('K(A) = %.3e\n', KA);
fprintf('stima a priori: ||x - xhat||/||x|| <= %.2e\n', stima);

% Con errori solo di arrotondamento sui dati, la stima a priori dà
% circa 1.6e-10.
% K(A) ~ 7.4e5 >> 1: il sistema NON è ben condizionato. Si perdono circa
% log10(K) ~ 6 cifre significative e ne restano circa 10.
% La soluzione resta comunque accurata se calcolata con un metodo diretto
% (Cholesky) o con il GC; il mal condizionamento penalizza soprattutto
% il gradiente, che converge lentissimo.

%% ES3. Cauchy

% ES3.1 risposta teorica
% Il metodo è ESPLICITO: u_{n+1} compare solo a sinistra, a destra ci
% sono solo f_n, f_{n-1}, f_{n-2} già noti.
% È a 3 PASSI: per calcolare u_{n+1} usa u_n, u_{n-1}, u_{n-2}.

% ES3.2 Problema di Cauchy
dy = @(t, y) 1./(1 + t.^2) - 2*y.^2;
yex = @(t) t ./ (1 + t.^2);
tspan = [0 5];
Nv = [25 50 100 200 400 800]; % Nh raddoppia -> h si dimezza
y0 = 0;
H  = 5 ./ Nv; % h = (T - t0)/Nh = 5/Nh
Eh = zeros(size(Nv));

for j = 1:length(Nv)
    [tn, un] = multiste2(dy, tspan, y0, Nv(j));
    Eh(j) = max(abs(yex(tn) - un(:)));
end

figure; 
loglog(H, Eh, 'o-', 'LineWidth', 2); hold on;
loglog(H, H, 'y:');
loglog(H, H.^2, 'y--');
loglog(H, H.^3, 'y-.');
grid on; 
xlabel('h'); ylabel('e_h = max|y(t_n) - u_n|');
legend('errore', 'h', 'h^2', 'h^3', 'Location', 'southeast');

% Nel grafico loglog la curva degli errori è parallela alla retta h^3:
% l'errore si comporta come C*h^3, quindi il metodo ha ordine 3.

% ES3.3
df2 = @(t, y) -4*y;
a2 = 0; b2 = 100;
tspan2 = [a2 b2];
y02 = 1;
HV = 0.01:0.001:0.20;
U  = zeros(size(HV));
for j = 1:length(HV)
    Nh = round((b2 - a2) / HV(j));
    [tn, un] = multiste2(df2, tspan2, y02, Nh);
    U(j) = abs(un(end));
end

figure(6); clf
semilogy(HV, U, 'o', 'MarkerFaceColor', 'b'); grid on; hold on
yline(abs(y02), 'r--', '|u_0| = 1');
xlabel('h'); ylabel('|u(100)|');
title('Stabilità assoluta AB3 per y'' = -4y');

% h \in (0, 0.137]