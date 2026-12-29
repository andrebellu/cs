clear;
clc;
addpath('../utilities');

%% ES1

m = load('dati/es120724.mat');

A = m.A;
b = m.b;

isequal(A, A');  % 1: simmetrica
all(eig(A) > 0); % 1: tutti eig > 0

% la matrice A è sdp

x0 = zeros(size(b));
tol = 1e-10;
kmax = 200;

[xg,resg,kg,resvecg] = gradiente(A,b,x0,tol,kmax);
fprintf('Gradiente:\n         Numero iterazioni: %d\n', kg);
[xc,resc,kc,resvecc] = gradiente_coniugato(A,b,x0,tol,kmax);
fprintf('Gradiente Coniugato:\n         Numero iterazioni: %d\n', kc);

figure(1); clf;
semilogy(0:kg, resvecg, 'w-', 'LineWidth', 1.5); hold on;
semilogy(0:kc, resvecc, 'r-', 'LineWidth', 1.5);
grid on;
xlabel("Numero iterazioni k"); ylabel("Residuo");
title("Confronto residuo/iterazioni tra G e GC")

KA  = cond(full(A))
rho = (KA-1)/(KA+1)

% Gradiente: NON converge entro kmax=200, il residuo e' ancora circa 0.9.
% A e' sdp, quindi il metodo converge in teoria, ma K(A) = 1.6405e+03 e'
% molto grande e il fattore di
% riduzione dell'errore e' rho = 0.9988, vicinissimo a 1:
% dopo 200 iterazioni 0.9988^200 = 0.78, l'errore si e' ridotto pochissimo.

% GC: converge in 66 iterazioni (molte meno di n=1000), perche' la sua
% velocita' dipende da sqrt(K(A)).

[R, p] = chol(A);
figure(2);
subplot(1,2,1); spy(A, 'r'); title('matrice A'); hold on;
subplot(1,2,2); spy(R);      title('matrice R = chol(A)');
grid on;

% cholesky non sfrutta la sparsità di A e crea una nuova matrice R che ha
% 500k valori rispetto ai 9k di A sparsa. Cholesky ha un costo base di
% n^3/3 + il costo delle operazioni contro il solo costo delle iterazioni
% del gradiente coniugato.


% Il triangolo superiore di R e' tutto pieno: 500500 = n(n+1)/2 elementi
% non nulli, contro gli 8908 di A (fill-in). Cholesky quindi non sfrutta
% la sparsita' di A.
% Costo Cholesky: n^3/3 (fattorizzazione) + 2n^2 (due sistemi
% triangolari) = circa 3.35e8 operazioni.
% Costo GC: a ogni iterazione un prodotto A*v, con 6 elementi non nulli
% per riga circa 2*6*n = 1.2e4 operazioni; per 66 iterazioni circa 8e5.
% Il GC costa circa 400 volte meno: qui conviene il GC.

%% ES2

% y(1) = N, y(2) = P
f = @(t,y) [ y(1)*(1 - y(1)/7) - y(1)*y(2)/(y(1)+1) ;
             1/10 * y(2)*(1 - y(2)/y(1)) ];

tspan = [0, 200];
y0 = [3; 0.1];

h = 0.1;
Nh = (tspan(2) - tspan(1))/h;

[tne,une] = eulero_esp(f,tspan,y0,Nh);
[tnr,unr] = rk4(f,tspan,y0,Nh);

figure(1); clf

plot(tne, une(:,1), 'g--', 'LineWidth', 1.2); hold on; grid on
plot(tne, une(:,2), 'w--', 'LineWidth', 1.2)
plot(tnr, unr(:,1), 'g-',  'LineWidth', 1.5)
plot(tnr, unr(:,2), 'w-',  'LineWidth', 1.5)

legend('N EE', 'P EE', 'N RK4', 'P RK4')
xlabel('t'); ylabel('popolazione'); title('Preda-predatore, h = 0.1')

% è meglio RK4 perchè all'aumentare di t EE accumula errori

HEE = [1/2, 1/5, 1/10];
col = ['r', 'm', 'b'];

figure(2); clf
i = 1;
for h = HEE
    Nh = (tspan(2) - tspan(1))/h;
    [tne,une] = eulero_esp(f, tspan, y0, Nh);
    plot(tne, une(:,1), col(i), 'LineWidth', 1.5); hold on
    i = i + 1;
end

h = 1/2;
Nh = (tspan(2) - tspan(1))/h;
[tnr2,unr2] = rk4(f, tspan, y0, Nh);
plot(tnr2, unr2(:,1), 'g--', 'LineWidth', 2.5)

grid on
xlim([50, 130]) % zoom su oscillazioni
xlabel('t'); ylabel('N (prede)'); title('EE al diminuire di h')
legend('EE h=1/2', 'EE h=1/5', 'EE h=1/10', 'RK4 h=1/2')
% Mostro solo N per comodità: per P il comportamento e' lo stesso.

% al diminuire di h le soluzioni di EE migliorano e sono più vicino alla
% soluzione di RK4. Possiamo dire dunque che convergono. A parità di h RK4
% rimane la scelta migliore.
% Nonostante questa differenza i due metodi non soffrono comunque di
% instabilità.
