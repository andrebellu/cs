clear;
clc;
addpath('../utilities');

%% ES1

A = [1  5  1  3 ;
    5 25  1 -1 ;
    2  0  3  1 ;
    3  0  2  5];
b = [1; 1; 1; 1];

% 1.1
isequal(A, A')          % 0: non simmetrica
eig(A)                  % 26.01  7.30  -1.38  2.07: uno e' negativo
det(A)                  % -540: non singolare

for i = 1:4             % minori principali
    fprintf('minore %d: %g\n', i, det(A(1:i, 1:i)))
end                     % 1  0  -40  -540

% (a) LU senza pivotazione: NO. Servono tutti i minori principali non
%     nulli, ma quello di ordine 2 e' 0: al secondo passo il pivot e' 0.
% (b) Cholesky: NO. Serve A simmetrica definita positiva, e A non e'
%     simmetrica.
% (c) LU con pivotazione: SI'. Basta det(A) ~= 0, e qui det(A) = -540.
[L,U,P] = lu(A);
y = L\(P*b);
x = U\y                 % soluzione di riferimento per l'1.3

% 1.2
% NO: gradiente e gradiente coniugato richiedono A simmetrica definita
% positiva. A non e' simmetrica, quindi la convergenza non e' garantita.
% Per matrici non simmetriche si usa il BiCGStab.

% 1.3
x0 = [0; 0; 0; 0];
kmax = 200;
tol = 1e-6;

[xg,resg,kg,resvecg]=gradiente(A,b,x0,tol,kmax);
[xc,resc,kc,resvecc]=gradiente_coniugato(A,b,x0,tol,kmax);
[xb,resb,kb,resvecb]=bcgstab(A, b, x0, tol, kmax);

fprintf('===============================================================\n')
fprintf('gradiente: k = %d, residuo = %.2e, errore = %.2e, soluzione: \n', kg, resg, norm(x-xg)/norm(x))
xg
fprintf('GC:        k = %d, residuo = %.2e, errore = %.2e, soluzione: \n', kc, resc, norm(x-xc)/norm(x))
xc
fprintf('BiCGStab:  k = %d, residuo = %.2e, errore = %.2e, soluzione: \n', kb, resb, norm(x-xb)/norm(x))
xb
fprintf('===============================================================\n')

% Come previsto, l'unico metodo che approssima bene la soluzione e' il
% BiCGStab: 4 iterazioni, errore 6e-10. Il gradiente arriva a kmax con un
% residuo di 5.6e8 e il GC da' NaN: divergono entrambi, perche' richiedono
% A simmetrica definita positiva e A non lo e'. Il BiCGStab non ha questa
% ipotesi.

figure(1); clf;
semilogy(0:kg, resvecg, 'LineWidth', 1.5); hold on;
semilogy(0:kc, resvecc, 'LineWidth', 1.5);
semilogy(0:kb, resvecb, 'LineWidth', 1.5); grid on;
title('Residui normalizzati dei tre metodi');
xlabel('numero iterazioni (k)');
ylabel('residuo normalizzato');
legend('Gradiente', 'Gradiente Coniugato', 'BiCGStab', 'Location', 'east');

% BiCGStab: il residuo non cala in modo regolare, ma alla quarta
% iterazione scende e converge.

% Gradiente: dopo un calo iniziale il residuo cresce a ogni iterazione e 
% diverge.

% GC: diverge piu' in fretta e dopo circa 45 iterazioni da' NaN.

%% ES2

% y	 = y(1)
% y' = y(2)

F = @(t,y) [ y(2) ;
    -9*y(1) - 5*y(2) + exp(-2*t) ];

tspan = [0, 5];
y0 = [0; sqrt(11)/2];
g = @(t) [0; exp(-2*t)];
h = 0.01;

Nh = (tspan(2) - tspan(1))/h;
A = [0 1; -9 -5];

[tn,un] = rk3(F,tspan,y0,Nh);

figure(2); clf
plot(tn, un(:,1), '-', 'LineWidth', 1.5);  hold on; 
plot(tn, un(:,2), '--', 'LineWidth', 1.5); grid on;
legend('y(t)', 'y''(t)'); xlabel('t'); title('Soluzione con RK3, h = 0.01')

C = 10;                  % data dal testo
p = 3;                   % ordine di RK3
err_stimato = C*h^p      % 1e-5

% h0 = z/lambda
lambda = eig(A)
% -2.5000 + 1.6583i
% -2.5000 - 1.6583i

% z ricavato dal disegno 
% trovando intersezione tra retta da origine a autovalore e 
% intersezione con curva RK3
z = -2 + 1.25i; 

h0 = abs(z)/abs(lambda(1))

F2 = @(t,y) [ y(2) ;
    -9*y(1) - 5*y(2) ];

tspan2 = [0, 100];
Hv = [0.7, 0.8];

figure(3); clf;
i = 1;
for h=Hv
    Nh = (tspan2(2) - tspan(1)) / h;
    [tn,un] = rk3(F2,tspan2,y0,Nh);

    subplot(2,1,i)
    plot(tn, un(:, 1)); hold on;
    plot(tn, un(:, 2)); grid on;
    xlabel('t'); ylabel('y'); title(['h = ', num2str(Hv(i))])

    i = i + 1;
end

% Con h = 0.80 > h0 la soluzione numerica oscilla e cresce, con
% h = 0.714 < h0 tende a 0: la stima h0 = 0.79 e' confermata.