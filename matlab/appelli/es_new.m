clear;
clc;
addpath('../utilities');

%% es5
f = @(x) x.^3 + 4*x.^2 - 10;
xx = linspace(0,4);

figure(1); clf
plot(xx, f(xx), 'DisplayName', 'f(x)', 'LineWidth', 1.5);
hold on; grid on;

legend('-dynamiclegend');
xlabel('x');
ylabel('y');

% in 0,4 esiste una sola soluzione.  f(x)=0 x= 1.36;

% per applicare bisezione la funzione deve essere continua e f(a)*f(b)<0
% valutiamo in 1,2 f(1)=-5 ; f(2)= 14--> 14*(-5)=70;
a=1; 
b=2;
tol = 1e-5;
kmax = 100;

[z,k,res]= bisezione(f,a,b,tol,kmax);
k % in 16 iterazioni
z % soluzione 1.3652

g = @(x) (2*x.^3 + 4*x.^2 + 10) ./ (3*x.^2 + 8*x);
x0 = 1;

[alpha,kp,errori]=puntofisso(g,x0,tol,kmax);
kp % in 4 iterazioni
alpha % soluzione 1.3652

figure(2);
semilogy(1:kp, errori, '--^w', 'DisplayName', 'errore', 'LineWidth', 1.5, 'MarkerSize', 6);
grid on;

% la convergenze è quadratica e g(x) risulta essere proprio il metodo di
% newton

%% es7
A = [4 2 0;2 4 -1; 0 -1 4];
b = [2; -4; 9];

% verifico che sia sdp
issymmetric(A)
all(eig(A) > 0)

% è sdp!!!! => posso usare il gradiente o il gradiente coniugato
x0 = [0 0 0]';
tol = 1e-6;
nmax = 100;
[xg, resg, kg, resvg] = gradiente(A, b, x0, tol, nmax);
[xc, resc, kc, resvc] = gradiente_coniugato(A, b, x0, tol, nmax);

xExact = A \ b;
fprintf('Gradiente: iterazioni = %d, errore = %.3e\n', kg, norm(xg - xExact));
fprintf('Coniugato: iterazioni = %d, errore = %.3e\n', kc, norm(xc - xExact));

%il migliore è il gradiente coniugato perchè con meno iterazioni permette
%di ottenere una maggiore efficienza 

%Il Gradiente usa come direzione di discesa il residuo r^(k) 
% Il Gradiente Coniugato invece usa direzioni A-coniugate (A-ortogonali),
% minimizzando l'errore su tutto il sottospazio precedente e convergendo
% teoricamente in al più n = 3 iterazioni.

%% es10
A2 = [3 2 0; 2 3 -1; 1 -1 3];
b2 = [3; 0; 6];

issymmetric(A2)
all(eig(A2) > 0)

% la matrice non è simmetrica ma ha tutti gli autovalori maggiori di 0
% questo significa che tra i metodi elencati posso utilizzare solamente
% l'eliminazione di Gaus (MEG)

x = meg_pivot(A2, b2);




