clear;
clc;
addpath('../utilities');

%% ES1

A = [ 7,  0, -2, 1;
      0, 10,  4, 3;
     -2,  4,  6, 2;
     1,  3,  2, 7];

b = [14; 18; 14; 17];

isequal(A, A')  % simmetrica
all(eig(A) > 0) % autovalori tutti positivi

% => la matrice è sdp, posso usare sia gradiente che gradiente coniugato

x0 = rand(4, 1);
tol = 1e-10;
kmax = 100;

[xg,resg,kg,resvecg] = gradiente(A,b,x0,tol,kmax);
[xc,resc,kc,resvecc] = gradiente_coniugato(A,b,x0,tol,kmax);
[X,RELRES,K,    RES] = bcgstab(A,b,x0,tol,kmax);

figure(1); clf;
semilogy(0:kg, resvecg, 'LineWidth', 1.5); hold on;
semilogy(0:kc, resvecc, 'LineWidth', 1.5);
semilogy(0:K ,  RES   , 'LineWidth', 1.5);

legend('Residuo Gr.', 'Residuo Gr. Coniugato', 'Residuo BcgStab');
title('Storie di convergenza: gradiente, GC e BiCGStab');
xlabel('k (iterazioni)');
ylabel('||r^{(k)}|| / ||b||');

grid on;

% 1.b) Confronto delle storie di convergenza

% - Gradiente: 57 iterazioni. In scala semilogaritmica e' una retta, quindi
%   la convergenza e' lineare, con fattore (K-1)/(K+1) = 0.69 (K(A) = 5.4).
% - Gradiente coniugato: 4 iterazioni.
% - BiCGStab: 4 iterazioni.

% Il piu' efficiente e' il gradiente coniugato: converge nello stesso numero
% di iterazioni di BiCGStab, ma a ogni iterazione richiede un solo prodotto
% matrice-vettore invece di due (4 prodotti in totale contro 8).
% BiCGStab ha un residuo piu' basso a parita' di k, ma non a parita' di
% costo; conviene quando A non e' simmetrica, mentre qui A e' sdp.
% I risultati confermano la teoria: A e' sdp, quindi gradiente e GC
% convergono per ogni x0, e il GC termina in al piu' n = 4 iterazioni
% (in aritmetica esatta).



% Il metodo diretto migliore per questo sistema è Cholesky in quanto
% la matrice è SDP.

[R, p] = chol(A);

if p == 0
    y = R' \ b;
    x = R  \ y;
    display(x);
end

fprintf('\n===== Es. 1.c - Confronto =====\n');
fprintf('Metodo       residuo      distanza da Cholesky\n');
fprintf('Cholesky     %.2e\n', norm(b - A*x)/norm(b));
fprintf('Gradiente    %.2e     %.2e\n', norm(b - A*xg)/norm(b), norm(xg - x)/norm(x));
fprintf('GC           %.2e     %.2e\n', norm(b - A*xc)/norm(b), norm(xc - x)/norm(x));
fprintf('BiCGStab     %.2e     %.2e\n', norm(b - A*X) /norm(b), norm(X - x) /norm(x));

% il più bello è il gradiente coniugato
% Metodo       residuo      distanza da Cholesky
% Cholesky     1.25e-16
% Gradiente    9.85e-11     2.22e-10
% GC           2.31e-16     2.35e-16 più vicino a Cholesky
% BiCGStab     5.60e-17     3.01e-16