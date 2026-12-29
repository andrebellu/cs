function [z,k,res,ERR] = newtonsys(Ffun,Jfun,x0,tol,kmax)
%NEWTONSYS calcola una radice di un sistema non lineare
%   [zero,k,res,ERR]=newtonsys(Ffun,Jfun,x0,tol,kmax)
%   calcola il vettore ZERO, radice di un sistema non
%   lineare definito nella function FFUN con matrice
%   jacobiana definita nella function JFUN a partire
%   dal vettore colonna X0. RES contiene il valore del residuo
%   in ZERO e K il numero di iterazioni necessarie
%   per calcolare ZERO. FFUN e JFUN sono function-handle o
%   function definite in M-file.
%   Nel vettore ERR sono salvate le norme degli incrementi
%   alle varie iterazioni

x0=x0(:);
k = 0;
err = tol + 1;
ERR=[ ];
while err >= tol && k < kmax
    A = Jfun(x0);
    if det(A)==0
       disp('Il metodo si e` arrestato')
       res = [];  x0= []; 
       return
    end	
    b = -Ffun(x0);
    y =  A\b;
    xnew = x0 + y;
    err = norm(y);
    ERR=[ERR;err];
    k = k + 1;
    x0=xnew;
end
z=x0;
res = norm(Ffun(z),inf);
if (k==kmax & err> tol)
    % fprintf(['Il metodo non converge nel massimo ',...
    %    'numero di iterazioni. L''ultima iterata\n',...
    %    'calcolata ha residuo relativo pari a %e\n'],res);
else
    % fprintf(['Il metodo converge in %i iterazioni',...
    %         ' con un residuo pari a %e\n'],k,res);
end
return