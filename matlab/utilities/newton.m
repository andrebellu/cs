function [z,k,res,ERR]=newton(fun,dfun,x0,tol,kmax)
%NEWTON Trova uno zero di una funzione.
%   [z, k, res, ERR]=newton(fun,dfun,x0,tol,kmax) approssima lo
%   zero della funzione definita nella function
%   FUN, continua e derivabile, usando il metodo di
%   Newton e partendo da X0. FUN e la sua derivata
%   DFUN accettano in ingresso uno scalare x e
%   restituiscono un valore scalare. Se la ricerca
%   dello zero fallisce, il programma restituisce un
%   messaggio d'errore. FUN e DFUN possono essere
%   inline function, anonymous function o function
%   definite in M-file.
%   [z,k,res,err]= newton(fun,...) restituisce il
%   valore del residuo RES in Z, il numero di
%   iterazioni K necessario per calcolare Z
%   e il vettore degli ERR degli incrementi: 
%   ERR(k+1)=|x^(k+1)-x^(k)|, con k>=0

k = 0; err = tol+1; ERR=[];
while err >= tol && k < kmax
   xnew=x0-fun(x0)/dfun(x0) ;
   err=abs(xnew-x0);
   ERR=[ERR;err];
   k = k + 1;
   x0 = xnew;
end
if (k==kmax && err > tol)
  fprintf(['Newton si e'' arrestato senza aver ',...
   'soddisfatto l''accuratezza richiesta, avendo\n',...
   'raggiunto il massimo numero di iterazioni\n']);
end
z = x0; res = fun(z);
return

