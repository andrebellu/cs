function [z,k,res]=bisezione(f,a,b,tol,kmax)
% bisezione  [z,k,res]=bisezione(f,a,b,tol,kmax)
% input: f= function handle della funzione
%        a,b = estremi dell'intervallo
%        tol = tolleranza per il test d'arresto
%        kmax= numero massimo di iterazioni
% output: z= approssimazione della radice
%         k = numero di iterazioni effettuate
%         res = f(z) residuo dell'equazione

k=0; % contatore delle iterazioni
err=(b-a)/2; % stimatore dell'errore
c=(a+b)/2;  y=[ ]; % inizializzazioni
while err>= tol && k<kmax
  k=k+1;
  if f(a)*f(c)<0
    b=c;
    c=(b+a)/2;
    err =(b-a)/2;
  elseif f(b)*f(c)< 0
    a=c;
    c=(a+b)/2;
    err=(b-a)/2;
  else
    err=0;
    k=k-1;
  end
end
z=c; % approssimazione di alpha
res=f(c); % residuo

