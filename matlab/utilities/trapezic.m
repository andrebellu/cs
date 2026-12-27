function It=trapezic(f,a,b,M)
%  f.d.q. cpomposita dei trapezi
% f = function handle della funzione integranda
% a,b = estremi dell'intervallo di integrazione
% M = numero di intervallini
% It = integrale calcolato

x=linspace(a,b,M+1);
y=f(x);
H=(b-a)/M;

It=0;
for k=1:M
    It=It+(y(k)+y(k+1))/2*H;
end