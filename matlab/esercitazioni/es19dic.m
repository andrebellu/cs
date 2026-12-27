clear;
clc;
addpath('../utilities');

%% Parte A - Equazioni scalari
%% A1. La boa: Newton e Secanti

% Parametri e impostazioni del metodo
R = 0.055;
pb = 0.6;
tol = 10^(-8);
kmax = 100;
a = -0.1;
b = 0.2;

% Definizione della funzione e della derivata
f = @(x) x.^3 - 3*R.*x.^2 + 4*R^3*pb;
df = @(x) 3*x.^2 - 6*R*x; % scrivo la derivata della funzione iniziale

% Grafico della funzione e retta tangente in x0 = 0.01
x = linspace(a, b, 500);
t = @(x) f(0.01) + df(0.01)*(x - 0.01);

figure(1); clf;
plot(x, f(x), 'b', 'LineWidth', 1.5); hold on; grid on;
plot([a b], [0 0], 'k')          % asse x
plot(x, t(x), 'r--')
xlabel('x'); ylabel('f(x)'); title('Boa')

% guardando il grafico le 3r sono circa in x1=-0.044 x2=0.065, x3=0.14

% Risoluzione con metodo di Newton
[z0, k0, res0] = newton(f, df, 0,    tol, kmax);
[z1, k1, res1] = newton(f, df, 0.03, tol, kmax);
[z2, k2, res2] = newton(f, df, 0.01, tol, kmax);

% Output dei risultati
fprintf('x0=0    -> z=%.10f  k=%d\n', z0, k0)
fprintf('x0=0.03 -> z=%.10f  k=%d\n', z1, k1)
fprintf('x0=0.01 -> z=%.10f  k=%d\n', z2, k2)
fprintf('df(0) = %g\n', df(0));

% x0=0    -> z=NaN  k=2
%   Il metodo di Newton non e' definito: f'(0)=0, quindi e' violata
%   l'ipotesi f'(x)~=0 in un intorno di alfa. Al primo passo
%   xnew = 0 - f(0)/0 = -Inf (f(0)>0); al secondo f(-Inf)/df(-Inf) = NaN.
%   Allora err=NaN e il test NaN>=tol e' falso, quindi il ciclo si ferma
%   senza errori: MATLAB restituisce NaN e bisogna accorgersene da soli.

% x0=0.03 -> z=0.0623775815  k=5
%   E' la radice cercata, in (0,2R)=(0,0.11). La convergenza e' rapida
%   (radice semplice, ordine 2).

% x0=0.01 -> z=0.1463595047  k=6
%   Newton converge, ma alla radice SBAGLIATA: 0.146 > 2R=0.11, quindi non
%   e' un'altezza fisicamente accettabile per la boa. In x0=0.01 f' e'
%   piccola e negativa, la tangente (in rosso nel grafico) e' quasi
%   orizzontale e taglia l'asse x in x1 ~ 0.138, vicino alla terza radice,
%   verso cui il metodo converge. x0 non era "sufficientemente vicino" ad
%   alfa, come richiede il teorema di convergenza: la convergenza di Newton
%   e' solo locale.

% 0.01 - f(0.01)/df(0.01) = 0.1379 = x1

% Risoluzione con metodo delle secanti
x0_sec=0.03;
x1_sec=0.05;

[zero,res,niter,ERR] = secanti(f, x0_sec, x1_sec, tol, kmax);

fprintf('La radice trovata si trova in x=%0.10f, in %d iterazioni\n', zero, niter);
% Secanti con (x0,x1)=(0.03,0.05): z=0.0623775815 in 5 iterazioni.
%   Stessa radice e stesso numero di iterazioni di Newton con x0=0.03.
%   In teoria Newton ha ordine 2 e le secanti (1+sqrt(5))/2 ~ 1.618, ma con
%   cosi' poche iterazioni la differenza non si nota. In compenso le
%   secanti non richiedono f': ogni iterazione costa 1 sola valutazione di
%   f, contro f e f' di Newton.

%% A2. Punto fisso contro Newton sulla stessa equazione

% Parametri e impostazioni del metodo
g = @(x) exp(-x);
alpha = 0.567;

% phi'(x) = -exp(-x)  =>  |phi'(alpha)| = exp(-alpha) = alpha ~ 0.567 < 1
% Per Ostrowski il metodo converge per x0 vicino ad alpha, con ordine 1
% perche' phi'(alpha) ~= 0 (C ~ 0.567). phi'(alpha) < 0 => iterate
% oscillanti attorno ad alpha.

x0 = 0.5; tol = 1e-10; kmax = 200;

% 2. punto fisso
[a_pf, k_pf, ERR_pf] = puntofisso(g, x0, tol, kmax);

% 3. Newton su f(x) = x - exp(-x)
f2  = @(x) x - exp(-x);
df2 = @(x) 1 + exp(-x);      % derivata di f2
[a_nw, k_nw, res_nw, ERR_nw] = newton(f2, df2, x0, tol, kmax);

fprintf('Punto fisso: alpha=%.10f  k=%d\n', a_pf, k_pf)
fprintf('Newton:      alpha=%.10f  k=%d\n', a_nw, k_nw)

% 4. storie di convergenza
figure(2); clf
semilogy(ERR_pf, 'o-'); hold on
semilogy(ERR_nw, 's-')
legend('punto fisso', 'Newton'); grid on
xlabel('k'); ylabel('|x^{(k+1)} - x^{(k)}|')

% Risultati: punto fisso alpha=0.5671432904 in k=38 iterazioni,
%            Newton      alpha=0.5671432904 in k=4 iterazioni.
%
% Grafico semilogy degli incrementi:
% - punto fisso: RETTA. In scala logaritmica una retta significa
%   e^(k+1) ~ C e^(k), cioe' convergenza lineare (ordine 1). La pendenza e'
%   log10(C) con C ~ |phi'(alpha)| = 0.567: circa un quarto di cifra
%   guadagnata per iterazione, infatti servono ~38 passi per scendere di
%   10 ordini di grandezza.
% - Newton: ARCO DI PARABOLA rivolto verso il basso. Gli esponenti
%   raddoppiano a ogni passo (1e-1, 1e-2, 1e-7, 1e-15): convergenza
%   quadratica (ordine 2), perche' alpha e' radice semplice di f2
%   (f2'(alpha) = 1 + exp(-alpha) ~= 0).
%
% Conclusione: a parita' di tolleranza Newton impiega circa 10 volte meno
% iterazioni. Costa pero' una valutazione in piu' per passo (f e f').

%% A3. Stimare sperimentalmente la costante C
phi = @(x) cos(x);
dphi = @(x) -sin(x);
x0 = 1;
tol = 10^(-8);
kmax = 200;

[a_pf, k_pf, ERR_pf] = puntofisso(phi, x0, tol, kmax);
fprintf('Punto fisso: alpha=%.10f  k=%d\n', a_pf, k_pf)
rap = ERR_pf(2:end)./ERR_pf(1:end-1);
fprintf('ultimi rapporti: %.5f %.5f %.5f\n', rap(end-2:end))
fprintf('|phi''(alpha)| = %.5f\n', abs(dphi(a_pf)))

figure(3); clf
plot(rap, 'o-'); hold on; grid on
plot([1 length(rap)], abs(dphi(a_pf))*[1 1], 'r--')
legend('ERR(k+1)/ERR(k)', '|phi''(\alpha)|'); xlabel('k')

% Risultato: alpha = 0.7390851332 in k = 46 iterazioni.
% TEORIA: per Ostrowski, se |phi'(alpha)| < 1 e phi'(alpha) ~= 0, la
% convergenza e' lineare: e^(k+1) ~ C e^(k), con C = |phi'(alpha)|.
% Quindi il rapporto tra errori consecutivi deve tendere a C.
% Gli errori veri non sono noti: si usano gli incrementi ERR, che si
% comportano allo stesso modo.
% VERIFICA: i rapporti ERR(k+1)/ERR(k) si stabilizzano su 0.6736, e
% |phi'(alpha)| = sin(0.739) = 0.6736: teoria ed esperimento coincidono.
% REGOLA: rapporto costante ~= 0 -> ordine 1 (retta in semilogy);
%         rapporto che tende a 0 -> ordine > 1 (arco di parabola).

%% Parte B - Sistemi non lineari
%% B1. essisnl, il sistema di laboratorio rifatto da te
f1 = @(x1, x2) x1.^2 - x2.^2 - 1;
f2 = @(x1, x2) x1.^2 + x2.^2 -2.*x1 - 3;

x0_list = [ [1; 1], [2; -1], [-2; -2] ];
kmax = 50;
tol = 1e-8;

F  = @(x) [ x(1)^2 - x(2)^2 - 1;
            x(1)^2 + x(2)^2 - 2*x(1) - 3 ];

JF = @(x) [ 2*x(1), -2*x(2);
            2*x(1) - 2, 2*x(2) ];
            
figure(4); clf
[X1,X2] = meshgrid(-3:.1:3);
contour(X1,X2,f1(X1,X2),[0 0],'b'); hold on
contour(X1,X2,f2(X1,X2),[0 0],'r'); grid on
axis equal

ERRs = cell(1, size(x0_list,2));
for i = 1:size(x0_list,2)
    x0 = x0_list(:,i);
    [z,k,res,ERR] = newtonsys(F, JF, x0, tol, kmax);
    fprintf('x0=(%g,%g) -> z=(%.8f, %.8f)  k=%d  res=%.1e\n', x0, z, k, res)
    plot(z(1), z(2), 'k*', 'MarkerSize', 10)    % radice trovata sul grafico
    ERRs{i} = ERR;
end

figure(5); clf
semilogy(ERRs{1},'o-'); hold on
semilogy(ERRs{2},'s-'); semilogy(ERRs{3},'d-'); grid on
legend('x0=(1,1)','x0=(2,-1)','x0=(-2,-2)'); xlabel('k')

% Le curve di livello zero sono un'iperbole (f1) e una circonferenza
% (f2) di centro (1,0) e raggio 2. Si intersecano in (2, sqrt(3)) e
% (2, -sqrt(3)) e sono TANGENTI in (-1, 0): radice doppia. In tutto 4
% radici contate con la molteplicita'.
%
% x0=(1,1)   -> (2,  1.7320508) in 6 iterazioni  } radici semplici:
% x0=(2,-1)  -> (2, -1.7320508) in 5 iterazioni  } arco di parabola in
%                                                   semilogy => ordine 2
% x0=(-2,-2) -> (-1, ~0) in 28 iterazioni: radice doppia, retta in
%   semilogy => ordine 1. E' lo stesso risultato del caso scalare (teorema
%   di convergenza di Newton per sistemi: ordine 2 per radici semplici,
%   ordine 1 per radici multiple).
%
% Nota: alla radice doppia z(2) = -1e-8 invece di 0, quindi l'errore e'
% ~1e-8 ~ sqrt(eps), mentre il residuo e' ~1e-16. Il residuo piccolo NON
% garantisce un errore piccolo: in (-1,0) J_F e' singolare (analogo di
% f'(alpha)=0 nel caso scalare).

%% B2. Broyden: l'importanza di 𝐵0
% stesso sistema del punto precedente
F  = @(x) [ x(1)^2 - x(2)^2 - 1;
    x(1)^2 + x(2)^2 - 2*x(1) - 3 ];

JF = @(x) [ 2*x(1), -2*x(2);
    2*x(1) - 2, 2*x(2) ];

x0 = [1;1];
kmax = 100;
tol = 1e-8;

[z1,k1,res1,ERR1] = broyden(F, eye(2), x0, tol, kmax);
[z2,k2,res2,ERR2] = broyden(F, JF(x0), x0, tol, kmax);

[zN,kN,resN,ERRN] = newtonsys(F, JF, x0, tol, kmax);
figure(6); clf
semilogy(ERR1,'o-'); hold on; semilogy(ERR2,'s-'); semilogy(ERRN,'d-'); grid on
legend('Broyden B_0=I','Broyden B_0=J_F(x_0)','Newton'); xlabel('k')

fprintf('Broyden B0=I     : z=(%.8f, %.8f) k=%d\n', z1, k1)
fprintf('Broyden B0=JF(x0): z=(%.8f, %.8f) k=%d\n', z2, k2)
fprintf('Newton           : z=(%.8f, %.8f) k=%d\n', zN, kN)

% B0 = I     -> z = (-1, 0) in 47 iterazioni: radice DIVERSA da quella
%   vicina a x0. Primo passo: s = -F(x0) = (1,3), x1 = (2,4), lontano da
%   tutte le radici: la direzione non ha niente a che vedere con quella di
%   Newton. Nel grafico le prime ~13 iterazioni sono irregolari (il metodo
%   "vaga"), poi cade nel bacino della radice doppia (-1,0). Li' la
%   convergenza e' lineare (retta in semilogy), perche' la radice e'
%   multipla.
% B0 = JF(x0) -> z = (2, sqrt(3)) in 10 iterazioni: il primo passo coincide
%   con quello di Newton, il metodo resta vicino alla radice giusta e
%   converge in modo superlineare (1 < p < 2): la curva scende piu' ripida
%   di una retta, ma meno di Newton.
% Newton      -> z = (2, sqrt(3)) in 6 iterazioni, ordine 2.
% Conclusione: come Newton, Broyden converge solo LOCALMENTE, e la scelta
% di B0 conta. B0 = JF(x0) costa una sola Jacobiana (al primo passo),
% invece di una a ogni iterazione.

%% B3. Ellisse e curva trigonometrica
% Definizione del sistema ellisse-curva trigonometrica
F = @(x) [x(1).^2/4 + x(2).^2 - 1;
    x(2) - sin(x(1))];