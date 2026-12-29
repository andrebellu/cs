clear;
clc;
addpath('../utilities');

%% ES3

df  = @(x, y) -2*y - y.^2;
yex = @(x) 2./(-1 + 3*exp(2*x));
y0  = 1;

tspan = [0, 10];
Nhv = [20, 40, 80, 160, 320, 640];
Hv = (tspan(2) - tspan(1)) ./ Nhv;
ERRn = [];

for Nh=Nhv
    [tn,un]=cranknicolson(df,tspan,y0,Nh);
    err = max(abs(yex(tn) - un(:)));

    ERRn = [ERRn, err];
end

figure(1); clf
loglog(Hv, ERRn, 'bo-',  'LineWidth', 2)
hold on; grid on
loglog(Hv, Hv,    'w--', 'LineWidth', 1.5)
loglog(Hv, Hv.^2, 'r--', 'LineWidth', 1.5)
loglog(Hv, Hv.^3, 'g--', 'LineWidth', 1.5)
legend('errore CN', 'h', 'h^2', 'h^3', 'Location', 'southeast')
xlabel('passo h'); ylabel('errore'); title('Ordine di Crank-Nicolson')

% Dimezzando h l'errore si divide per circa 4 e la curva e' parallela
% ad h^2: Crank-Nicolson converge con ordine 2.

tspan2 = [0, 50];
Nhv2 = [100, 160, 180, 200, 250, 500];
Hv2  = (tspan2(2) - tspan2(1)) ./ Nhv2;   

figure(2); clf
i = 1;
for Nh = Nhv2
    [tn,un] = ab3(df, tspan2, y0, Nh);
    subplot(2,3,i)
    plot(tn, un, '.-'); grid on
    xlabel('x'); title(['h = ', num2str(Hv2(i))])
    i = i + 1;
end

% Per h >= 0.278 le oscillazioni spurie non si spengono; per h = 0.25
% sono piccole e si smorzano; per h <= 0.2 non sono piu' visibili.
% La soglia sperimentale sta quindi tra 0.25 e 0.278.
% Sono dovute alla mancanza di assoluta stabilità.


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

%% ES12

df = @(x, y) -3/2 * y;
y0 = 1;
tspan = [0, 10];

% eulero esplicito e sostituisco con il mio df

% y' = f(t,y) = lambda*y
% (u_{n+1} - u_n)/h = lambda*u_n
% u_{n+1} = u_n + h*lambda*u_n

% u_{n+1} = u_n + h * (−3/2) * u_n = (1 − 3h/2) * u_n

% per la regola u_n va a 0 se:
% |1 - 3/2 h| < 1 => -1 < 1 - 3/2 h < 1
% -1 < 1 - 3/2 h < 1
% -2 < -3/2 h < 0
% 0 < h < 4/3


% creo un vettore di h, poi mi calcolo Nh da passare a eulero nel for
Hv = 0.5:0.25:1.5;
tspan = [0, 50];
figure(1); clf
i = 1;

for h = Hv
    Nh = fix((tspan(2)-tspan(1))/h);
    [tn,un] = eulero_esp(df, tspan, y0, Nh);
    subplot(2, ceil(length(Hv)/2), i)
    plot(tn, un, '.-', 'LineWidth', 1.5)
    grid on
    xlabel('x'); title(['h = ', num2str(h)])
    i = i + 1;
end

% Per h = 0.5, 0.75, 1, 1.25 (< 4/3) la soluzione numerica tende a 0,
% per h = 1.5 (> 4/3) cresce oscillando: confermato h0 = 4/3.
% Per h = 1 e 1.25 il metodo e' stabile ma poco accurato.
yex = @(x) exp((-3/2)*x); 
Hvab = [0.1, 0.05, 0.025, 0.0125, 0.00625];
tspanab = [0, 2];
ERRab = [];

for h = Hvab
    Nh = round((tspanab(2)-tspanab(1))/h);
    [tn,un] = ab2(df, tspanab, y0, Nh);
    err   = max(abs(yex(tn(:)) - un(:)));
    ERRab = [ERRab, err];
    fprintf('h = %f, errore = %e\n', h, err)
end

figure(2); clf;
loglog(Hvab, ERRab, 'bo-', 'LineWidth', 2);
hold on; grid on;
loglog(Hvab, Hvab   , 'w--');
loglog(Hvab, Hvab.^2, 'r--');
loglog(Hvab, Hvab.^3, 'g--');

legend('errore AB2', 'h', 'h^2', 'h^3', 'Location', 'southeast')
xlabel('passo h')
ylabel('errore max |y(x_n) - u_n|')
title('Ordine di convergenza di Adams-Bashforth 2')

% La curva dell'errore e' parallela ad h^2: AB2 converge con ordine 2.
% Dimezzando h l'errore si divide per circa 4.

theta = linspace(0, 2*pi, 500);
w = exp(1i*theta);                      % cerchio di raggio 1
z = 2*(w.^2 - w)./(3*w - 1);            % bordo della regione di AB2

figure(3); clf
plot(real(z), imag(z), 'b', 'LineWidth', 2)
hold on; grid on; axis equal
xlabel('Re(h\lambda)'); ylabel('Im(h\lambda)')
title('Regione di assoluta stabilita'' di AB2')

lambda = -3/2;
Hp = [0.2, 0.4, 2/3, 1];
plot(real(Hp*lambda), imag(Hp*lambda), 'ro', 'MarkerFaceColor', 'r')

% AB2: dal grafico la regione di assoluta stabilita' interseca l'asse
% reale in (-1,0). Con lambda = -3/2: 3h/2 < 1, quindi 0 < h < 2/3.
% La condizione e' piu' restrittiva di quella di EE (h < 4/3).

%% es13

A = [7.5 1.0 -2.0 0  ;
     0.5 7.5 1.0 -2.0;
     -1.0 0.5 7.5 1.0;
     0 -1.0 0.5 7.5 ];

b = [6.5; -11.0; 0.5; 16.0];

isequal(A, A')  % la matrice non è simmetrica
all(eig(A) > 0) % tutti eig > 0

% la matrice non è sdp, posso comunque usare G e GC ma non è garantita la
% convergenza

x0 = [0; 0; 0; 0];
nmax = 500;
tol = 1.e-6;

[xg,resg,kg,resvecg]=gradiente(A,b,x0,tol,nmax);

[xc,resc,kc,resvecc]=gradiente_coniugato(A,b,x0,tol,nmax);

fprintf('Gradiente: iterazioni=%d, residuo=%e\n', kg, resg)
fprintf('GC:        iterazioni=%d,  residuo=%e\n', kc, resc)
xg, xc

figure(1); clf;
semilogy(0:kg, resvecg, 'wo-', 'LineWidth', 1.5); hold on;
semilogy(0:kc, resvecc, 'r^-', 'LineWidth', 1.5);

legend('Errore Gradiente', 'Errore Gradiente Coniugato');

grid on;

% Convergono entrambi a [1;-1;0;2]: gradiente in 11 iterazioni, GC in 8.
% Non contraddice la teoria: A sdp e' condizione sufficiente, non
% necessaria. Senza quell'ipotesi la convergenza non e' garantita,
% ma puo' avvenire, come in questo caso.
% Il GC supera n=4 iterazioni: se A non e' sdp non vale piu' la
% proprieta' di terminazione in al piu' n passi.

% Per una matrice non simmetrica il metodo adatto e' BiCGStab.


%% ES20

f     = @(x,y) -(x+1).*y;
yex   = @(x) exp(-x.^2/2 - x); 
tspan = [0, 10];
y0    = 1;

yex(0)

Nhv = [15, 20, 25, 40, 50, 45, 60, 80, 100];
H = (tspan(2) - tspan(1))./Nhv;
ERR = [];

figure(2); clf
i = 1;
for Nh = Nhv
    [tn,un] = eulero_esp(f, tspan, y0, Nh);
    subplot(3,3,i)
    plot(tn, yex(tn), 'r-', 'LineWidth', 1.5)
    hold on; grid on
    plot(tn, un, 'b.-')
    xlabel('x'); ylabel('y')
    title(['h = ', num2str(H(i))])
    i = i + 1;
end
legend('esatta', 'Eulero esplicito')

lambda = @(x) -(x+1);                 % cio' che moltiplica y
xx   = linspace(0, 10, 500);
lmax = max(abs(lambda(xx)))           % 11
h0   = 2/lmax                         % 0.1818, limite teorico per non avere oscillazioni
Nh0  = (tspan(2)-tspan(1))/h0 

Nhv = [35, 45, 52, 58];               % h = 0.286  0.222  0.192  0.172
H = (tspan(2)-tspan(1))./Nhv;
figure(2); clf
i = 1;
for Nh = Nhv
    [tn,un] = eulero_esp(f, tspan, y0, Nh);
    subplot(2,2,i)
    semilogy(tn, abs(un), 'b.-'); grid on
    xlabel('x'); ylabel('|u|'); title(['h = ', num2str(H(i))])
    i = i + 1;
end

tspan3 = [0, 6];
Nhvh = [50, 100, 200, 400, 800];
Hh = (tspan3(2) - tspan3(1))./Nhvh;
for Nh=Nhvh
    [tnh,unh] = heun(f,tspan3,y0,Nh);
    ERR = [ERR, max(abs(yex(tnh(:)) - unh(:)))];
end

figure(3); clf
loglog(Hh, ERR, 'bo-', 'LineWidth', 2)
hold on; grid on
loglog(Hh, Hh,    'w--', 'LineWidth', 1.2)
loglog(Hh, Hh.^2, 'r--', 'LineWidth', 1.2)
loglog(Hh, Hh.^3, 'g--', 'LineWidth', 1.2)
legend('errore', 'h', 'h^2', 'h^3', 'Location', 'southeast')
xlabel('passo h'); ylabel('errore')
title('Ordine di convergenza Heun')

% la curva e' parallela ad h^2: il metodo di Heun converge con ordine 2.