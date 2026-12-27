clear;
clc;
addpath('../utilities');

%% ES3 - Minimi quadrati

D = load("./dati/dati_es3_020915.mat");

x = D.x;
y = D.y;

for n = 2:7
    a = polyfit(x, y, n);
    v = polyval(a, x);

    res = norm(y - v);
    fprintf('\nn = %d   r_n = %.3e\n', n, res);
    fprintf('a_k = '); fprintf('  %f', a);  fprintf('\n');

    figure(1); subplot(2, 3, n-1);
    plot(x, y, 'wo', x, v, 'r-', 'LineWidth', 1.2, 'MarkerSize', 3);
    grid on; 
    
    legend('dati', ['p_', num2str(n), '(x)'], 'Location', 'best');
    title(['n = ', num2str(n)]);


    pause(0.3);
end

% Il grado corretto e' n = 4.
% - Grafico: per n = 2, 3 il polinomio non segue i dati; per n = 4 li
%   segue tutti e per n = 5, 6, 7 la curva resta uguale.
% - Residuo: da n = 3 a n = 4 cala da 1.29 a 1.75e-4; da n = 4 a n = 7
%   scende solo a 1.55e-4, quindi il miglioramento e' trascurabile.
% - Coefficienti: per n > 4 quelli delle potenze superiori a 4 sono quasi
%   nulli (per n = 5, a_5 = -7.2e-5) e gli altri restano quasi invariati,
%   mentre a_4 = 1 non e' trascurabile.

% n = 4   r_n = 1.750e-04
% a_k =   0.999976  -2.999885  0.299826  -0.999912  0.600041

% p_4(x) = x^4 - 3x^3 + 0.3x^2 - x + 0.6