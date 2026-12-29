clear;
clc;
addpath('../utilities');

%% ES1
% y(1) = x; y(2) = y

f1 = @(x, y) x.^3 + y - 2*x.^2 - 2;
f2 = @(x, y) x.^2 - y.^2 + 4;

% radici lette dal grafico, una per colonna
R = [ 0,   2.72,   1.79 ;         % x
      2,  -3.38,   2.68 ];        % y

figure(1); clf
fimplicit(f1, [-2, 4, -5, 5], 'b', 'LineWidth', 1.5); hold on; grid on
fimplicit(f2, [-2, 4, -5, 5], 'r', 'LineWidth', 1.5)
plot(R(1,:), R(2,:), 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 9)
text(R(1,1)-0.6, R(2,1)+0.6, 'multipla (tangenti)')
text(R(1,2)+0.2, R(2,2),     'semplice')
text(R(1,3)+0.2, R(2,3)-0.4, 'semplice')
xlabel('x'); ylabel('y'); title('Radici del sistema: intersezioni di f1 = 0 e f2 = 0')
legend('f1 = 0', 'f2 = 0', 'radici', 'Location', 'southwest')

% 0, 2              => radice multipla, punto di tangenza
% 2.719, -3.375     => radice semplice
% 1.772, 2.672      => radice semplice
         
tol=1.e-10;

F  = @(x) [x(1)^3 + x(2) - 2*x(1)^2 - 2 ;
           x(1)^2 - x(2)^2 + 4];

JF = @(x) [3*x(1)^2 - 4*x(1),  1;
           2*x(1), -2*x(2)];

X0 = [   0.1,       2.6,       1.6 ;       % x
         2.1,      -3.3,       2.6 ];      % y
kmax = 100;

fprintf('\n%10s %12s %6s %12s %12s\n', 'x', 'y', 'iter', 'residuo', 'det(JF)')
fprintf('--------------------------------------------------------\n')
for i = 1:size(X0, 2)
    [z,k,res,ERR] = newtonsys(F, JF, X0(:,i), tol, kmax);
    fprintf('%10.6f %12.6f %6d %12.2e %12.2e\n', z(1), z(2), k, res, det(JF(z)))
end

% Le radici calcolate coincidono con quelle stimate dal grafico.
% I risultati concordano con la teoria: in (0,2) det(JF) = 0, la radice e'
% multipla e Newton ha ordine 1 (25 iterazioni). Nelle altre due
% det(JF) ~= 0, sono semplici e Newton ha ordine 2 (5 e 6 iterazioni).

X02 = [0; -1/2];
JF(X02)
det(JF(X02))
% Non si può calcolare.
% In x0 = [0; -1/2] det(JF) = 0: la Jacobiana e' singolare e il sistema
% JF*y = -F del primo passo non ha soluzione. Newton non puo' partire:
% bisogna scegliere un altro x0.
