clear;
clc;
addpath('../utilities');

%% ES1

% EULERO IMPLICITO GENERALE

% u_{n+1} = u_n + h * f(t_{n+1}, u_{n+1})

% Qui f(t, y) = A*y, quindi sostituisco:

% u_{n+1} = u_n + h * A * u_{n+1}