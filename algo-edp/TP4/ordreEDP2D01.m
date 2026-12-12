% Ordre de convergence en espace du solveur de Poisson 2D.
%% Script court pour l'ordre de convergence
clear; clc; close all;

% Cas test
u_ex = @(x,y) sin(2*pi*x) .* sin(2*pi*y);
f = @(x,y) 8*pi^2 * sin(2*pi*x) .* sin(2*pi*y);
g = @(x,y) u_ex(x,y);

% Niveaux de grille
N_list = [5, 10, 20, 40, 80];
err_list = [];

fprintf('Ordre de convergence:\n');

for k = 1:length(N_list)
    Nx = N_list(k); Ny = N_list(k);

    % Assemblage et résolution
    [U_mat, B_vec] = sys_assembly(Nx, Ny, 0, 1, 0, 1, f, g);
    U_app = U_mat \ B_vec;

    % Calcul de l'erreur
    nx = Nx + 1; N = nx*(Ny+1);
    [I, J] = bijRecF(1:N, nx);
    x = linspace(0, 1, nx); y = linspace(0, 1, Ny+1);
    err_list(k) = norm(U_app - u_ex(x(I+1)', y(J+1)'), inf);

    fprintf('N=%d, h=%.3f, err=%.2e\n', Nx, 1/Nx, err_list(k));
end

% Calcul de l'ordre
h_list = 1./N_list;
p = polyfit(log(h_list), log(err_list), 1);

% Graphique
figure;
loglog(h_list, err_list, 'o-', 'LineWidth', 2);
hold on;
loglog(h_list, exp(p(2))*h_list.^p(1), 'r--');
grid on;
xlabel('h'); ylabel('Erreur L∞');
title(['Ordre de convergence: p = ', num2str(p(1), '%.2f')]);
legend('Erreur', ['pente ', num2str(p(1), '%.2f')]);

fprintf('\nOrdre mesuré: %.3f (attendu: 2)\n', p(1));
