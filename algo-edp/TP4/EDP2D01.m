% Validation du solveur de Poisson 2D (différences finies) sur un cas test à solution exacte.
% --- scriptde validation ---
clear; clc;

% Paramètres (Utilisation d'un domaine carré simple pour la validation)
Nx = 40; Ny = 40;
a = 0; b = 1; c = 0; d = 1;

% Constantes dérivées
hx = (b-a)/Nx;
hy = (d-c)/Ny;
N = (Nx+1)*(Ny+1);
nx = Nx+1;
ny = Ny+1;

% Définition du cas test
% Solution exacte
u_ex_fun = @(x,y) x.^2 + y.^2;

%    Terme source f = -Laplacien(u)
f_fun = @(x,y) -4 * ones(size(x));

%    Condition aux bords g = u_ex_fun
g_fun = @(x,y) u_ex_fun(x,y);

% Préparation du Vecteur Solution Exacte (u_exact)
x_vec = linspace(a, b, nx);
y_vec = linspace(c, d, ny);

[I, J] = bijRecF(1:N, nx);
X_nodes = x_vec(I+1)';
Y_nodes = y_vec(J+1)';
u_exact_vec = u_ex_fun(X_nodes, Y_nodes);

% Assemblage du systeme
[U_mat, B_vec] = sys_assembly(Nx, Ny, a, b, c, d, f_fun, g_fun);

% Test de cohérence : U * u_exact - B doit être proche de zéro
Erreur_coherence_vec = U_mat * u_exact_vec - B_vec;
Erreur_coherence_max = norm(Erreur_coherence_vec, inf);

fprintf('--------------------------------------\n');
fprintf('VALIDATION DU SYSTEME U*u_ex - B\n');
fprintf('Erreur Max (L_inf) : %e\n', Erreur_coherence_max);
fprintf('--------------------------------------\n');

% Résolution et Erreur Finale (Pour comparaison)
U_app = U_mat \ B_vec;
err_final_max = norm(U_app - u_exact_vec, inf);
fprintf('Erreur Max de la Solution (L_inf) : %e\n', err_final_max);

% === FIGURE 1 : Solutions numérique et exacte côte à côte ===
figure(1);
clf;

% Préparation des données pour le tracé 2D
U_app_2D = reshape(U_app, nx, ny)'; % Transformation en matrice 2D (ny x nx)
U_exact_2D = reshape(u_exact_vec, nx, ny)';
[X2D, Y2D] = meshgrid(x_vec, y_vec);

% Sous-figure gauche : Solution numérique
subplot(1, 2, 1);
surf(X2D, Y2D, U_app_2D, 'EdgeColor', 'none');
title('Solution numérique U_{app}', 'FontSize', 12);
xlabel('x', 'FontSize', 11);
ylabel('y', 'FontSize', 11);
zlabel('u_{app}', 'FontSize', 11);
colormap(jet);
shading interp;
colorbar;
view(3);
grid on;

% Sous-figure droite : Solution exacte
subplot(1, 2, 2);
surf(X2D, Y2D, U_exact_2D, 'EdgeColor', 'none');
title('Solution exacte u_{ex}', 'FontSize', 12);
xlabel('x', 'FontSize', 11);
ylabel('y', 'FontSize', 11);
zlabel('u_{ex}', 'FontSize', 11);
colormap(jet);
shading interp;
colorbar;
view(3);
grid on;

% === FIGURE 2 : Erreur entre les deux solutions ===
figure(2);
clf;

% Calcul de l'erreur absolue
err_2D = abs(U_app_2D - U_exact_2D);

% Tracé de l'erreur
surf(X2D, Y2D, err_2D, 'EdgeColor', 'none');
title('Erreur absolue |U_{app} - u_{ex}|', 'FontSize', 14);
xlabel('x', 'FontSize', 11);
ylabel('y', 'FontSize', 11);
zlabel('Erreur', 'FontSize', 11);
colormap(jet);
shading interp;
colorbar;
view(3);
grid on;

% Optimisation de l'affichage
set(gcf, 'Color', 'white');
