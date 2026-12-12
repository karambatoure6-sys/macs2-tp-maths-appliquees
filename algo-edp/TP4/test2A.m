% Test de Lap2DBijectionVect1 sur une solution polynomiale exacte.
clear all; close all; clc;

Nx = 10;
Ny = 10;
N = (Nx+1)*(Ny+1);
hx = 0.5; hy = 0.5;

% On genere la matrice
A = Lap2DBijectionVect1(Nx, Ny, hx, hy);

% On discrétise le domaine
x = linspace(0, 5, 11);
y = linspace(0, 5, 11);

% Solution exacte :
u = @(x, y) x.^3 + y.^3 + y.^2;
u_exact = u(x', y)(:);

% Laplacien de la solution exacte :
F = @(x, y) 6*x + 6*y + 2; % fonction second membre
G = F(x', y)(:); % second membre sous forme de vecteur


% On regarde si la matrice laplacien 2D approxime bien le laplacien d'un polynome
% On vérifie seulement pour les points interieurs.

BD = BordDomaine(Nx, Ny);
idxBD = unique([BD.Sud, BD.Nord, BD.Est, BD.Ouest]);
idxBDc = setdiff(1:N, idxBD);

V = -A*u_exact;

err = norm( V(idxBDc) - G(idxBDc) )

