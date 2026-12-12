% Script : résolution par Euler implicite (Dirichlet) et comparaison à la solution exacte.
clear all
close all

PLOT= 1; % 0: sans graphiques, 1: avec graphiques
FREQ=5; % frequence de representation graphique

% 1.Initialisation de la structure BVP
BVP=heat1d.init.BVP_DirichletCL01();

% 2. Parametres de discretisation
Nx=100;
Nt=500;

% 3. Resolution par le schema d'EULER implicite
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     Fonction non fournie : A IMPLEMENTER
disp('Calcul en cours...')
[t,x,u]=heat1d.implicit.Euler_DirichletCL(BVP,Nt,Nx,'sparse',false );
disp('Fin du calcul.')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

heat1d.show01
