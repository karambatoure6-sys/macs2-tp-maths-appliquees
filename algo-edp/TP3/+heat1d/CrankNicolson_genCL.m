% Script : résolution par Crank-Nicolson avec conditions de Robin, et comparaison à la solution exacte.
clear all
close all

PLOT= 1; % 0: sans graphiques, 1: avec graphiques
FREQ=5; % frequence de representation graphique

% 1.Initialisation de la structure BVP
Nt=500;
Nx=100;

% 2. Parametres de discretisation
BVP=heat1d.init.BVP_genCL03();

% 3. Resolution par le schema d'EULER implicite
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
disp('Calcul en cours...')
[t,x,u]=heat1d.CrankNicolson.Euler_genCL(BVP,Nt,Nx);
disp('Fin du calcul.')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Representations graphiques
%Solution approchée et erreur
heat1d.show01

% Solution exacte
Uex=fsftx1d.eval(BVP.uex,t,x);
if PLOT
  MIN=min(min(Uex));
  MAX=max(max(Uex));
  figure(4)
  fsftx1d.plot(t,x,Uex,'freq',FREQ,'title','Sol. Exacte.','axis',[x(1) x(end) MIN MAX],'pause',0.1);
end
