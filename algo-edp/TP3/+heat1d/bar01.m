% Application : température dans une barre chauffée à ses extrémités (schéma implicite).
clear all
close all

PLOT = 1;
FREQ = 20;

% 1. Initialisation de la structure BVP
BVP.a=0;BVP.b=6;
BVP.t0=0;BVP.T=10;
BVP.nu=3;
BVP.f=@(t,x) 0;
BVP.u0=@(x) 10;
BVP.ga=@(t) (10 +90*t)*(0<t<1) + 100*(t>1);
BVP.gb=@(t) (10 +90)*(0<t<1) + 80*(t>1);

% 2. Parametres de discretisation
Nx=100;
Nt=500;

% 3. Resolution par le schema d'EULER implicite
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%     Fonction non fournie : A IMPLEMENTER
disp('Calcul en cours...')
[t,x,u]=heat1d.implicit.Euler_DirichletCL(BVP,Nt,Nx);
disp('Fin du calcul.')
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% 4. Erreur
if PLOT
  MIN=min(min(u));
  MAX=max(max(u));

  figure(1)
  fsftx1d.plot(t,x,u,'freq',FREQ,'title','Sol. Appr.','axis',[x(1) x(end) MIN MAX],'pause',0.1);
end


