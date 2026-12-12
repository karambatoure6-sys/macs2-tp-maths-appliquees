% Compare les temps de calcul du schéma implicite avec une matrice pleine et une matrice creuse.
clear all
close all

PLOT= 1; % 0: sans graphiques, 1: avec graphiques
FREQ=5; % frequence de representation graphique

BVP=heat1d.init.BVP_DirichletCL03();

Nt=10:10:50
Nx=10:10:50
temps=zeros(size(Nt), size(Nx));
time=zeros(size(Nt), size(Nx));

printf("Temps d'exécution de la fonction implicit_DirichletCL utilisant un stockage plein de la matrice\n");
%Matrice pleine
for i=1:length(Nx)
  for j=1:length(Nt)
    n=Nx(i);
    m=Nt(j);
    chrono=tic;
    [t,x,u]=heat1d.implicit.Euler_DirichletCL(BVP,m,n,'sparse',false );
    temps(j,i)=toc(chrono);
    printf("Le temps d'exécution pour Nt=%d et Nx=%d est : %d\n",m,n,temps(j,i));
  endfor
end

printf("\n");
printf("Temps d'exécution de la fonction implicit_DirichletCL utilisant un stockage creux de la matrice\n");
%Matrice creuse
for i=1:length(Nx)
  for j=1:length(Nt)
    n=Nx(i);
    m=Nt(j);
    chrono=tic;
    [t,x,u]=heat1d.implicit.Euler_DirichletCL(BVP,m,n);
    time(j,i)=toc(chrono);
    printf("Le temps d'exécution pour Nt=%d et Nx=%d est : %d\n",m,n,time(j,i));
  endfor
end
