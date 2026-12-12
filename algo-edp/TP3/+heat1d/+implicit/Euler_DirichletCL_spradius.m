% Rayon spectral de la matrice d'itération du schéma implicite en fonction de Nt (étude de stabilité).
clear all
close all

BVP=heat1d.init.BVP_DirichletCL01();
Nx=500;
Nt=1000:1000:50000;
x=linspace(BVP.a, BVP.b, Nx+1)';
hx=(BVP.b-BVP.a)/Nx;
F=speye(Nx+1);F(1)=0;F(end)=0;
%B=inv(E)*F;

%Rayon spectral de B
for i=1:length(Nt)
  n=Nt(i);
  t=linspace(BVP.t0, BVP.t0+BVP.T, n+1)';
  ht=BVP.T/n;
  alpha=(BVP.nu*ht)/(hx^2);
  E=heat1d.implicit.sparseLap1D(Nx+1,alpha);
  E(1,:)=0;
  E(Nx+1,:)=0;
  E(1,1)=1;
  E(Nx+1,Nx+1)=1;
  [V,D]=eigs(@(x) E\(F*x),Nx+1,4,'lm');
  lambda=max(abs(D));
  Rayon_spectrale=max(lambda);
  printf("Nt=%d |(nu*ht)/hx^2=%.5f | Rayon_spectrale=%.5f \n",n,alpha,Rayon_spectrale);
end

