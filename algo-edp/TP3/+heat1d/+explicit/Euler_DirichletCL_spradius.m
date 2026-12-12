% Rayon spectral de la matrice d'itération du schéma explicite en fonction de Nt (étude de stabilité).
clear all
close all

BVP=heat1d.init.BVP_DirichletCL01();
Nx=500;
Nt=1000:1000:50000;
x=linspace(BVP.a, BVP.b, Nx+1)';
hx=(BVP.b-BVP.a)/Nx;
E=speye(Nx+1);
%B=inv(E)*F;

%Rayon spectral de B
for i=1:length(Nt)
  n=Nt(i);
  t=linspace(BVP.t0, BVP.t0+BVP.T, n+1)';
  ht=BVP.T/n;
  alpha=(BVP.nu*ht)/(hx^2);
  F=heat1d.explicit.sparseLap1D(Nx+1,alpha);
  F(1,:)=0;
  F(Nx+1,:)=0;
  %OPTS.disp=false;
  %OPTS.P=10;
  [V,D]=eigs(@(x) E\(F*x),Nx+1,4,'lm');
  lambda=diag(D);
  Rayon_spectrale=max(abs(lambda));
  printf("Nt=%d |(nu*ht)/hx^2=%.5f | Rayon_spectrale=%.5f \n",n,alpha,Rayon_spectrale);
end

