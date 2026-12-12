% Script : rayon spectral du schéma de Crank-Nicolson en fonction du pas de temps.
clear all
close all

Nx=100;
Nt=100:100:10000;

BVP=heat1d.init.BVP_genCL03();
x=linspace(BVP.a, BVP.b, Nx+1)';
hx=(BVP.b-BVP.a)/Nx;


for i=1:length(Nt)
  n=Nt(i);
  t=linspace(BVP.t0, BVP.t0+BVP.T, n+1)';
  ht=BVP.T/n;
  alpha=(BVP.nu*ht)/(hx^2);
  F=heat1d.Lap1D(Nx+1,-alpha);
  F(1,:)=0;
  F(Nx+1,:)=0;

  E=heat1d.Lap1D(Nx+1,alpha);
  E(1,:)=0;
  E(Nx+1,:)=0;
  E(1,1)=2*hx*BVP.delta_a - 3*BVP.mu_a; E(1,2)=4*BVP.mu_a; E(1,3)=-BVP.mu_a;
  E(Nx+1,Nx+1)=2*hx*BVP.delta_b + 3*BVP.mu_b; E(Nx+1,Nx)=-4*BVP.mu_b; E(Nx+1,Nx-1)=BVP.mu_b;
  [V,D]=eigs(@(x) E\(F*x),Nx+1,4,'lm');
  lambda=max(abs(D));
  Rayon_spectrale=max(lambda);
  printf("Nt=%d |(nu*ht)/hx^2=%.5f | Rayon_spectrale=%.5f \n",n,alpha,Rayon_spectrale);
end
