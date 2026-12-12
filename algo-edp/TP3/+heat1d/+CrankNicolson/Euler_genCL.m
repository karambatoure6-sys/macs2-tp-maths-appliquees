% Schéma de Crank-Nicolson pour la chaleur 1D avec conditions aux limites de Robin (générales).
function [t,x,u]=Euler_genCL(BVP,Nt,Nx)
  x=linspace(BVP.a, BVP.b, Nx+1)';
  t=linspace(BVP.t0, BVP.t0+BVP.T, Nt+1)';
  ht=BVP.T/Nt;
  hx=(BVP.b-BVP.a)/Nx;
  u=zeros(Nx+1,Nt+1);
  vec=zeros(1,Nt+1);
  alpha=BVP.nu*(ht/(hx^2));

  A=heat1d.Lap1D(Nx+1,alpha);
  A(1,:)=0;
  A(Nx+1,:)=0;
  A(1,1)=2*hx*BVP.delta_a - 3*BVP.mu_a; A(1,2)=4*BVP.mu_a; A(1,3)=-BVP.mu_a;
  A(Nx+1,Nx+1)=2*hx*BVP.delta_b + 3*BVP.mu_b; A(Nx+1,Nx)=-4*BVP.mu_b; A(Nx+1,Nx-1)=BVP.mu_b;

  B=heat1d.Lap1D(Nx+1,-alpha);
  B(1,:)=0;
  B(Nx+1,:)=0;

  u(:,1)=BVP.u0(x);

  for n=1:Nt
    vec=[2*hx*BVP.ga(t(n+1)); (B*u(:,n))(2:Nx) + (ht/2)*(BVP.f(t(n+1),x(2:Nx)) + BVP.f(t(n),x(2:Nx))); 2*hx*BVP.gb(t(n+1))];
    u(:,n+1)=A\vec;
  endfor
end

