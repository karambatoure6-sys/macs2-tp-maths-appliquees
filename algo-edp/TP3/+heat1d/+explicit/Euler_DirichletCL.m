% Schéma d'Euler explicite pour la chaleur 1D avec conditions de Dirichlet.
function [t,x,u]=Euler_DirichletCL(BVP,Nt,Nx)

  x=linspace(BVP.a, BVP.b, Nx+1)';
  t=linspace(BVP.t0, BVP.t0+BVP.T, Nt+1)';
  ht=BVP.T/Nt;
  hx=(BVP.b-BVP.a)/Nx;
  u=zeros(Nx+1,Nt+1);
  alpha=ht/(hx^2);

  u(:,1)=BVP.u0(x);
  for n=1:Nt
    u(1,n+1)=BVP.ga(t(n+1));
    u(Nx+1,n+1)=BVP.gb(t(n+1));
    for i=2:Nx
      u(i,n+1)=BVP.nu*alpha*u(i+1,n) + (1-2*BVP.nu*alpha) *u(i,n) + BVP.nu*alpha*u(i-1,n) + ht*BVP.f(t(n),x(i));
  endfor
 end

end


