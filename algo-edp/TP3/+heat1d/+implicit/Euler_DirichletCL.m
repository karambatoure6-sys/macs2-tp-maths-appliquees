% Schéma d'Euler implicite pour la chaleur 1D avec conditions de Dirichlet.
function [t,x,u]=Euler_DirichletCL(BVP,Nt,Nx,varargin)
  ip=inputParser;
  ip.PartialMatching=false;
  ip.addParameter('sparse',true);
  ip.parse(varargin{:});

  x=linspace(BVP.a, BVP.b, Nx+1)';
  t=linspace(BVP.t0, BVP.t0+BVP.T, Nt+1)';
  delta_t=BVP.T/Nt;
  delta_x=(BVP.b-BVP.a)/Nx;
  u=zeros(Nx+1,Nt+1);
  vec=zeros(1,Nt+1);

  if ip.Results.sparse
    A=heat1d.implicit.sparseLap1D(Nx+1,BVP.nu*(delta_t/(delta_x^2)));
  else
    A=heat1d.implicit.fullLap1D(Nx+1,BVP.nu*(delta_t/(delta_x^2)));
  endif

  A(1,:)=0;
  A(Nx+1,:)=0;
  A(1,1)=1;
  A(Nx+1,Nx+1)=1;

  u(:,1)=BVP.u0(x);

  for n=1:Nt
    vec=[BVP.ga(t(n+1)); u(:,n)(2:Nx) + delta_t*BVP.f(t(n+1),x(2:Nx)); BVP.gb(t(n+1))];
    u(:,n+1)=A\vec;
  endfor

end



