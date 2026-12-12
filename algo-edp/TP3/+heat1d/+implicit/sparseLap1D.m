% Matrice tridiagonale creuse du laplacien 1D (schéma implicite).
function A=sparseLap1D(N,c)
  I=[1:N 1:N-1 2:N];
  J=[1:N 2:N 1:N-1];
  V=[ones(1,N)+2*c*ones(1,N) -c*ones(1,N-1) -c*ones(1,N-1)];
  A=sparse(I,J,V,N,N);
end


