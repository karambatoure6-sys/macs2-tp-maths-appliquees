% Matrice de rigidité P1 en 1D.
function K=Stiffness(h)
% STIFFNESS - Computes 1D Stiffness Matrix for P1 finite elements
% Parameters:
%   h   : array of mesh size (1d array)

n=length(h);       % number of mesh elements
K=sparse(n+1,n+1);

% loop on mesh elements [X(i),X(i+1)]
for k=1:n
  K(k:k+1,k:k+1)=K(k:k+1,k:k+1)+1/h(k)*[1 -1;-1 1];
end





