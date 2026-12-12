% Matrice de masse P1 en 1D.
function M=Mass(h)
% MASS - Computes 1D Mass Matrix for P1 finite elements
% Parameters:
%   h   : array of mesh size (1d array)

n=length(h);       % number of mesh elements
M=sparse(n+1,n+1);

% loop on mesh elements [X(i),X(i+1)]
for k=1:n
  M(k:k+1,k:k+1)=M(k:k+1,k:k+1)+h(k)*[1/3 1/6;1/6 1/3];
end







