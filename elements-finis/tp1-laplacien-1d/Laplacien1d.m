% Éléments finis P1 pour -u'' = f en 1D, conditions de Dirichlet.
function [U,M,K]=Laplacien1d(f,ug,ud,X)

% LAPLACIEN1D - solve Laplace equation with P1 finite elements
% and Dirichlet B.C.
% - u''(x) = f(x) in [X(1),X(end)]
% u(X(1))=ug
% u(X(end))=ud
% X is a uniform mesh (1d array)

% matrix (using sparse format)
h=X(2:end)-X(1:end-1);
M=Mass(h);
K=Stiffness(h);

% right-hand side
b=M*(f(X));

% Dirichlet B.C.
K(1,1)=1; K(1,2:end)=0;
K(end,end)=1; K(end,1:end-1)=0;
b(1)=ug;
b(end)=ud;

% Solve the system KU=b
U=K\b;

