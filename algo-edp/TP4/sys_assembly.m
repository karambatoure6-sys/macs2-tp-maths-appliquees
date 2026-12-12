% Assemble le système linéaire de Poisson 2D avec conditions de Dirichlet, puis le résout.
function [U, B] = sys_assembly(Nx, Ny, a, b, c, d, f, g)

  % Constantes utiles à la fonction :
  nx = Nx+1;
  ny = Ny+1;
  N = nx*ny;

  x = linspace(a, b, nx);
  y = linspace(c, d, ny);
  hx = (b-a)/Nx;
  hy = (d-c)/Ny;

  [I, J] = bijRecF(1:N, nx);
  X=x(I+1);Y=y(J+1);

  BD = BordDomaine(Nx, Ny);
  idxBD = unique([BD.Sud, BD.Nord, BD.Ouest, BD.Est]);
  idxBDc = setdiff(1:N, idxBD);

  F = zeros(N, 1);
  Fcl = zeros(N, 1);
  B = zeros(N, 1);

  % Construction de la matrice sans les conditions aux limites
  A = Lap2DBijectionVect1(Nx, Ny, hx, hy);

  % Matrice avec condition aux limites
  Acl = sparse(idxBD, idxBD, ones(1, length(idxBD)), N, N);

  % Matrice finale
  U = A + Acl;

  % On assemble le second membre :
  % vecteurs sans les conditions limites :
  F(idxBDc) = f(X(idxBDc), Y(idxBDc));

  % vecteurs ne contenant que les conditions limites :
  Fcl(idxBD) = g(X(idxBD), Y(idxBD));
  % Assemblage final du second membre
  B = F + Fcl;

end
