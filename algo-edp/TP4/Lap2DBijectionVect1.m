% Matrice du laplacien 2D, assemblage vectorisé (sans boucle sur les nœuds).
function A = Lap2DBijectionVect1(Nx,Ny,hx,hy)
  % Fonction réalisée en binome avec Yacques Cheng Li

  nx = Nx+1;
  ny = Ny+1;
  N = nx*ny;
  mu = (2/hx^2) + (2/hy^2);
  beta_x = -1/(hx*hx);
  beta_y = -1/(hy*hy);
  A = sparse(N, N);


  j = 1:Ny-1;
  i = 1:Nx-1;
  k = bijF(i',j,nx)(:);

  % Assemblage de la matrice sans boucles :
  % diagonale
  A += sparse(k, k, ones(size(k)(1), 1)*mu, N, N);
  % voisin ouest
  A += sparse(k, k-1, ones(size(k)(1), 1)*beta_x, N, N);
  % voisin est
  A += sparse(k, k+1, ones(size(k)(1), 1)*beta_x, N, N);
  %voisin nord :
  A += sparse(k, k-nx, ones(size(k)(1), 1)*beta_y, N, N);
  % voisin sud :
  A += sparse(k, k+nx, ones(size(k)(1), 1)*beta_y, N, N);


end
