% Matrice du laplacien 2D assemblée avec une seule boucle.
function A = Lap2DOneLoop(Nx, Ny, hx, hy)
  % Genere la matrice A avec une seule boucle :

  nx = Nx + 1;
  ny = Ny + 1;
  N = nx * ny;

  % Pré-allocation : 5 coefficients max par ligne
  I = [];
  J = [];
  K = [];

  count = 0;

  % Coefs de la matrice
  beta_x = -1/(hx^2);
  beta_y = -1/(hy^2);
  nu = 2 * ( (1/hx^2) + (1/hy^2) );

  % varaibles utiles à la vectorisation de la 2em boucle :
  i = 1:Nx-1;
  O = ones(1, Nx-1);

  for j=1:Ny-1

  k = bijF(i, j, nx);

  % diagonale
  I = [I, k];
  J = [J, k];
  K = [K, nu*O];

  % voisin est :
  I = [I, k];
  J = [J, k+1];
  K = [K, beta_x*O];

  % voisin ouest :
  I = [I, k];
  J = [J, k-1];
  K = [K, beta_x*O];

  % voisin nord :
  I = [I, k];
  J = [J, k+nx];
  K = [K, beta_y*O];

   % voisin sud :
  I = [I, k];
  J = [J, k-nx];
  K = [K, beta_y*O];
  endfor

  % Création de la matrice creuse
  A = sparse(I, J, K, N, N);


end
