% Matrice du laplacien 2D (5 points) assemblée nœud par nœud avec la bijection (i,j) -> k.
function A = Lap2DBijection00(Nx, Ny, hx, hy)

  nx = Nx + 1;
  ny = Ny + 1;
  N = nx * ny;

  % Pré-allocation : 5 coefficients max par ligne
  I = zeros(5*N, 1);
  J = zeros(5*N, 1);
  K = zeros(5*N, 1);

  count = 0;

  % Coefs de la matrice
  beta_x = -1/(hx^2);
  beta_y = -1/(hy^2);
  nu = 2 * ( (1/hx^2) + (1/hy^2) );

  % Remplissage de I, J et K (on ne boucle que sur les points interieurs de la matrice)
  for j = 1:Ny-1
    for i = 1:Nx-1

      % On récupère l'indice global k de la ligne courante
      row_k = bijF(i, j, nx);

      % --- Terme diagonal ---
      count = count + 1;
      I(count) = row_k;
      J(count) = row_k;
      K(count) = nu;

      % --- Voisin Est (i+1) ---
      count = count + 1;
      I(count) = row_k;            % Ligne courante
      J(count) = bijF(i+1, j, nx); % Colonne du voisin
      K(count) = beta_x;

      % --- Voisin Ouest (i-1) ---
      count = count + 1;
      I(count) = row_k;
      J(count) = bijF(i-1, j, nx);
      K(count) = beta_x;

      % --- Voisin Nord (j+1) ---
      count = count + 1;
      I(count) = row_k;
      J(count) = bijF(i, j+1, nx);
      K(count) = beta_y;

      % --- Voisin Sud (j-1) ---
      count = count + 1;
      I(count) = row_k;
      J(count) = bijF(i, j-1, nx);
      K(count) = beta_y;

    end
  end

  % Ajustement de la taille des vecteurs à ce qui a été réellement rempli
  I = I(1:count);
  J = J(1:count);
  K = K(1:count);

  % Création de la matrice creuse
  A = sparse(I, J, K, N, N);

end

