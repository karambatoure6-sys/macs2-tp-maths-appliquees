% Matrice du laplacien 2D construite par blocs.
function A = Lap2Dbloc00(Nx, Ny, hx, hy)
  % LAP2DBLOC00 Génère la matrice Laplacien 2D par assemblage de blocs.
  % Utilise deux boucles imbriquées sur les indices de blocs.

  nx = Nx + 1;
  ny = Ny + 1;
  N = nx * ny;

  % Coefficients
  beta_x = -1/(hx^2);
  beta_y = -1/(hy^2);
  mu = 2 * ( (1/hx^2) + (1/hy^2) );

  % Préparation des Blocs Types

  % Bloc Diagonal
  % Diagonale: mu, Voisins: beta_x
  e = ones(nx, 1);
  D = spdiags([beta_x*e, mu*e, beta_x*e], -1:1, nx, nx);
  % Condition limite Ouest/Est : Lignes 1 et nx nulles
  D(1, :) = 0;
  D(nx, :) = 0;

  % Bloc Hors-Diagonal
  % Diagonale: beta_y
  M = spdiags(beta_y*e, 0, nx, nx);
  % Condition limite Ouest/Est : Lignes 1 et nx nulles
  M(1, :) = 0;
  M(nx, :) = 0;

  % --- Assemblage via Boucles sur Blocs ---

  % Estimation pour pré-allocation (5 diagonales * N points)
  max_nz = 5 * N;
  I = zeros(max_nz, 1);
  J = zeros(max_nz, 1);
  V = zeros(max_nz, 1);
  count = 0;

  % Boucle sur les blocs ligne
  for r_block = 1:ny
    % Boucle sur les blocs colonnes
    for c_block = 1:ny

      % --- Gestion Bords Sud / Nord ---
      % Si on est sur la première ou dernière rangée de blocs, on laisse tout à 0
      if (r_block == 1) || (r_block == ny)
        continue; % On passe au suivant (les lignes restent à 0)
      end

      % --- Sélection du Bloc ---
      M_current = [];

      if r_block == c_block
        % Bloc Diagonal (Interaction sur la même ligne y)
        M_current = D;

      elseif abs(r_block - c_block) == 1
        % Bloc Voisin direct (Interaction y-1 ou y+1)
e        M_current = M;

      else
        % Blocs éloignés (pas d'interaction) -> Zéros
        continue;
      end

      % --- Extraction et Stockage des valeurs ---
      % On récupère les indices locaux (relatifs au bloc nx*nx)
      [rows_local, cols_local, vals] = find(M_current);
      n_vals = length(vals);

      % Conversion en indices globaux dans la grande matrice N*N
      row_offset = (r_block - 1) * nx;
      col_offset = (c_block - 1) * nx;

      rows_global = rows_local + row_offset;
      cols_global = cols_local + col_offset;

      % Ajout aux listes
      I(count+1 : count+n_vals) = rows_global;
      J(count+1 : count+n_vals) = cols_global;
      V(count+1 : count+n_vals) = vals;

      count = count + n_vals;

    end
  end

  % Création finale de la matrice
  % On coupe les tableaux à la taille réelle utilisée
  I = I(1:count);
  J = J(1:count);
  V = V(1:count);

  A = sparse(I, J, V, N, N);

end
