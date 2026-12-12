% Matrice du laplacien 2D par blocs, avec une seule boucle.
function A = Lap2DblocOneLoop(Nx, Ny, hx, hy)
  % Génère la matrice A par assemblage de blocs.
  % Optimisation : Une seule boucle sur les rangées de blocs.

  nx = Nx + 1;
  ny = Ny + 1;
  N = nx * ny;

  % --- 1. Coefficients ---
  beta_x = -1/(hx^2);
  beta_y = -1/(hy^2);
  mu = 2 * ( (1/hx^2) + (1/hy^2) );

  % Préparation des Blocs Types
  % D : Bloc Diagonal
  e = ones(nx, 1);
  D = spdiags([beta_x*e, mu*e, beta_x*e], -1:1, nx, nx);
  D(1, :) = 0; % Condition limite Ouest
  D(nx, :) = 0; % Condition limite Est

  % M : Bloc Hors-Diagonal
  M = spdiags(beta_y*e, 0, nx, nx);
  M(1, :) = 0; % Condition limite Ouest
  M(nx, :) = 0; % Condition limite Est

  % Pré-calcul des structures (Vectorisation)
  % On extrait les indices relatifs une fois pour toutes
  [rows_D, cols_D, vals_D] = find(D);
  [rows_M, cols_M, vals_M] = find(M);

  nnz_D = length(vals_D);
  nnz_M = length(vals_M);

  % Assemblage avec une seule boucle

  % Pré-allocation précise :
  % On boucle sur les lignes intérieures (2 à ny-1), car les bords sont nuls.
  nb_inner_rows = ny - 2;
  % Chaque ligne intérieure a : 1 bloc D et 2 blocs M (Sud et Nord)
  total_nz = nb_inner_rows * (nnz_D + 2 * nnz_M);

  I = zeros(total_nz, 1);
  J = zeros(total_nz, 1);
  V = zeros(total_nz, 1);

  count = 0;

  % Boucle sur les BLOCS lignes
  for r_block = 2:(ny-1)

    % Offset global de ligne pour ce bloc
    row_offset = (r_block - 1) * nx;

    % Placement du Bloc Diagonal D
    col_offset_D = (r_block - 1) * nx;

    % Vectorisation : on ajoute tous les indices de D d'un coup
    range = count+1 : count+nnz_D;
    I(range) = rows_D + row_offset;
    J(range) = cols_D + col_offset_D;
    V(range) = vals_D;
    count = count + nnz_D;

    % Placement du Voisin Sud M
    col_offset_S = (r_block - 2) * nx;

    range = count+1 : count+nnz_M;
    I(range) = rows_M + row_offset;
    J(range) = cols_M + col_offset_S;
    V(range) = vals_M;
    count = count + nnz_M;

    % Placement du Voisin Nord M
    col_offset_N = (r_block) * nx;

    range = count+1 : count+nnz_M;
    I(range) = rows_M + row_offset;
    J(range) = cols_M + col_offset_N;
    V(range) = vals_M;
    count = count + nnz_M;

  end

  % Création finale
  A = sparse(I, J, V, N, N);

end
