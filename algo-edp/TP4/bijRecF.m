% Numérotation inverse : indice k -> couple (i,j) de la grille 2D.
function [i, j] = bijRecF(k, nx)

  j = floor( (k-1)/nx );
  i = rem(k-1, nx);

end
