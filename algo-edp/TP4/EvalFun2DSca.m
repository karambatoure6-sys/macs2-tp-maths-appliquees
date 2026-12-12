% Évalue une fonction scalaire f(x,y) sur la grille 2D.
function F = EvalFun2DSca(f, x, y)

  nx = length(x);
  ny = length(y);
  F = zeros(nx*ny, 1);
  k = 1;

  for j=1:ny
    for i=1:nx

      F(k) = f(x(i), y(j));

    endfor
  endfor


end
