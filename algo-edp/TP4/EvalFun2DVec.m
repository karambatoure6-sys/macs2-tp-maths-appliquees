% Évalue une fonction f(x,y) sur la grille 2D (version vectorisée).
function F = EvalFun2DVec(f, x, y)

  nx = length(x);
  ny = length(y);
  F = zeros(nx*ny, 1);

  % On gere les cas ou x et y vecteurs lignes ou colonne :
  if( size(x,1) == 1)
    Xtemp = ones(nx, 1)*x;
    Ytemp = (ones(ny, 1)*y)';
  else
    Xtemp = x*ones(1, nx);
    Ytemp = (y*ones(1, ny))';

  end

  X = Xtemp(:);
  Y = Ytemp(:);

  F = f(X, Y);

end
