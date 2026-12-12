% Indices des nœuds sur les bords Sud, Nord, Ouest et Est du rectangle.
function bord = BordDomaine(Nx, Ny)

  nx = Nx+1;
  ny = Ny+1;
  N = nx*ny;

  bord.Sud = 1:nx;
  bord.Nord = (Ny*nx) : N;
  bord.Ouest = 1 : nx : (Ny*nx+1);
  bord.Est = nx : nx : N;

end
