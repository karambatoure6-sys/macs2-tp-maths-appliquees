% Norme L-infini en espace de U, calculée à chaque instant (une valeur par colonne).
function Ninf=norm(U,type)
% Calcul de la norme L^\infty de U en espace
% INPUT :
%   U: matrice de dimension (nx,nt)
% OUTPUT :
%   Ninf :  vecteur de dimension nt
if nargin==1,type=inf;end
[nx,nt]=size(U);
Ninf=zeros(1,nt);
for n=1:nt
    Ninf(n)=norm(U(:,n),type);
end
