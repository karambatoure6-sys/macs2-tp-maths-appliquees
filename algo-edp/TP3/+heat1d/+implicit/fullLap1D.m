% Matrice pleine du laplacien 1D (pour comparer avec le stockage creux).
function A=fullLap1D(N,c)
  A=zeros(N,N);
  A(1,1)=1+2*c;
  A(1,2)=-c;
  A(N,N-1)=-c;
  A(N,N)=1+2*c;
  for i=2:N-1
    A(i,i)=1+2*c;
    A(i,i+1)=-c;
    A(i,i-1)=-c;
  endfor
end
