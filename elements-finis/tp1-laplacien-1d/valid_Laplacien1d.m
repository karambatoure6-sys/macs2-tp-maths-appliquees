% Validation de Laplacien1d : exactitude sur les polynômes de degré 1, puis ordre 2 en norme L2.

% VALID_LAPLACIEN1D - solve Laplace equation with P1 finite elements
% and Dirichlet B.C.
% - u''(x) = f(x) in [X(1),X(end)]
% u(X(1))=ug
% u(X(end))=ud
% comparison with an exact solution uex(x)=sin(3x);

test=1  % choose 0 for testing the ordrer 2 in L2 norm, or 1 for testing if the scheme is exact
        % for a polynomial of degree 1

% -- physical data ---
a = 0;           % lobal domain [a,b]
b = 1;

if test==0
  uex=@(x) sin(3*x);       % exact solution
  d2uex=@(x) -9*sin(3*x);
elseif test==1
  uex=@(x) 1+x;
d2uex=@(x) zeros(size(x));
  else ('error : choose 0 or 1 for <test> ')
end
f = @(x) -d2uex(x);
ug=uex(a);
ud=uex(b);
%-------------------------

% -- numerical data --
n = 200;         % n number of mesh elements
%-------------------------

X =linspace(a,b,n+1)';            % mesh
Uex=uex(X);                     % exact solution
[U,M,K]=Laplacien1d(f,ug,ud,X);    % discrete solution

% Plot solutions
figure(1)
clf;
plot(X,U,'m*',X,Uex,'b')
xlabel('x','Fontsize',14)
legend('discrete solution','exact solution')

% relative L2 error
errL2rel=norm(M*(U-Uex)+K*(U-Uex))/norm(M*Uex+K*Uex)

