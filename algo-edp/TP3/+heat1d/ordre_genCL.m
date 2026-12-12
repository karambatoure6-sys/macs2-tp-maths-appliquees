% Ordre de convergence en temps des schémas avec conditions de Robin.
clear all
close all

Nx=150;
Nt=[50,100,200:200:1000,1500:500:5000,7000:2000:15000];

BVP=heat1d.init.BVP_genCL01();
ht=zeros(size(Nt));
hx=(BVP.b-BVP.a)/Nx;
erreur_imp=zeros(size(Nt));
erreur_crank=zeros(size(Nt));

for i=1:length(Nt)
   n=Nt(i);
   ht(i)=BVP.T/n;
   [t,x,u_approx_imp]=heat1d.implicit.Euler_genCL(BVP,n,Nx);
   [t,x,u_approx_crank]=heat1d.CrankNicolson.Euler_genCL(BVP,n,Nx);
   u_exact=fsftx1d.eval(BVP.uex,t,x);
   erreur_imp(i)=max(abs( u_exact(:)-u_approx_imp(:)));
   erreur_crank(i)=max(abs( u_exact(:)-u_approx_crank(:)));
end



figure(1); clf;
loglog(ht, erreur_imp, 'b-o', 'DisplayName', sprintf('Euler imp.'));
hold on;
loglog(ht, erreur_crank, 'mo-s', 'DisplayName', sprintf('C.N. imp.'));
loglog(ht, ht, 'k-d', 'DisplayName', 'O(ht)');
loglog(ht, ht.^2, 'k-s', 'DisplayName', 'O(ht^2)');
xv=hx^2/(2*BVP.nu);
plot([xv xv], ylim, 'r-', 'Linewidth', 2,'DisplayName', 'CFL : nu*ht/(hx^2)=1/2');
xlabel('ht');
ylabel('Error with infini norm');
title('Order with fixed hx=(b-a)/Nx et Nx=150');
legend('Location', 'northwest');
grid on;
ylim([(ht(end))^2,1]);
xlim([ht(end),ht(1)]);

