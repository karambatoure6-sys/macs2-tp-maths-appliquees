% Ordre de convergence en temps des schémas explicite et implicite (Dirichlet).
clear all
close all

Nx=50;
Nt_1=[200:200:600,600,750,1000:2000:10000];
Nt_2=[200:100:600,610:10:650,700:100:1500];
BVP=heat1d.init.BVP_DirichletCL03();
ht_1=zeros(size(Nt_1));
ht_2=zeros(size(Nt_2));
hx=(BVP.b-BVP.a)/Nx;
erreur1_imp=zeros(size(Nt_1));
erreur2_imp=zeros(size(Nt_2));
erreur1_exp=zeros(size(Nt_1));
erreur2_exp=zeros(size(Nt_2));

for i=1:length(Nt_1)
    n=Nt_1(i);
    ht_1(i)=BVP.T/n;
    [t,x,u_approx1_imp]=heat1d.implicit.Euler_DirichletCL(BVP,n,Nx);
    [t,x,u_approx1_exp]=heat1d.explicit.Euler_DirichletCL(BVP,n,Nx);
##    for m=1:Nx+1
##      for k=1:n+1
##        u_exact(m,k)=BVP.uex(t(k),x(m));
##      endfor
##    endfor
    u_exact=fsftx1d.eval(BVP.uex,t,x);

    erreur1_imp(i)=max(abs( u_exact(:)-u_approx1_imp(:)));
    erreur1_exp(i)=max(abs( u_exact(:)-u_approx1_exp(:)));
end

for i=1:length(Nt_1)
  if erreur1_imp(i)>1
    erreur1_imp(i)=1;
  end
  if erreur1_exp(i)>1
    erreur1_exp(i)=1;
  end
end


for i=1:length(Nt_2)
   n=Nt_2(i);
   ht_2(i)=BVP.T/n;
   [t,x,u_approx2_imp]=heat1d.implicit.Euler_DirichletCL(BVP,n,Nx);
   [t,x,u_approx2_exp]=heat1d.explicit.Euler_DirichletCL(BVP,n,Nx);
##   for m=1:Nx+1
##     for k=1:n+1
##        u_exact1(m,k)=BVP.uex(t(k),x(m));
##      endfor
##   endfor
  u_exact1=fsftx1d.eval(BVP.uex,t,x);

  erreur2_imp(i)=max(abs( u_exact1(:)-u_approx2_imp(:)));
  erreur2_exp(i)=max(abs( u_exact1(:)-u_approx2_exp(:)));
end


for i=1:length(Nt_2)
  if erreur2_imp(i)>1
    erreur2_imp(i)=1;
  end
  if erreur2_exp(i)>1
    erreur2_exp(i)=1;
  end
end


figure(1); clf;
subplot(1,2,1)
loglog(ht_1, erreur1_exp, 'b-o', 'DisplayName', sprintf('Euler exp'));
hold on;
loglog(ht_1, erreur1_imp, 'mo-s', 'DisplayName', sprintf('Euler imp'));
loglog(ht_1, ht_1, 'k-d', 'DisplayName', 'O(ht)');
loglog(ht_1, ht_1.^2, 'k-s', 'DisplayName', 'O(ht^2)');
plot([hx^2/(2*BVP.nu) hx^2/(2*BVP.nu)], ylim, 'r-', 'Linewidth', 2,'DisplayName', 'CFL : nu*ht/(hx^2)=1/2');
xlabel('ht');
ylabel('Error with infini norm');
title('Order with fixed hx=(b-a)/Nx et Nx=50');
legend('Location', 'northwest');
grid on;
ylim([(ht_1(end))^2,1]);
xlim([ht_1(end),ht_1(1)]);

subplot(1,2,2);
loglog(ht_2*(10^3), erreur2_exp, 'b-o', 'DisplayName', sprintf('Euler exp'));
hold on;
loglog(ht_2*(10^3), erreur2_imp, 'mo-s', 'DisplayName', sprintf('Euler imp'));
loglog(ht_2*(10^3), ht_2, 'k-d', 'DisplayName', 'O(ht)');
loglog(ht_2*(10^3), ht_2.^2, 'k-s', 'DisplayName', 'O(ht^2)');
plot([hx^2/(2*BVP.nu) hx^2/(2*BVP.nu)]*(10^3), ylim, 'r-', 'Linewidth', 2,'DisplayName', 'CFL : nu*ht/hx^2=1/2');
xlabel('ht');
ylabel('Error with infini norm');
title('Order with fixed hx=(b-a)/Nx et Nx=50');
legend('Location', 'northwest');
grid on;
ylim([(ht_2(end))^2,1]);
xlim([ht_2(end)*10^3,ht_2(1)*10^3]);






