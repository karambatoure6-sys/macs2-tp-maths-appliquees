% Affiche la solution numérique, la solution exacte et l'erreur.
Uex=fsftx1d.eval(BVP.uex,t,x); % Solution exacte
Err=abs(u-Uex);
Ninf=fsftx1d.norm(Err,Inf);
fprintf('Erreur relative  (max en temps et espace) : %e\n',max(Ninf)/max(max(abs(Uex))));

% Representations graphiques
if PLOT
  MIN=min(min(Uex));
  MAX=max(max(Uex));

  figure(1)
  fsftx1d.plot(t,x,u,'freq',FREQ,'title','Sol. Appr.','axis',[x(1) x(end) MIN MAX],'pause',0.1)

  MAX=max(max(Err));
  if MAX >1, AXIS=[]; else, AXIS=[x(1) x(end) 0 MAX];end

  figure(2)
  fsftx1d.plot(t,x,Err,'freq',FREQ,'title','Erreur','axis',AXIS,'pause',0.1)

  figure(3)
  plot(t,Ninf);
  xlabel('t')
  title('Erreur en norme L^\infty en espace')
end
