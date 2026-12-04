function report = run_lte_limit()
%RUN_LTE_LIMIT Nonreactive heating versus the constrained common-T equations.
root=fileparts(fileparts(mfilename('fullpath')));
[p,s,o]=demo_case('heating',40);p.rtol=1e-8;p.atol=1e-11;
times=linspace(0,o.tEnd,121)';c=s.controls(1,:);y0=plt.initial(p);
opts=odeset('RelTol',1e-9,'AbsTol',1e-12,'MaxStep',60,'InitialStep',1e-6);
[~,lte]=ode15s(@(t,y)lte_rhs(t,y,c,p),times,y0,opts);
factors=[1 10 100 1000];report.rows=zeros(4,4);report.runtime=version;
for k=1:4
 q=p;q.chih=p.chih*factors(k);
 opts=odeset(opts,'Jacobian',@(t,y)plt.jacobian(t,y,c,q));
 timer=tic;[~,v]=ode15s(@(t,y)plt.rhs(t,y,c,q),times,y0,opts);elapsed=toc(timer);
 gap=abs(v(:,1:p.N)-v(:,p.N+1:2*p.N));
 delta=abs(v(:,p.N+1:2*p.N)-lte(:,p.N+1:2*p.N));
 report.rows(k,:)=[factors(k),max(gap,[],'all'),max(delta,[],'all'),elapsed];
end
report.times=times;report.reference=lte;
report.columns={'hMultiplier','maxPhaseGap_C','maxMatrixDifferenceToLTE_C','time_s'};
save(fullfile(root,'results','lte_limit.mat'),'report','-v7');
writematrix(report.rows,fullfile(root,'results','lte_limit.csv'));
end
function dy=lte_rhs(t,y,c,p)
n=p.N;s=plt.stateProperties(y,c,p);dy=plt.rhs(t,y,c,p);
B=p.cv-p.Rv/p.Rda*p.cda;
ET=s.eg*p.p*p.cda*273.15./(p.Rda*(s.Tg+273.15).^2)+s.qv*B;
Cs=p.rho_bd*(p.cd+p.cl*s.X);
dT=(ET.*dy(1:n)+Cs.*dy(n+1:2*n))./(ET+Cs);
dy(1:n)=dT;dy(n+1:2*n)=dT;
end
