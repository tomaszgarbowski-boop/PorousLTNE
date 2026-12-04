function report = run_coupled_reference()
%RUN_COUPLED_REFERENCE Independent homogeneous five-field enthalpy test.
% Closed bed; sensible exchange, signed phase exchange and reaction are active.
% Reference integrates [Eg Es qv X qo] without calling the production RHS.
root=fileparts(fileparts(mfilename('fullpath')));
p=plt.material('reactive_bed');p.N=4;p.T0=30;p.RH0=.4;
p.Uw=0;p.kg=0;p.ks=0;p.Dv=0;p.Do=0;p.Dw=0;
p.exchangeFcn=@exchange;p.user.hvol=30;p.user.kav=.002;
y0=plt.initial(p);y0(p.N+1:2*p.N)=25;c=[30 .4 0];
eg=p.eps-p.rho_bd*p.X0/p.rho_l;
qv=y0(2*p.N+1);qo=y0(4*p.N+1);
rd=(p.p-qv/eg*p.Rv*(p.T0+273.15))/(p.Rda*(p.T0+273.15));
z0=[(eg*rd*p.cda+qv*p.cv)*p.T0+p.Lv0*qv; ...
 p.rho_bd*(p.cd+p.cl*p.X0)*25;qv;p.X0;qo];
times=linspace(0,1800,121)';
opts=odeset('RelTol',1e-11,'AbsTol',[1e-5 1e-5 1e-13 1e-12 1e-13], ...
 'MaxStep',2,'InitialStep',1e-6);
[~,ref]=ode113(@(t,z) independent_rhs(t,z,p),times,z0,opts);
refFields=decode(ref,p);
opts2=odeset(opts,'RelTol',2e-12,'MaxStep',1);
[~,ref2]=ode113(@(t,z) independent_rhs(t,z,p),times,z0,opts2);
refFine=decode(ref2,p);
scales=[1 1 .01 1 .1];
report.referenceRefinement=max(abs(refFine-refFields),[],1);
report.referenceScaledRefinement=max(report.referenceRefinement./scales);
rtols=[1e-5 1e-7 1e-9];report.errors=zeros(3,6);
for k=1:numel(rtols)
 opts=odeset('RelTol',rtols(k),'AbsTol',rtols(k)*1e-3, ...
  'MaxStep',15,'InitialStep',1e-6,'Jacobian',@(t,y)plt.jacobian(t,y,c,p));
 [~,ys]=ode15s(@(t,y)plt.rhs(t,y,c,p),times,y0,opts);
 fields=ys(:,1+p.N*(0:4));
 report.errors(k,:)=[rtols(k),max(abs(fields-refFine),[],1)];
end
report.times=times;report.referenceFields=refFine;report.productionFields=fields;
report.fieldOrder={'Tg_C','Ts_C','qv_kg_m3','X_kg_kg','qo_kg_m3'};
report.referenceStates=ref2;report.runtime=version;
assert(all((max(refFine,[],1)-min(refFine,[],1))>1e-8),'All five fields must evolve.');
report.maxScaledError=max(report.errors(end,2:6)./scales);
assert(report.referenceScaledRefinement<1e-7,'Reference not sufficiently converged.');
assert(report.maxScaledError<1e-4,'Coupled-reference discrepancy exceeds test criterion.');
save(fullfile(root,'results','coupled_reference.mat'),'report','-v7');
writematrix(report.errors,fullfile(root,'results','coupled_errors.csv'));
end
function [h,S]=exchange(s,p)
h=p.user.hvol*ones(size(s.Tg));
S=p.user.kav*(s.rv-plt.psat(s.Ts)./(p.Rv*(s.Ts+273.15)));
end
function dz=independent_rhs(~,z,p)
v=decode(z',p);Tg=v(1);Ts=v(2);qv=v(3);X=v(4);qo=v(5);
eg=p.eps-p.rho_bd*X/p.rho_l;
rd=p.p/(p.Rda*(Tg+273.15))-qv/eg*p.Rv/p.Rda;Y=qo/(eg*rd);
sat=611.21*exp((18.678-Ts/234.5)*Ts/(257.14+Ts));
S=p.user.kav*(qv/eg-sat/(p.Rv*(Ts+273.15)));
width=p.sigp;if Ts<p.Topt,width=p.sigm;end
R=p.Rbio*exp(-((Ts-p.Topt)/width)^2)*exp(-((X-p.Xopt)/p.sigX)^2)*Y/(p.Ko+Y);
Q=p.user.hvol*(Tg-Ts);H=S*(p.Lv0+p.cv*Ts);
dz=[-Q-H;Q+H+p.Ho*R;-S;S/p.rho_bd;-R];
end
function v=decode(z,p)
qv=z(:,3);X=z(:,4);qo=z(:,5);eg=p.eps-p.rho_bd*X/p.rho_l;
B=p.cv-p.Rv/p.Rda*p.cda;D=B*qv;A=eg*p.p*p.cda/p.Rda;
e=z(:,1)-p.Lv0*qv;b=A+273.15*D-e;
Tg=2*273.15*e./(b+sqrt(b.^2+4*D.*e*273.15));
Ts=z(:,2)./(p.rho_bd*(p.cd+p.cl*X));v=[Tg Ts qv X qo];
end
