function d = review_diagnostics(out)
%REVIEW_DIAGNOSTICS Balances, carrier accumulation and reaction histories.
p=out.parameters;n=p.N;nt=numel(out.t);dz=p.L/n;
d=struct();d.time_s=out.t;d.Y=zeros(nt,n);d.R=zeros(nt,n);
d.oxygenFluxIn=zeros(nt,1);d.oxygenFluxOut=zeros(nt,1);
d.uptake_kg_s=zeros(nt,1);d.carrierAccumulationRatio=zeros(nt,1);
d.chi=zeros(nt,1);d.netMatrixPower_W=zeros(nt,1);d.bioPower_W=zeros(nt,1);
d.meanMatrixTemperatureRate_C_s=zeros(nt,1);
d.carrierMass_kg=zeros(nt,1);d.dryFeed_kg_s=zeros(nt,1);
for k=1:nt
 y=out.y(k,:)';c=out.controls(k,:);s=plt.stateProperties(y,c,p);
 dy=plt.rhs(out.t(k),y,c,p);dqv=dy(2*n+1:3*n);dX=dy(3*n+1:4*n);
 deg=-p.rho_bd/p.rho_l*dX;T=s.Tg+273.15;
 dD=p.p./(p.Rda*T).*deg-s.eg*p.p./(p.Rda*T.^2).*dy(1:n)-p.Rv/p.Rda*dqv;
 d.carrierAccumulationRatio(k)=sum(abs(dD))*dz/max(s.gda,realmin);
 d.carrierMass_kg(k)=sum(s.eg.*s.rd)*dz*p.A;d.dryFeed_kg_s(k)=s.gda*p.A;
 Fo=s.gda*[p.Yin;s.Y]+plt.diffFlux(s.Y,p.Do*s.rd.*s.eg.^(1+p.nO),dz,p.Yin);
 d.Y(k,:)=s.Y';d.R(k,:)=s.R';
 d.oxygenFluxIn(k)=Fo(1)*p.A;d.oxygenFluxOut(k)=Fo(end)*p.A;
 d.uptake_kg_s(k)=sum(s.R)*dz*p.A;d.bioPower_W(k)=p.Ho*d.uptake_kg_s(k);
 d.chi(k)=sum(s.R)*dz/max(s.gda,realmin);
 d.meanMatrixTemperatureRate_C_s(k)=mean(dy(n+1:2*n));
 d.netMatrixPower_W(k)=sum(p.rho_bd*((p.cd+p.cl*s.X).*dy(n+1:2*n)+p.cl*s.Ts.*dX))*dz*p.A;
end
d.maxCarrierAccumulationRatio=max(d.carrierAccumulationRatio);
d.maxChi=max(d.chi);d.maxGasMatrixGap_C=out.metrics.maxPhaseGapC;
d.energyResidual_J=out.metrics.energyResidualMJ*1e6;
d.energyResidual_percent=out.metrics.energyResidualPercent;
d.waterResidual_kg=out.metrics.waterResidualKg;
d.waterResidual_percent=out.metrics.waterResidualPercent;
d.minimumStorages=[min(out.y(:,2*n+1:3*n),[],'all'), ...
 min(out.y(:,3*n+1:4*n),[],'all'),min(out.y(:,4*n+1:5*n),[],'all')];
% Oxygen balance uses explicit post-processing quadrature, not an ODE state.
O0=sum(out.initialState(4*n+1:5*n))*dz*p.A;
O1=sum(out.y(end,4*n+1:5*n))*dz*p.A;
q=d.oxygenFluxIn-d.oxygenFluxOut-d.uptake_kg_s;
d.oxygenResidualTrapz_kg=O1-O0-trapz(out.t,q);
d.cumulativeUptake_kg=trapz(out.t,d.uptake_kg_s);
d.cumulativeDryFeed_kg=trapz(out.t,d.dryFeed_kg_s);
d.cumulativeChi=d.cumulativeUptake_kg/max(d.cumulativeDryFeed_kg,realmin);
% Stoichiometric scale only: CH2O + O2 -> CO2 + H2O, not a corrected simulation.
d.omittedCO2_kg=(44/32)*d.cumulativeUptake_kg;
d.omittedMetabolicWater_kg=(18/32)*d.cumulativeUptake_kg;
d.netDryGasMassChange_kg=(12/32)*d.cumulativeUptake_kg;
initialWater=sum(out.initialState(2*n+1:3*n)+p.rho_bd*out.initialState(3*n+1:4*n))*dz*p.A;
d.metabolicWaterFractionOfInitialWater=d.omittedMetabolicWater_kg/max(initialWater,realmin);
d.carrierInventoryChange_kg=d.carrierMass_kg(end)-d.carrierMass_kg(1);
end
