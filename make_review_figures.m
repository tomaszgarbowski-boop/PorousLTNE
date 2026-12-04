function make_review_figures(report,runs)
%MAKE_REVIEW_FIGURES Regenerate manuscript plots entirely in MATLAB.
root=fileparts(fileparts(mfilename('fullpath')));folder=fullfile(root,'figures');
if ~exist(folder,'dir'),mkdir(folder);end
set(groot,'defaultAxesFontName','Arial','defaultAxesFontSize',10, ...
 'defaultTextFontName','Arial','defaultLineLineWidth',1.3);
b=report.benchmarks;f=figure('Visible','off');tiledlayout(2,2);
nexttile;loglog(b.diffusion(:,1),b.diffusion(:,2),'o-');xlabel('Cells');ylabel('RMS temperature error [K]');title('(a) Matrix conduction');grid on;
nexttile;loglog(b.advection(:,1),b.advection(:,2),'o-');xlabel('Cells');ylabel('L1 oxygen-ratio error');title('(b) First-order advection');grid on;
nexttile;loglog(b.reaction(:,1),b.reaction(:,2),'o-');xlabel('Relative tolerance');ylabel('Normalized storage error');title('(c) First-order reaction');grid on;
nexttile;plot(b.advectionProfile(:,1),b.advectionProfile(:,2:3));xlabel('z [m]');ylabel('Oxygen ratio [kg/kg]');legend('Exact','Computed');title('(d) Translated pulse');savefigs(f,folder,'fig2_benchmarks');
o=runs.heating;n=o.parameters.N;f=figure('Visible','off');tiledlayout(1,2);
nexttile;plot(o.t/3600,[mean(o.y(:,1:n),2),mean(o.y(:,n+1:2*n),2),min(o.y(:,n+1:2*n),[],2),max(o.y(:,n+1:2*n),[],2)]);xlabel('Time [h]');ylabel('Temperature [C]');legend('Mean gas','Mean matrix','Minimum matrix','Maximum matrix');title('(a) Heating');
nexttile;times=[.5 1 2 4 6]*3600;v=interp1(o.t,o.y(:,n+1:2*n),times,'pchip');z=((1:n)-.5)*o.parameters.L/n;plot(z,v');xlabel('z [m]');ylabel('Matrix temperature [C]');legend('0.5 h','1 h','2 h','4 h','6 h');title('(b) Axial profiles');savefigs(f,folder,'fig3_heating');
o=runs.phase_cycle;n=o.parameters.N;f=figure('Visible','off');tiledlayout(1,2);
nexttile;plot(o.t/3600,[o.controls(:,1),mean(o.y(:,1:n),2),mean(o.y(:,n+1:2*n),2)]);xline(4,'--');xlabel('Time [h]');ylabel('Temperature [C]');legend('Inlet','Mean gas','Mean matrix');title('(a) Phase cycle');
nexttile;vol=o.parameters.A*o.parameters.L/n;liq=sum(o.y(:,3*n+1:4*n),2)*o.parameters.rho_bd*vol;wat=liq+sum(o.y(:,2*n+1:3*n),2)*vol;plot(o.t/3600,[wat-wat(1),liq-liq(1)]);xline(4,'--');xlabel('Time [h]');ylabel('Inventory change [kg]');legend('Total water','Liquid water');title('(b) Water inventory');savefigs(f,folder,'fig4_phase_cycle');
f=figure('Visible','off');tiledlayout(2,2);a=runs.oxygen_limited;b=runs.oxygen_supplied;
da=report.diagnostics.oxygen_limited;db=report.diagnostics.oxygen_supplied;n=a.parameters.N;
nexttile;plot(a.t/3600,mean(a.y(:,n+1:2*n),2),b.t/3600,mean(b.y(:,n+1:2*n),2));xlabel('Time [h]');ylabel('Mean matrix temperature [C]');legend('0.1 mm/s','0.5 mm/s');title('(a) Self-heating');
nexttile;plot(a.t/3600,da.Y(:,end)/a.parameters.Yin,b.t/3600,db.Y(:,end)/b.parameters.Yin);xlabel('Time [h]');ylabel('Outlet/inlet oxygen ratio');title('(b) Oxygen recovery');
nexttile;plot(a.t/3600,da.uptake_kg_s,b.t/3600,db.uptake_kg_s);xlabel('Time [h]');ylabel('Integrated uptake [kg/s]');title('(c) Oxygen uptake');
nexttile;times=[0 2 6 12]*3600;v=interp1(a.t,da.Y,times,'pchip');plot(((1:n)-.5)*a.parameters.L/n,v');xlabel('z [m]');ylabel('Oxygen ratio [kg/kg]');legend('0 h','2 h','6 h','12 h');title('(d) Low-flow spatial oxygen');savefigs(f,folder,'fig5_oxygen');
f=figure('Visible','off');tiledlayout(1,2);names={'heating','phase_cycle','oxygen_limited'};
nexttile;hold on;for k=1:3,r=report.mesh.(names{k}).rows;errorbar(r(:,1),r(:,5),r(:,5)-r(:,6),r(:,7)-r(:,5),'o-');end;xlabel('Cells');ylabel('Wall time [s]');legend(names,'Interpreter','none');title('(a) Measured MATLAB cost');
nexttile;hold on;for k=1:3,r=report.mesh.(names{k}).rows;loglog(r(:,1),r(:,2),'o-');end;set(gca,'XScale','log','YScale','log');xlabel('Cells');ylabel('Max matrix difference to N=160 [K]');title('(b) Mesh sensitivity');savefigs(f,folder,'fig6_mesh_cost');
f=figure('Visible','off');tiledlayout(1,2);c=report.coupled;
nexttile;plot(c.times/60,c.referenceFields(:,1:2),'-',c.times/60,c.productionFields(:,1:2),'--');xlabel('Time [min]');ylabel('Temperature [C]');legend('Reference gas','Reference matrix','Production gas','Production matrix');title('(a) Fully coupled closed test');
nexttile;semilogy(c.errors(:,1),max(c.errors(:,2:6)./[1 1 .01 1 .1],[],2),'o-');xlabel('Relative tolerance');ylabel('Max scaled five-field difference');title('(b) Conserved-state reference');savefigs(f,folder,'fig7_coupled');
f=figure('Visible','off');r=report.lte.rows;loglog(r(:,1),r(:,2:3),'o-');xlabel('Interphase heat-transfer multiplier');ylabel('Temperature difference [K]');legend('Gas-matrix gap','Matrix difference to LTE');title('Recovery of the common-temperature limit');grid on;savefigs(f,folder,'fig8_lte');
end
function savefigs(f,folder,name)
set(f,'Position',[100 100 1000 680],'Color','w');
% Export the layout/axes directly for compatibility with the intended older releases.
target=findall(f,'-isa','matlab.graphics.layout.TiledChartLayout');
if isempty(target),target=findall(f,'Type','axes');end
assert(numel(target)==1,'Expected one tiled layout or one axes for export.');
exportgraphics(target,fullfile(folder,[name '.png']),'Resolution',300);
exportgraphics(target,fullfile(folder,[name '.pdf']),'ContentType','vector');
savefig(f,fullfile(folder,[name '.fig']));close(f);
end
