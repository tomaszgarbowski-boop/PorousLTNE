function report = run_review_revision(hardware)
%RUN_REVIEW_REVISION Generate all evidence needed for the SoftwareX revision.
% Run from the package root in licensed MATLAB. No extra toolboxes required.
% hardware=struct('os','Windows 11 ...','cpu','...','ramGB',32);
if nargin<1,hardware=struct('os','TO FILL','cpu','TO FILL','ramGB',NaN);end
assert(license('test','MATLAB'),'This verification campaign requires MATLAB.');
root=fileparts(mfilename('fullpath'));startup_porousltne;
if ~exist(fullfile(root,'results'),'dir'),mkdir(fullfile(root,'results'));end
diary(fullfile(root,'results','MATLAB_execution_log.txt'));cleanup=onCleanup(@()diary('off'));
report=struct('status','incomplete','version','0.2.1-rc1', ...
 'matlabVersion',version,'matlabRelease',version('-release'), ...
 'computer',computer,'hardware',hardware,'started',datestr(now,30));
try
 % Static MATLAB diagnostics are saved for review, not silently suppressed.
 paths=[dir(fullfile(root,'src','+plt','*.m'));dir(fullfile(root,'tests','*.m')); ...
  dir(fullfile(root,'examples','*.m'));dir(fullfile(root,'*.m'))];
 report.codeAnalysis=cell(numel(paths),1);
 for i=1:numel(paths)
  fn=fullfile(paths(i).folder,paths(i).name);
  report.codeAnalysis{i}=struct('file',paths(i).name,'messages',checkcode(fn,'-id'));
 end
 report.regression=test_porousltne(true);
 report.benchmarks=run_benchmarks();
 report.coupled=run_coupled_reference();
 report.lte=run_lte_limit();
 runs=run_demonstrations(80);names=fieldnames(runs);
 rows=cell(numel(names),13);report.diagnostics=struct();
 for i=1:numel(names)
  name=names{i};out=runs.(name);d=review_diagnostics(out);report.diagnostics.(name)=d;
  rows(i,:)={name,out.metrics.activationHours,mean(out.y(end,81:160)), ...
   d.maxGasMatrixGap_C,d.energyResidual_J,d.energyResidual_percent, ...
   d.waterResidual_kg,d.waterResidual_percent,d.maxCarrierAccumulationRatio, ...
   d.maxChi,d.cumulativeChi,d.minimumStorages(2),out.metrics.minDryOxygen};
  save(fullfile(root,'results',name,'review_diagnostics.mat'),'d','-v7');
 end
 T=cell2table(rows,'VariableNames',{'caseName','activation_h','finalMeanTs_C', ...
  'maxPhaseGap_C','energyResidual_J','energyResidual_percent','waterResidual_kg', ...
  'waterResidual_percent','maxCarrierAccumulationRatio','maxChi','cumulativeChi', ...
  'minimumX','minimumY'});
 writetable(T,fullfile(root,'results','production_summary.csv'));
 % Default sparse Jacobian versus MATLAB's internal differentiation.
 for name={'heating','phase_cycle','oxygen_limited'}
  key=name{1};[p,s,o]=demo_case(key,80);o.maxStep=30;
  a=plt.simulate(p,s,o);o.useJacobian=false;b=plt.simulate(p,s,o);
  times=linspace(0,o.tEnd,241)';
  A=interp1(a.t,a.y(:,1:5*p.N),times,'pchip');
  B=interp1(b.t,b.y(:,1:5*p.N),times,'pchip');
  err=zeros(1,5);for j=1:5,ii=(j-1)*p.N+(1:p.N);err(j)=max(abs(A(:,ii)-B(:,ii)),[],'all');end
  report.jacobianComparison.(key)=err;
  assert(max(err./[1 1 .01 1 .1])<5e-3,'Jacobian/no-Jacobian comparison failed.');
 end
 report.mesh=run_mesh_cost_study(3,false);
 report.phaseCycle=phase_summary(runs.phase_cycle);
 report.status='calculations_completed';
 make_review_figures(report,runs);
 report.status='completed';report.finished=datestr(now,30);
 save(fullfile(root,'results','MATLAB_review_report.mat'),'report','runs','-v7');
 fid=fopen(fullfile(root,'results','MATLAB_review_report.json'),'w');
 assert(fid>=0);fwrite(fid,jsonencode(report),'char');fclose(fid);
 fprintf('\nCAMPAIGN COMPLETED. Inspect results, figures, warnings and hardware fields.\n');
catch ME
 report.status='incomplete';
 report.failure=struct('identifier',ME.identifier,'message',ME.message);
 save(fullfile(root,'results','MATLAB_review_report_INCOMPLETE.mat'),'report','-v7');
 rethrow(ME);
end
end
function q=phase_summary(out)
n=out.parameters.N;vol=out.parameters.A*out.parameters.L/n;
W=sum(out.y(:,2*n+1:3*n)+out.parameters.rho_bd*out.y(:,3*n+1:4*n),2)*vol;
W4=interp1(out.t,W,4*3600,'pchip');q=struct('dryStageWaterChange_kg',W4-W(1), ...
 'humidStageWaterChange_kg',W(end)-W4);
end
