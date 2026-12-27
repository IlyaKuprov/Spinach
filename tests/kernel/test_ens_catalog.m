% Test: kernel/ens_catalog | Correlated control ensembles
% Checks linked drift indices and member ordering. Syntax:
%
%                 result=test_ens_catalog()
%
% Outputs:
%
%    result - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_ens_catalog()

% Initialise the test result
result=new_test_result('kernel/ens_catalog','Correlated control ensembles',...
                       'Linked settings do not expand the ensemble.');

% Link both targets and power levels to the drift
control.ndrifts=512;
control.gate_targets=repmat({eye(2)},1,512);
control.pwr_levels=1:512;
control.offsets={};
control.phase_cycle=0;
control.distortion={@(x)x};
control.ens_corrs={'rho_drift','power_drift'};
control.budget=Inf;

% Check the diagonal and the original grid dimensions
[catalog,ens_sizes]=ens_catalog(control);
d=(1:512)';
result=test_close(result,'linked rows',catalog,[d d d ones(512,3)],0,0,...
                  'Each drift has one target and one power.');
result=test_close(result,'grid sizes',ens_sizes,[512 512 512 1 1 1],0,0,...
                  'Linked dimensions retain their original sizes.');

% Give each drift and power combination its own target
control.ndrifts=2;
control.gate_targets=repmat({eye(2)},1,6);
control.pwr_levels=1:3;
control.ens_corrs={'rho_ens'};
catalog=ens_catalog(control);
expected=[(1:6)' [1;2;1;2;1;2] [1;1;2;2;3;3] ones(6,3)];
result=test_close(result,'member order',catalog,expected,0,0,...
                  'Drift varies fastest within each power level.');

end

