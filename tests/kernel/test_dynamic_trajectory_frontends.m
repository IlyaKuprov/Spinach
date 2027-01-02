% Test: kernel/dynamic_trajectory_frontends | Dynamic trajectory analysis front ends
% Tests trajectory-analysis dynamic front-end kernels. Syntax:
%
%                    result=test_dynamic_trajectory_frontends()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% The test exercises trajan() plotting branches and trajsimil() scoring
% branches on a compact two-spin spherical-tensor trajectory.
%
% ilya.kuprov@weizmann.ac.il

function result=test_dynamic_trajectory_frontends()

% Announce the test target
fprintf('TESTING: Dynamic trajectory analysis front ends\n');

% State the dynamic trajectory target of the test
result=new_test_result('kernel/dynamic_trajectory_frontends',...
                       'Dynamic trajectory analysis front ends',...
                       'trajectory plotting and similarity helpers must expose deterministic branch outputs.');

% Force invisible figures during plotting checks
cleaner=test_graphics(); %#ok<NASGU>

% Build the trajectory used by plotting and similarity checks
[spin_system,traj]=test_trajectory();

% Check all trajan() property branches
result=local_test_trajan(result,spin_system,traj);

% Check all trajsimil() scoring families
result=local_test_trajsimil(result,spin_system,traj);

% Unequal Hilbert dimensions must not bias density scores
sys.magnet=1;
sys.isotopes={'1H','2H'};
inter.chem.parts={1,2};
inter.chem.concs=[0.6 0.8];
bas.approximation={'none','none'};
for formalism={'sphten-liouv','zeeman-liouv'}

    % Specify the physical densities independently of the unit-state constructor
    bas.formalism=formalism{1};
    s=test_spin_system(sys,inter,bas);
    if strcmp(bas.formalism,'sphten-liouv')
        u=sparse(s.bas.offsets(1:end-1)+1,1,inter.chem.concs,s.bas.offsets(end),1);
    else
        u=hilb2liouv({0.6*eye(2)/2,0.8*eye(3)/3},'statevec');
    end

    % The density metric gives squared norm 0.6^2+0.8^2=1
    result=test_close(result,['complex RSP ' bas.formalism],...
                      trajsimil(s,[u 1i*u],[u u],'RSP'),[1 -1i],1e-14,0,...
                      'the scalar product conjugates the first physical density');
    result=test_close(result,['opposite RDN ' bas.formalism],...
                      trajsimil(s,u,-u,'RDN'),0,1e-14,0,...
                      'opposite unit directions have zero similarity');

end

end

% Test correlation order analysis on the trajectory
function result=local_test_trajan(result,spin_system,traj)

% Check correlation-order analysis with an explicit time axis
fig=figure('Visible','off');
time_axis=[0.0 1.0 2.0];
trajan(spin_system,traj,'correlation_order',time_axis);
line_obj=findobj(gca,'Type','line');
[result,count_ok]=test_true(result,'trajan correlation-order lines',numel(line_obj)==2,...
                            'trajan() correlation-order mode must plot one-spin and two-spin orders');

% Inspect the plotted time axis only when the line count guard held
if count_ok
    result=test_close(result,'trajan explicit time axis',sort(line_obj(1).XData),time_axis,1e-14,1e-14,...
                      'trajan() must use the supplied time axis for plotted trajectory points');
end

% Correlation-order norms must scale linearly with the supplied trajectory
for n=1:numel(line_obj)
    amplitude=line_obj(n).YData;
    result=test_close(result,'trajan correlation-order amplitudes',amplitude,amplitude(1)*[1 2 0.5],1e-14,1e-14,...
                      'each nonzero order must follow the amplitudes of the three trajectory columns');
end

% Close this plot
close(fig);

% Check coherence-order analysis
fig=figure('Visible','off');
trajan(spin_system,traj,'coherence_order');
line_obj=findobj(gca,'Type','line');
result=test_true(result,'trajan coherence-order lines',numel(line_obj)==5,...
                 'trajan() coherence-order mode must plot orders from -2 to +2 for two spins');
close(fig);

% Check total population touching each spin
fig=figure('Visible','off');
trajan(spin_system,traj,'total_each_spin');
line_obj=findobj(gca,'Type','line');
result=test_true(result,'trajan total-each-spin lines',numel(line_obj)==2,...
                 'trajan() total_each_spin mode must plot one trace per spin');
close(fig);

% Check local population on each spin
fig=figure('Visible','off');
trajan(spin_system,traj,'local_each_spin');
line_obj=findobj(gca,'Type','line');
result=test_true(result,'trajan local-each-spin lines',numel(line_obj)==2,...
                 'trajan() local_each_spin mode must plot one local trace per spin');
close(fig);

% Check Zeeman level-population branch
fig=figure('Visible','off');
trajan(spin_system,traj,'level_populations');
line_obj=findobj(gca,'Type','line');
result=test_true(result,'trajan level-population lines',numel(line_obj)==4,...
                 'trajan() level_populations mode must plot one trace per Zeeman energy level');
close(fig);

end

% Check trajectory similarity against known cases
function result=local_test_trajsimil(result,spin_system,traj)

% Use identical trajectories for exact similarity references
traj_ref=traj;
score_obs=trajsimil(spin_system,traj,traj_ref,'RSP');
score_ref=sum(conj(traj).*traj_ref,1);
result=test_close(result,'trajsimil running scalar product',score_obs,score_ref,1e-14,1e-14,...
                  'trajsimil() RSP mode must return pointwise trajectory scalar products');

% Check running difference norm for identical trajectories
score_obs=trajsimil(spin_system,traj,traj_ref,'RDN');
result=test_close(result,'trajsimil running difference norm',score_obs,ones(1,size(traj,2)),1e-14,1e-14,...
                  'trajsimil() RDN mode must return unit similarity for identical trajectories');

% Check sign-grouped and broad-state-grouped difference norms
score_obs=trajsimil(spin_system,traj,traj_ref,'SG-RDN');
result=test_close(result,'trajsimil sign-grouped norm',score_obs,ones(1,size(traj,2)),1e-14,1e-14,...
                  'trajsimil() SG-RDN mode must preserve identity under sign grouping');
score_obs=trajsimil(spin_system,traj,traj_ref,'BSG-RDN');
result=test_close(result,'trajsimil broad-grouped norm',score_obs,ones(1,size(traj,2)),1e-14,1e-14,...
                  'trajsimil() BSG-RDN mode must preserve identity under broad state grouping');

end

% Construct a two-spin trajectory
function [spin_system,traj]=test_trajectory()

% Build a two-spin spherical-tensor Liouville-space system
sys.magnet=14.1;
sys.isotopes={'1H','13C'};
inter.zeeman.scalar={1.0,2.0};
inter.coupling.scalar=cell(2);
inter.coupling.scalar{1,2}=10.0;
inter.coupling.scalar{2,2}=0.0;
bas.formalism='sphten-liouv';
bas.approximation={'none'};
spin_system=test_spin_system(sys,inter,bas);

% Assemble a deterministic mixed-order trajectory from physical states
rho_a=unit_state(spin_system)+...
      0.2*state(spin_system,'Lz','1H')+...
      0.1*state(spin_system,'Lz','13C')+...
      state(spin_system,'Lx','1H')+...
      0.5*state(spin_system,'Ly','13C')+...
      0.25*state(spin_system,{'L+','L-'},{1,2});
traj=[rho_a 2*rho_a 0.5*rho_a];

end

