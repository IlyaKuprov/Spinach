% Test: kernel/rotor_rf | Rotor RF map
% Tests the RF gain map, its Jacobian, and linked catalogue rows. Syntax:
%
%                    result=test_rotor_rf()
%
% Outputs:
%
%     result  - regression test result with explanatory messages
%
% Talos <talos@spindynamics.org>

function result=test_rotor_rf()

% Initialise the test result
result=new_test_result('kernel/rotor_rf','Rotor RF map',...
                       'RF gains act on local quadrature pairs.');

% Apply a complex RF gain to one X sample at a known column-major address
wave=zeros(4,3);
wave(3,2)=1;
gain=repmat([1-1i;2+3i],1,3);
[mapped_wave,J]=rotor_rf(wave,gain);

% Check the output quadratures against the complex gain of the active channel
expected=zeros(size(wave));
expected(3:4,2)=[2;3];
result=test_close(result,'map',mapped_wave,expected,0,0,...
                  'The complex multiplier acts on one pair.');

% Check the active Jacobian column and the sparse real representation
result=test_close(result,'Jacobian column',J(:,7),expected(:),0,0,...
                  'No time or channel mixing.');
result=test_true(result,'sparse real Jacobian',issparse(J)&&isreal(J),...
                 'The Jacobian is sparse and real.');

% A native single-precision gain must give a single-precision Jacobian
samples=ones(2,3,'single');
gain_row=complex(samples(1,:),samples(2,:));
[mapped,J]=rotor_rf(samples,gain_row);
result=test_true(result,'native Jacobian',isa(J,'single')&&issparse(J),...
                 'the sparse derivative preserves gain precision');
result=test_close(result,'single action',J*samples(:),mapped(:),0,0,...
                  'the derivative applies the same complex gain');

% Choose a perturbation that leaves one input quadrature frozen
wave=reshape(1:12,4,3)/10;
direction=cos(wave);
direction(1,2)=0;

% Get the Jacobians of the electronics filter and the subsequent field map
[filtered,F]=firf(wave,[0.8 0.4]);
[~,J]=rotor_rf(filtered,gain);

% A linear map has no truncation error: displace by the waveform norm
delta=norm(wave,'fro')/norm(direction,'fro');

% Sample both sides of the perturbation for a central difference
wave_plus=rotor_rf(firf(wave+delta*direction,[0.8 0.4]),gain);
wave_minus=rotor_rf(firf(wave-delta*direction,[0.8 0.4]),gain);

% Four dot-product roundings per path plus two each to perturb and difference
map_scale=abs(wave(:))/delta+abs(direction(:));
map_tol=(2*4+2+2)*eps*norm(abs(J)*(abs(F)*map_scale));

% Check the chain rule for the two distortion stages
result=test_close(result,'composed derivative',J*(F*direction(:)),...
                  (wave_plus(:)-wave_minus(:))/(2*delta),map_tol,0,...
                  'The map follows the electronics Jacobian.');

% Set up two drifts and two maps for the catalogue comparison
control.rho_init={1};
control.ndrifts=2;
control.pwr_levels=1;
control.offsets={};
control.phase_cycle=zeros(1,0);
control.distortion={@no_dist;@no_dist};
control.budget=Inf;

% Build the linked catalogue with unequal drift weights
control.ens_corrs={'dist_drift'};
control.drift_weights=[1;3];
[linked,~,weights]=ens_catalog(control);

% Build the Cartesian product with the same drift weights
control.ens_corrs={};
[independent,~,cart_weights]=ens_catalog(control);

% Form weighted averages with distinguishable responses for each drift-map pair
response=[1 3; 5 9];
linked_val=weights.'*response(sub2ind([2 2],linked(:,2),linked(:,6)));
cart_val=cart_weights.'*response(sub2ind([2 2],independent(:,2),independent(:,6)));

% The diagonal gives (1+3*9)/4; all pairs give (1+3+3*(5+9))/8
result=test_close(result,'linked average',linked_val,7,0,0,...
                  'Only matched pairs contribute.');
result=test_close(result,'Cartesian average',cart_val,5.75,0,0,...
                  'Independent maps mix different drift cases.');

% Specify the proton spin system
sys.isotopes={'1H'};
sys.magnet=1;

% Choose the full Hilbert-space basis
bas.formalism='zeeman-hilb';
bas.approximation={'none'};

% Build the spin system and its spin operators
spin_system=test_spin_system(sys,struct(),bas);
S=pauli(2);

% Set up transverse controls on the proton
control=struct();
control.isotopes={'1H'};
control.channels=[1;1];
control.operators={S.x,S.y};

% Set the initial Z magnetisation and its X target
control.rho_init={S.z};
control.rho_targ={S.x};

% Specify the two drift generators, pulse intervals, and power level
control.drifts={{S.z},{-2*S.z}};
control.pulse_dt=[0.1 0.17];
control.pwr_levels=1;

% Disable pulse penalties
control.penalties={'none'};
control.p_weights=0;

% Link the RF maps to the drifts and specify their weights
control.ens_corrs={'dist_drift'};
control.drift_weights=[1;3];

% Freeze the first input quadrature of the first pulse interval
control.freeze=logical([1 0;0 0]);

% Common electronics filter followed by a drift-specific RF map
control.distortion={@(w)firf(w,[0.8 0.4]),@(w)rotor_rf(w,[1+1i 0.5]);...
                    @(w)firf(w,[0.8 0.4]),@(w)rotor_rf(w,[0.2-1i 1.1])};

% Exercise the linked maps through the public objective with a frozen input
local_system=optimcon(spin_system,control);
wave=[2 -1;1 3];
[~,fid,grad]=grape_xy(wave,local_system);

% Initialise the weighted fidelity sum
expected=0;
total_weight=sum(control.drift_weights);

% Hand-average independent one-case objective evaluations
for n=1:numel(control.drift_weights)

    % Retain only one drift and its matching electronics and map
    member=rmfield(control,{'ens_corrs','drift_weights'});
    member.drifts=control.drifts(n);
    member.distortion=control.distortion(n,:);

    % Evaluate the one-case objective and accumulate its weighted contribution
    [~,val]=grape_xy(wave,optimcon(spin_system,member));
    expected=expected+control.drift_weights(n)*val(1)/total_weight;

end

% Budget both normalised sums at the spin overlap scale, even for all pairs
fid_scale=norm(control.rho_init{1},'fro')*norm(control.rho_targ{1},'fro');
n_pairs=numel(control.drifts)*size(control.distortion,1);
fid_tol=2*(n_pairs+2)*eps*fid_scale;

% Check the linked fidelity against the one-case average
result=test_close(result,'linked physical objective',fid(1),expected,fid_tol,0,...
                  'The public objective uses the matched subset of real trajectories.');

% Remove the drift-map link to include mismatched combinations
unlinked=rmfield(control,'ens_corrs');
[~,mixed]=grape_xy(wave,optimcon(spin_system,unlinked));

% Require disjoint roundoff intervals for the two fidelities
min_gap=2*fid_tol;

% Check that mixing the maps changes the objective
result=test_true(result,'unlinked physical objective',...
                 abs(fid(1)-mixed(1))>min_gap,...
                 'Deliberately mismatched drift-map combinations change the observable.');

% Evaluate the same weighted drifts without distortion and with unit RF gain
unlinked=rmfield(unlinked,'distortion');
[~,bare]=grape_xy(wave,optimcon(spin_system,unlinked));
unit_gain=ones(numel(control.isotopes),size(wave,2));
unlinked.distortion={@(waveform)rotor_rf(waveform,unit_gain)};
[~,unity]=grape_xy(wave,optimcon(spin_system,unlinked));

% Verify the unity-map limit against the bare transfer
result=test_close(result,'unity-map transfer',unity(1),bare(1),fid_tol,0,...
                  'Unit RF gain leaves the weighted transfer unchanged.');

% Unit direction for the waveform perturbation
direction=randn(RandStream('mt19937ar','Seed',2018),size(wave));
direction(control.freeze)=0;
direction=direction/norm(direction,'fro');

% Bound the spin-half rotation per unit displacement for every matched pair
angle_bound=0;
for n=1:numel(control.drifts)
    dir_rf=control.distortion{n,1}(control.pwr_levels*direction);
    dir_rf=control.distortion{n,2}(dir_rf);
    angle_bound=max(angle_bound,vecnorm(dir_rf)*control.pulse_dt.');
end

% Balance roundoff against the cubic rotation bound on the third derivative
third_bound=fid_scale*angle_bound^3;
delta=(3*fid_tol/third_bound)^(1/3);

% Sample both sides of a perturbation along the unfrozen waveform coordinates
[~,fid_plus]=grape_xy(wave+delta*direction,local_system);
[~,fid_minus]=grape_xy(wave-delta*direction,local_system);

% Add the divided fidelity roundoff and the central Taylor remainder
deriv_tol=fid_tol/delta+third_bound*delta^2/6;

% Check the full waveform pullback along the finite-difference direction
result=test_close(result,'linked objective derivative',...
                  sum(grad(:,:,1).*direction,'all'),...
                  (fid_plus(1)-fid_minus(1))/(2*delta),deriv_tol,0,...
                  'Finite differences include both distortion stages.');

% Check that the fidelity gradient is zero at the frozen sample
result=test_close(result,'frozen quadrature',grad(1,1,1),0,0,0,...
                  'Input freezing survives the pullback.');

end

