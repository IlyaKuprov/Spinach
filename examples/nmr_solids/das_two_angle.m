% Sequential double-angle spinning of an axial spin-1/2 CSA tensor
% in the high-field secular approximation. The axis jumps about the
% laboratory Y axis, carrying the crystallite rigidly with the rotor.
% The jump is instantaneous; neither the density nor the receiver is
% rotated with the rotor. Coherence phase is measured from the carrier.
%
% Calculation time: about 30 seconds with one local process worker.
%
% talos@spindynamics.org

function das_two_angle()

% Carbon-13 carrier frequency, shift, and axial anisotropy in Hz
carrier_hz=100e6;
shift_hz=300;
csa_hz=1200*diag([-0.5 -0.5 1.0]);

% Magnetic field and isotope
sys.magnet=2*pi*carrier_hz/spin('13C');
sys.isotopes={'13C'};

% Chemical shift tensor in ppm
inter.zeeman.matrix={(-1e6/carrier_hz)*(shift_hz*eye(3)+csa_hz)};

% Basis set
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

% Local process pool
sys.parallel={'processes',1};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

% Secular Hamiltonian
[H,Q]=hamiltonian(assume(spin_system,'nmr'));

% Unit-normalised transverse coherence
rho=state(spin_system,'L+','13C','exact');
rho=rho/norm(rho);

% Rotor and acquisition settings
rate=6000;
tilts=deg2rad([40 75]);
t_jump=0.43/rate;
t_after=(0:80)/(32*rate);

% Powder averaging grid
grid=load('leb_3ang_rank_17.mat','alphas','betas','gammas','weights');

% Rotor-to-laboratory rotations before and after the jump
tilt_rot={euler2dcm(0,tilts(1),0),euler2dcm(0,tilts(2),0)};

% Five equispaced phases resolve all harmonics of the rank-two CSA
rotor_phases=2*pi*(0:4)/5;

% Prepare the ten tilt and rotor-phase products for the native Hamiltonians
rotor_poses=cell(numel(tilts),numel(rotor_phases));
for s=1:numel(rotor_phases)
    phase_rot=euler2dcm(-rotor_phases(s),0,0);
    for k=1:numel(tilts)
        rotor_poses{k,s}=tilt_rot{k}*phase_rot;
    end
end

% Prepare the quadrature midpoints, with the first interval ending at the jump
edges=[0 t_jump+t_after];
n_slices=64;
dt=diff(edges)/n_slices;
mid_times=edges(1:end-1)+((1:n_slices).'-0.5)*dt;

% Integrate the five rotor harmonics from zero and from the jump
omega=2*pi*rate*[-2 -1 1 2].';
ac_integrals=(exp(1i*omega*edges(2:end))-1)./(1i*omega);
integral_full=[ac_integrals(1:2,:);edges(2:end);ac_integrals(3:4,:)];
integral_after=integral_full-integral_full(:,1);

% Preallocate the Cartesian components of the lab Z axis
lab_z=zeros(3,numel(mid_times));

% Express the lab Z axis in the rotor frame at each midpoint
for k=1:numel(mid_times)
    pose=tilt_rot{1+(k>n_slices)}*euler2dcm(-2*pi*rate*mid_times(k),0,0);
    lab_z(:,k)=pose(3,:).';
end

% Preallocate the two analytic traces and the midpoint reference
traces=complex(zeros(2,numel(t_after)));
midpoint=complex(zeros(1,numel(t_after)));

% Keep each crystallite and rotor phase continuous across the jump
for n=1:numel(grid.weights)

    % Orient the crystallite once in the common rotor frame
    crystal=euler2dcm(grid.alphas(n),grid.betas(n),grid.gammas(n));

    % Allocate the native secular coherence frequency samples by tilt and phase
    freq=zeros(numel(tilts),numel(rotor_phases));

    % Apply the five rotor poses at each tilt without rotating the spin state
    for k=1:numel(tilts)
        for s=1:numel(rotor_phases)
            pose=rotor_poses{k,s}*crystal;
            freq(k,s)=real(rho'*(H+orientation(Q,dcm2euler(pose)))*rho);
        end
    end

    % Fourier coefficients of the rotor modulation
    coeff=fftshift(fft(freq,[],2),2)/numel(rotor_phases);

    % Integrate the commuting secular Hamiltonian across both intervals
    phase_before=real(coeff(1,:)*integral_full(:,1));
    phase_same=real(coeff(1,:)*integral_after);
    phase_jump=real(coeff(2,:)*integral_after);

    % Equal-axis roundoff: two products per harmonic plus the split and join
    phase_full=real(coeff(1,:)*integral_full);
    phase_tol=(2*numel(rotor_phases)+2)*eps*norm(coeff(1,:),1)*edges(2:end);

    % Check phase additivity for equal axes
    assert(all(abs(phase_before+phase_same-phase_full)<=phase_tol));

    % Accumulate the powder-averaged coherences for both axis settings
    weight=grid.weights(n);
    traces=traces+weight*exp(-1i*(phase_before+[phase_same;phase_jump]));

    % Independent Cartesian secular shift at the quadrature midpoints
    rotor_csa=crystal*(2*pi*csa_hz)*crystal';
    ref_freq=2*pi*shift_hz+sum(lab_z.*(rotor_csa*lab_z),1);

    % Integrate the shift by midpoint quadrature
    ref_phase=cumsum(sum(reshape(ref_freq,n_slices,[]),1).*dt);

    % Accumulate the powder-averaged reference coherence
    midpoint=midpoint+weight*exp(-1i*ref_phase);

end

% Zero post-jump integrals give identical powder summands at the jump
assert(traces(1,1)==traces(2,1));

% The rank-two shift curvature is bounded by its amplitude times (2 omega)^2
shift_curvature=(4*pi*rate)^2*2*pi*norm(csa_hz);

% The midpoint phase error is bounded by curvature times dt^3/24 per slice
midpoint_tol=shift_curvature*norm(grid.weights,1)*n_slices*cumsum(dt.^3)/24;

% Compare the jumped trace with the direct midpoint reference
midpoint_error=abs(traces(2,:)-midpoint);
assert(all(midpoint_error<=midpoint_tol));

% Require the two axis settings to have disjoint midpoint error bands
assert(any(abs(traces(1,:)-traces(2,:))>2*midpoint_tol));

% Report the maximum discrepancy from the midpoint reference
disp(['DAS jumped trace versus direct midpoint: '...
      num2str(max(midpoint_error),'%.6g')]);

% Plot the real part of the same normalised coherence in both runs
kfigure();
plot(1e3*t_after,real(traces).');
kxlabel('Time after axis jump, ms');
kylabel('Real coherence'); kgrid;
klegend({'Equal axes','Axis jump'});

end


