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

% Local process pool
sys.parallel={'processes',1};

% Chemical shift tensor in ppm
inter.zeeman.matrix={(-1e6/carrier_hz)*(shift_hz*eye(3)+csa_hz)};

% Basis set
bas.formalism='zeeman-liouv';
bas.approximation={'none'};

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

% Prepare the quadrature midpoints, with the first interval ending at the jump
edges=[0 t_jump+t_after];
n_slices=64;
dt=diff(edges)/n_slices;
mid_times=edges(1:end-1)+((1:n_slices).'-0.5)*dt;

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
            pose=tilt_rot{k}*euler2dcm(-rotor_phases(s),0,0)*crystal;
            freq(k,s)=real(rho'*(H+orientation(Q,dcm2euler(pose)))*rho);
        end
    end

    % Fourier coefficients of the rotor modulation
    coeff=fftshift(fft(freq,[],2),2)/numel(rotor_phases);

    % Integrate the commuting secular Hamiltonian across both intervals
    first=delay_phase(coeff(1,:),rate,0,t_jump);
    same=delay_phase(coeff(1,:),rate,t_jump,t_jump+t_after);
    jump=delay_phase(coeff(2,:),rate,t_jump,t_jump+t_after);

    % Check phase additivity for equal axes
    continuous=delay_phase(coeff(1,:),rate,0,t_jump+t_after);
    assert(max(abs(first+same-continuous))<1e-11);

    % Accumulate the powder-averaged coherences for both axis settings
    weight=grid.weights(n);
    traces=traces+weight*exp(-1i*[first+same; first+jump]);

    % Independent Cartesian secular shift at the quadrature midpoints
    rotor_csa=crystal*(2*pi*csa_hz)*crystal';
    ref_freq=2*pi*shift_hz+sum(lab_z.*(rotor_csa*lab_z),1);

    % Integrate the shift by midpoint quadrature
    ref_phase=cumsum(sum(reshape(ref_freq,n_slices,[]),1).*dt);

    % Accumulate the powder-averaged reference coherence
    midpoint=midpoint+weight*exp(-1i*ref_phase);

end

% Verify that both powder-averaged signals agree at the axis jump
assert(abs(traces(1,1)-traces(2,1))<1e-12);

% Compare the two complex jumped traces and check the effect of the axis jump
error_max=max(abs(traces(2,:)-midpoint));
assert(error_max<1e-3&&norm(traces(1,:)-traces(2,:))>1e-3);

% Report the maximum discrepancy from the midpoint reference
fprintf('DAS jumped trace versus direct midpoint: %.6g\n',error_max);

% Plot the real part of the same normalised coherence in both runs
kfigure();
plot(1e3*t_after,real(traces).');
kxlabel('Time after axis jump, ms');
kylabel('Real coherence'); kgrid;
klegend({'Equal axes','Axis jump'});

end

% Integrate the five secular frequency harmonics between times in seconds
function phase=delay_phase(coeff,rate,start,stop)

% Integrate the oscillating harmonics
omega=2*pi*rate*[-2 -1 1 2].';
osc=(exp(1i*omega*stop)-exp(1i*omega*start))./(1i*omega);

% Add the DC term to obtain the accumulated phase
phase=real(coeff(3)*(stop-start)+coeff([1 2 4 5])*osc);

end


