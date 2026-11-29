% Acquire the four water/acetone MAXCRAZED peaks for X, XY, and XZ.
% Inputs: npts is the [x y z] voxel count, max_step the largest LG4
% substep (s), delay a row of gaps between the strong lobes (s), recovery
% the matching row of intervals from the returning lobe to acquisition (s).
% Outputs: complex fid, spectrum, axes and peak frequencies (Hz), and
% the four peak magnitudes referenced to the strongest X peak at each gap.
%
% talos@spindynamics.org

function result=ddf_maxcrazed_scan(npts,max_step,delay,recovery)

% Require three grid counts before suppressing unencoded directions
if ~isa(npts,'double')||~isreal(npts)||~isequal(size(npts),[1 3])||...
   any(~isfinite(npts))||any(npts<1)||any(mod(npts,1))
    error('npts must contain three positive integer voxel counts.');

end

% Pair each inter-lobe delay with its specified recovery interval
if ~isrow(delay)||isempty(delay)||~isequal(size(delay),size(recovery))
    error('delay and recovery must be matching, non-empty timing rows.');
end

% Water and acetone are separately diffusing proton resonances
gamma=spin('1H');
proton_freq=360e6;
sys.magnet=2*pi*proton_freq/gamma;
sys.isotopes={'1H','1H'};
offset_hz=[1500 630];
carrier=mean(offset_hz);
inter.zeeman.scalar=num2cell(1e6*(offset_hz-carrier)/proton_freq);
inter.chem.parts={1,2};
inter.chem.concs=[1 1];

% Equal initial solvent volumes give the proton number densities
density=[997 785];
molar_mass=[18.01528 58.080]*1e-3;
number_density=0.5*6.02214076e23*density.*[2 6]./molar_mass;
temperature=298.15;
constants=spin_constants();
inter.magnetisation=number_density*(constants.hbar*gamma)^2*sys.magnet/...
                    (4*constants.kbol*temperature);

% Complete independent spin-half spaces
bas.formalism='sphten-liouv';
bas.approximation={'none','none'};

% Spinach housekeeping
spin_system=create(sys,inter);
spin_system=basis(spin_system,bas);

parameters.diff=[2 2]*1e-9;

% Use a bulk cell with one X pitch and two pitches along each strong axis
pitch=1e-3;
parameters.dims=pitch*[1 0.2 0.2];
parameters.needs={'ddf'};
parameters.frames=[1 2];

% Set the initial longitudinal states and magnetisation-weighted receiver
parameters.spins={'1H'};
parameters.offset=0;
parameters.rho_ref=state(spin_system,'Lz','1H');
parameters.rho0_st={parameters.rho_ref};
parameters.rlx_ph={};
parameters.rlx_op={};
receiver=0;
for q=1:2

    % Each solvent contributes its equilibrium moment to the signal
    probe=coil_state(spin_system,'Lz',q);
    receiver=receiver+(spin_system.inter.magnetisation(q)/real(probe'*parameters.rho_ref))*...
                       coil_state(spin_system,'L+',q);

end
parameters.coil_st={receiver};

% Choose bin-centred sampling and the gradient moment for one X pitch
split=abs(diff(offset_hz));
nt1=8;
nt2=16;
parameters.npoints=[nt1 nt2];
parameters.sweep=[nt1*split nt2*split/2];
parameters.grad_dur=1.5e-3;
parameters.pulse_dur=10e-6;
parameters.max_step=max_step;
strength=2*pi/(gamma*parameters.grad_dur*pitch);
parameters.enc_grad=strength*[1 0 0];
strong=[0 0 0;0 10 0;0 0 10];

% Acquire X, XY, and XZ with reflecting diffusion and a periodic dipolar field
parameters.deriv={'faces','reflecting'};
result.fid=zeros(nt1,nt2,3,numel(delay));
for n=1:3

    % Collapse spatially uniform directions onto their constant Fourier mode
    grid_size=npts;
    grid_size([false strong(n,2:3)==0])=1;
    parameters.npts=grid_size;
    parameters.mask=true(grid_size);
    parameters.rho0_ph={ones(grid_size)};
    parameters.coil_ph={ones(grid_size)/prod(grid_size)};
    parameters.field='periodic';
    parameters.demag_factor=1/3;
    parameters.balance_grad=strength*strong(n,:);

    % Scan the delay while retaining the same material and basis
    for k=1:numel(delay)

        parameters.delay=delay(k);
        parameters.recovery=recovery(k);
        result.fid(:,:,n,k)=imaging(spin_system,@maxcrazed,parameters);

    end

end

% Use opposite indirect and direct Fourier signs for the selected DQ branch
result.f1=2*carrier+(-nt1/2:nt1/2-1)*parameters.sweep(1)/nt1;
result.f2=carrier+(-nt2/2:nt2/2-1)*parameters.sweep(2)/nt2;
result.spectrum=abs(fftshift(fftshift(fft(ifft(result.fid,[],1),[],2),1),2))/nt2;

% Read Table I frequencies and intensities in a common peak order
f1_peaks=[2*offset_hz(1);sum(offset_hz);sum(offset_hz);2*offset_hz(2)];
f2_peaks=offset_hz([1 1 2 2]).';
[~,row]=min(abs(result.f1-f1_peaks),[],2);
[~,col]=min(abs(result.f2-f2_peaks),[],2);
bins=sub2ind([nt1 nt2],row,col);
result.predicted=zeros(4,3,numel(delay));
for k=1:numel(delay)

    % Normalise the three encodings to the strongest X peak at this gap
    indices=bins+nt1*nt2*((0:2)+3*(k-1));
    peaks=result.spectrum(indices);
    result.predicted(:,:,k)=peaks/max(peaks(:,1));

end
result.f1_peaks=f1_peaks;
result.f2_peaks=f2_peaks;

end


