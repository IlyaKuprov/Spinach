% Windowed LG4 homonuclear decoupling under MAS. To be called from
% singlerot() in Zeeman Hilbert space. The rotor Hamiltonian is
% interpolated at slice midpoints. The first sample is one full dwell
% after time zero: two full-turn pulses followed by a free window.
% The phase and offset train follows Grenoble's SIMPSON wlg4.in,
% related to Halse et al., https://doi.org/10.1002/ijch.201300101.
%
% Syntax:
%
%                fid=wlg4(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.spins    - one-element cell array naming the RF channel
%
%    parameters.rf       - positive transverse RF amplitude, Hz
%
%    parameters.window   - positive duration of the RF-free window, s
%
%    parameters.max_step - maximum midpoint integration step, s
%
%    parameters.npoints  - positive integer number of samples
%
%    parameters.rho0     - initial Hilbert-space density matrix
%
%    parameters.coil     - detection matrix of the same size as rho0
%
%    parameters.rate     - signed rotor frequency from singlerot(), Hz
%
%    parameters.max_rank - highest rotor harmonic retained by singlerot()
%
%    H - cell array of rotor-phase Hamiltonians from singlerot(), rad/s
%
%    R - relaxation generator from singlerot(), must be zero
%
%    K - kinetics generator from singlerot(), must be zero
%
% Outputs:
%
%    fid - complex row of parameters.npoints receiver overlaps,
%          normalised by the Hilbert-space dimension; no rephasing
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=wlg4.m>

function fid=wlg4(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Vectorise the Hamiltonians in the native Hilbert rotor stack
ham_size=size(H{1});
samples=cellfun(@(ham) full(ham(:)),H,'UniformOutput',false);

% Fourier coefficients and harmonic orders for rotor interpolation
coeffs=fftshift(fft([samples{:}],[],2),2)/numel(H);
harmonics=(-parameters.max_rank:parameters.max_rank).';

% Cartesian RF operators on the active channel
lx=operator(spin_system,'Lx',parameters.spins{1});
ly=operator(spin_system,'Ly',parameters.spins{1});
lz=operator(spin_system,'Lz',parameters.spins{1});

% Transverse phases and frequency offsets relative to the RF amplitude
rf_phases=deg2rad([55 235 125 305]);
rf_offsets=[1 -1 1 -1]/sqrt(2);

% Form the four tilted RF generators
drives=cell(1,5);
for n=1:4
    drives{n}=2*pi*parameters.rf*(cos(rf_phases(n))*lx+...
                                  sin(rf_phases(n))*ly+...
                                  rf_offsets(n)*lz);
end

% Switch off the RF for the acquisition window
drives{5}=0;

% One full turn about the effective RF field
pulse_time=1/(sqrt(1.5)*parameters.rf);

% Split each pulse and the window into equal midpoint steps
event_times=[pulse_time pulse_time parameters.window];
slices=ceil(event_times/parameters.max_step);
slice_times=event_times./slices;

% Sample at the end of the free window
dwell=sum(event_times);

% Initial state and FID storage
rho=parameters.rho0;
fid=complex(zeros(1,parameters.npoints));

% Detect at the end of each free window without rephasing the receiver
for n=1:numel(fid)

    % Alternate the two LG pairs, each followed by a free window
    events=[2*mod(n-1,2)+(1:2) 5];
    elapsed=(n-1)*dwell;

    % Evolve each event with the rotor Hamiltonian at the slice midpoints
    for s=1:numel(events)

        % RF generator and step duration for the current event
        drive=drives{events(s)};
        dt=slice_times(s);

        % Interpolate in the native sense of rotor rotation and propagate
        for k=1:slices(s)
            rotor_phase=-2*pi*parameters.rate*(elapsed+(k-0.5)*dt);
            drift=reshape(coeffs*exp(1i*rotor_phase*harmonics),ham_size);
            rho=step(spin_system,drift+drive,rho,dt);
        end

        % Advance to the end of the event
        elapsed=elapsed+event_times(s);

    end

    % Read the complex Hilbert-space observable
    fid(n)=hdot(parameters.coil,rho)/ham_size(1);

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('wlg4 requires the zeeman-hilb formalism.');
end
if (nnz(R)~=0)||(nnz(K)~=0)
    error('wlg4 requires zero relaxation and kinetics generators.');
end
if ~isscalar(parameters.spins)
    error('parameters.spins must contain one isotope string.');
end
if (~isnumeric(parameters.rf))||(~isreal(parameters.rf))||...
   (~isscalar(parameters.rf))||(~isfinite(parameters.rf))||...
   (parameters.rf<=0)
    error('parameters.rf must be a positive finite real scalar.');
end
if (~isnumeric(parameters.window))||(~isreal(parameters.window))||...
   (~isscalar(parameters.window))||(~isfinite(parameters.window))||...
   (parameters.window<=0)
    error('parameters.window must be a positive finite real scalar.');
end
if (~isnumeric(parameters.max_step))||(~isreal(parameters.max_step))||...
   (~isscalar(parameters.max_step))||(~isfinite(parameters.max_step))||...
   (parameters.max_step<=0)
    error('parameters.max_step must be a positive finite real scalar.');
end
if (~isscalar(parameters.rate))||(~isfinite(parameters.rate))
    error('parameters.rate must be a finite real scalar.');
end
if (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
   (~isscalar(parameters.npoints))||(parameters.npoints<1)||...
   (mod(parameters.npoints,1)~=0)
    error('parameters.npoints must be a positive integer.');
end
if (~isnumeric(parameters.rho0))||...
   (~isequal(size(parameters.rho0),size(H{1})))
    error('parameters.rho0 must have the dimensions of a rotor Hamiltonian.');
end
if (~isnumeric(parameters.coil))||...
   (~isequal(size(parameters.coil),size(H{1})))||(~allfinite(parameters.coil))
    error('parameters.coil must be finite and match the Hamiltonian size.');
end
end

