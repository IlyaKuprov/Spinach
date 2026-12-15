% Third-spin-assisted recoupling in the zeeman-hilb singlerot context.
% Calculates terminal PAIN-CP, PAR, or PSPAR transfer at independent
% heavy-spin and proton RF amplitudes. Syntax:
%
%                signal=tsar(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.rate      - positive MAS frequency, Hz
%
%    parameters.heavy_rf  - row of heavy-spin RF amplitudes in
%                           units of the MAS frequency
%
%    parameters.proton_rf - row of proton RF amplitudes in the
%                           same units
%
%    parameters.heavy_x   - heavy-spin RF operator in Hilbert space
%
%    parameters.proton_x  - proton RF operator in Hilbert space
%
%    parameters.rho0      - initial Hilbert-space density matrix
%
%    parameters.coil      - Hilbert-space detection matrix
%
%    parameters.ticks     - positive integer number of propagation ticks
%                           per rotor period
%
%    parameters.rf_ticks  - row of signed integer block lengths in
%                           ticks; a negative value reverses both
%                           RF fields. All blocks but the last must
%                           contain whole rotor periods.
%
%    H - cell array of rotor-phase Hamiltonians from singlerot, rad/s
%
%    R,K - unused; propagation is coherent
%
% Outputs:
%
%    signal - complex, Hilbert-dimension-normalised terminal signal
%             with proton RF in rows and heavy-spin RF in columns
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=tsar.m>

function signal=tsar(spin_system,parameters,H,~,~)

% Check consistency
grumble(spin_system,parameters,H);

% Fourier weights at the negative-going midpoint rotor phases
ticks=double(parameters.ticks);
mid_phases=-2*pi*((1:ticks)-0.5)/ticks;
rotor_rank=(numel(H)-1)/2;
phase_weights=exp(1i*(-rotor_rank:rotor_rank).'*mid_phases);

% Fourier coefficients of the context's uniformly sampled Hamiltonian stack
dim=size(H{1},1);
h_stack=reshape(full([H{:}]),dim^2,[]);
h_coeffs=fftshift(fft(h_stack,[],2),2)/numel(H);

% Interpolate the Hamiltonian at the slice midpoints
midpoints=reshape(h_coeffs*phase_weights,dim,dim,ticks);

% Dwell time per rotor tick
dwell=1/(ticks*parameters.rate);

% Split each RF block into periods and a final prefix
periods=floor(abs(parameters.rf_ticks)/ticks);
tails=mod(abs(parameters.rf_ticks),ticks);

% RF signs for the blocks; phase switches occur only at period boundaries
rf_sign=sign(parameters.rf_ticks);

% Allocate the complex terminal signal map
signal=complex(zeros(numel(parameters.proton_rf),numel(parameters.heavy_rf)));

% Compute one terminal signal per RF pair
for n=1:numel(parameters.proton_rf)

    % Scan the heavy-spin RF amplitude at fixed proton RF
    for k=1:numel(parameters.heavy_rf)

        % Form the two-channel RF Hamiltonian in radians per second
        rf=2*pi*parameters.rate*(parameters.heavy_rf(k)*parameters.heavy_x+...
                                 parameters.proton_rf(n)*parameters.proton_x);

        % Start the sequence with the identity propagator
        U=eye(dim);

        % Accumulate the RF blocks in time order
        for b=1:numel(rf_sign)

            % Initialise the rotor period and prefix propagators
            period_prop=eye(dim);
            tail_prop=eye(dim);

            % Accumulate one rotor period and retain only the needed prefix
            for s=1:ticks

                % Apply the pulse at this midpoint with the current RF phase
                period_prop=propagator(spin_system,...
                                       midpoints(:,:,s)+rf_sign(b)*rf,...
                                       dwell)*period_prop;

                % Save the propagator at the end of the required prefix
                if s==tails(b)
                    tail_prop=period_prop;
                end

            end

            % Apply full periods before the fractional period
            U=tail_prop*period_prop^periods(b)*U;

        end

        % Detect the dimension-normalised terminal observable
        signal(n,k)=trace(parameters.coil'*U*parameters.rho0*U')/dim;

    end

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('spin_system.bas.formalism must be zeeman-hilb.');
end
if (~isfloat(parameters.rate))||(~isscalar(parameters.rate))||...
   (~isreal(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate<=0)
    error('parameters.rate must be a positive finite real frequency.');
end
if (~isnumeric(parameters.ticks))||(~isscalar(parameters.ticks))||...
   (~isreal(parameters.ticks))||(~isfinite(parameters.ticks))||...
   (parameters.ticks<1)||(mod(parameters.ticks,1)~=0)
    error('parameters.ticks must be a positive integer.');
end
rf_fields={'heavy_rf','proton_rf','rf_ticks'};
for k=1:numel(rf_fields)
    rf_vals=parameters.(rf_fields{k});
    if (~isfloat(rf_vals))||(~isreal(rf_vals))||(~isrow(rf_vals))||...
       isempty(rf_vals)||(~allfinite(rf_vals))
        error('parameters.%s must be a non-empty finite real row.',...
              rf_fields{k});
    end
end
if any(mod(parameters.rf_ticks,1)~=0)
    error('parameters.rf_ticks must contain signed integer block lengths.');
end
if any(mod(parameters.rf_ticks(1:end-1),double(parameters.ticks))~=0)
    error(['non-final blocks in parameters.rf_ticks must be multiples '...
           'of parameters.ticks.']);
end
mat_fields={'heavy_x','proton_x','rho0','coil'};
for k=1:numel(mat_fields)
    op_mat=parameters.(mat_fields{k});
    if (~isfloat(op_mat))||(~isequal(size(op_mat),size(H{1})))||...
       (~allfinite(op_mat))
        error('parameters.%s must be finite and match the Hamiltonian size.',...
              mat_fields{k});
    end
end
end

