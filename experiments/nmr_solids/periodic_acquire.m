% Samples coherent periodic MAS evolution at integer rotor ticks.
% Use as a zeeman-hilb singlerot callback. Hamiltonians and optional
% RF contributions are piecewise constant and are applied in
% chronological order starting at the supplied rotor phase. A start
% tick rotates both lists together; it does not rotate the state or
% the receiver. Syntax:
%
%           fid=periodic_acquire(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system           - Spinach data structure in zeeman-hilb formalism
%
%    parameters.rate       - non-zero signed rotor rate in Hz
%
%    parameters.tick_rf    - empty cell array or cell vector with one
%                            square Hermitian RF matrix per chronological
%                            tick, in rad/s
%
%    parameters.start_tick - one-based index of the first tick
%
%    parameters.dwell      - acquisition dwell in seconds, an integer
%                            multiple of the rotor tick within six unit
%                            roundoffs (five operations to form and
%                            recover a synchronous dwell)
%
%    parameters.npoints    - number of acquired samples, a positive integer
%
%    parameters.rho0       - initial Hilbert-space density matrix,
%                            the same size as each Hamiltonian in H
%
%    parameters.coil       - Hilbert-space detection matrix,
%                            the same size as parameters.rho0
%
%    H                     - cell vector of equally sized square
%                            Hamiltonians in rad/s, in Fourier grid
%                            order from singlerot
%
%    R,K                   - zero relaxation and kinetics matrices
%
% Outputs:
%
%    fid                   - complex row of parameters.npoints samples,
%                            starting at time zero
%
% Note: the generator at each Fourier node is held for one tick,
%       starting at that node, with decreasing phase for positive
%       rates. This is a left-endpoint rule; refine the rotor grid
%       for continuous MAS.
%
% Note: the tick exponential uses the Hermitian part of each generator
%       after checking the drift against the Liouvillian tolerance.
%
% talos@spindynamics.org

function fid=periodic_acquire(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Recover a synchronous dwell before building the period
count=numel(H);
ticks=parameters.dwell*abs(parameters.rate)*count;
dwell_ticks=round(ticks);

% Reject an asynchronous sampling grid
if ~isfinite(ticks)||dwell_ticks<1||abs(ticks-dwell_ticks)>(3*eps)*dwell_ticks
    error('Acquisition dwell must be a positive integer number of rotor ticks.');
end

% Rotate chronological tick indices, then map to Fourier nodes
ticks=mod((0:count-1)+parameters.start_tick-1,count);
order=mod(-sign(parameters.rate)*ticks,count)+1;

% Duration of one rotor tick in seconds
dt=1/(abs(parameters.rate)*count);

% Start the prefix products with the identity
prefix=cell(1,count+1);
prefix{1}=eye(size(H{1}));

% Compute prefixes and the one-period propagator
for n=1:count

    % Drift Hamiltonian at the Fourier node
    L=H{order(n)};

    % Add the matching control; RF is already indexed in chronological order
    if ~isempty(parameters.tick_rf)
        L=L+parameters.tick_rf{ticks(n)+1};
    end

    % Form a unitary tick propagator for the period product
    prefix{n+1}=expm(-0.5i*full(L+L')*dt)*prefix{n};

end

% Decompose the unitary period in an orthonormal basis
[V,T]=schur(prefix{end},'complex');
phase=angle(diag(T));

% Initial state in the Schur basis
rho=V'*parameters.rho0*V;

% Preallocate the complex FID
fid=complex(zeros(1,parameters.npoints));

% Sample the complex FID
for n=1:numel(fid)

    % Count the complete rotor periods before this sample
    ticks=(n-1)*dwell_ticks;
    periods=floor(ticks/count);

    % Combine the integer period power with the residual prefix
    U=prefix{mod(ticks,count)+1}*V;
    phase_factor=exp(1i*periods*phase);
    evolved=U*(rho.*(phase_factor*phase_factor'))*U';

    % Hilbert-Schmidt receiver projection
    fid(n)=dot(parameters.coil(:),evolved(:));

end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('Periodic acquisition requires zeeman-hilb formalism.');
end
if ~isnumeric(R)||~isnumeric(K)||any(R(:)~=0)||any(K(:)~=0)
    error('Periodic acquisition requires zero relaxation and kinetics.');
end
if ~iscell(H)||~isvector(H)||isempty(H)
    error('H must contain one rotor period of Hamiltonians.');
end
shape=size(H{1});
if numel(shape)~=2||shape(1)~=shape(2)||...
   any(~cellfun(@(x) isnumeric(x)&&isequal(size(x),shape)&&...
                     norm(x-x','fro')<=spin_system.tols.liouv_zero*numel(x),H))
    error('The rotor Hamiltonians must be equally sized Hermitian matrices.');
end
if ~iscell(parameters.tick_rf)||...
   (~isempty(parameters.tick_rf)&&...
    (~isvector(parameters.tick_rf)||numel(parameters.tick_rf)~=numel(H)||...
     any(~cellfun(@(x) isnumeric(x)&&isequal(size(x),shape)&&...
                       ishermitian(x),parameters.tick_rf))))
    error('Supply either no RF or exactly one period of Hermitian RF matrices.');
end
if ~isequal(size(parameters.rho0),size(parameters.coil),shape)
    error('Initial state and receiver must match the Hamiltonian dimensions.');
end
if (~isnumeric(parameters.rate))||(~isreal(parameters.rate))||...
   (~isscalar(parameters.rate))||(~isfinite(parameters.rate))||...
   (parameters.rate==0)
    error('parameters.rate must be a real, finite, non-zero scalar.');
end
if (~isnumeric(parameters.start_tick))||(~isreal(parameters.start_tick))||...
   (~isscalar(parameters.start_tick))||(parameters.start_tick<1)||...
   (parameters.start_tick>numel(H))||...
   (parameters.start_tick~=fix(parameters.start_tick))
    error('parameters.start_tick must be an integer between 1 and numel(H).');
end
if (~isnumeric(parameters.dwell))||(~isreal(parameters.dwell))||...
   (~isscalar(parameters.dwell))||(~isfinite(parameters.dwell))||...
   (parameters.dwell<=0)
    error('parameters.dwell must be a real, finite, positive scalar.');
end
if (~isnumeric(parameters.npoints))||(~isreal(parameters.npoints))||...
   (~isscalar(parameters.npoints))||(~isfinite(parameters.npoints))||...
   (parameters.npoints<1)||(parameters.npoints~=fix(parameters.npoints))
    error('parameters.npoints must be a positive integer.');
end
end


