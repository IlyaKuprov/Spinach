% Builds chronological within-period prefixes of coherent MAS evolution.
% Each Fourier node is held for one tick. Drift and RF rotate together
% when start_tick changes. The tick exponential uses the Hermitian part
% of the generator after checking the drift against the Liouvillian
% tolerance. Syntax:
%
%         [prefix,dt]=period_propagators(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.rate       - non-zero signed rotor rate in Hz
%
%    parameters.tick_rf    - empty cell or a cell vector of Hermitian RF
%                            matrices in chronological order, in rad/s
%
%    parameters.start_tick - one-based index of the first chronological tick
%
%    H                     - cell vector of square Hamiltonians in rad/s
%                            in Fourier grid order from singlerot
%
%    R,K                   - zero relaxation and kinetics matrices
%
% Outputs:
%
%    prefix                - cell row, from identity to the full period
%
%    dt                    - tick length in seconds
%
% talos@spindynamics.org

function [prefix,dt]=period_propagators(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Number of ticks in one rotor period
count=numel(H);

% Rotate the chronological tick indices
ticks=mod((0:count-1)+parameters.start_tick-1,count);

% Map chronological ticks to Fourier nodes for the signed rotor rate
order=mod(-sign(parameters.rate)*ticks,count)+1;

% Duration of one rotor tick
dt=1/(abs(parameters.rate)*count);

% Initialise the prefix product at the identity
prefix=cell(1,count+1);
prefix{1}=eye(size(H{1}));

% Compute prefixes and the one-period propagator
for n=1:count

    % Select the drift Hamiltonian for the current tick
    L=H{order(n)};

    % Add the same tick's control: RF is already indexed in chronological order
    if ~isempty(parameters.tick_rf)
        L=L+parameters.tick_rf{ticks(n)+1};
    end

    % Form a unitary tick propagator for the period product
    prefix{n+1}=expm(-0.5i*full(L+L')*dt)*prefix{n};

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
end


