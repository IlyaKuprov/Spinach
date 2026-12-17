% Builds chronological within-period prefixes of coherent MAS evolution.
% Each Fourier node is held for one tick. Drift and RF rotate together
% when start_tick changes. The tick exponential uses the Hermitian part
% of the generator after checking the drift against the Liouvillian
% tolerance. Syntax:
%
%     prefix=period_propagators(spin_system,parameters,H,R,K,prefix_ticks)
%
% Parameters:
%
%    spin_system           - Spinach data structure in zeeman-hilb formalism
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
%    prefix_ticks          - strictly increasing row of integer tick counts,
%                            starting at zero and ending at the period length
%
% Outputs:
%
%    prefix                - cell row of products at the requested ticks,
%                            from identity to the full period
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=period_propagators.m>

function prefix=period_propagators(spin_system,parameters,H,R,K,prefix_ticks)

% Check consistency
grumble(spin_system,parameters,H,R,K,prefix_ticks);

% Number of ticks in one rotor period
count=numel(H);

% Rotate the chronological tick indices
chron_ticks=mod((0:count-1)+parameters.start_tick-1,count);

% Map chronological ticks to Fourier nodes for the signed rotor rate
order=mod(-sign(parameters.rate)*chron_ticks,count)+1;

% Duration of one rotor tick
dt=1/(abs(parameters.rate)*count);

% Initialise the prefix product at the identity
prefix=cell(size(prefix_ticks));
period_prop=eye(size(H{1}));
k=1;

% Compute prefixes and the one-period propagator
for n=1:count

    % Save the product before this tick if its boundary was requested
    if prefix_ticks(k)==n-1
        prefix{k}=period_prop;
        k=k+1;
    end

    % Select the drift Hamiltonian for the current tick
    L=H{order(n)};

    % Add the same tick's control: RF is already indexed in chronological order
    if ~isempty(parameters.tick_rf)
        L=L+parameters.tick_rf{chron_ticks(n)+1};
    end

    % Form a unitary tick propagator for the period product
    period_prop=expm(-0.5i*full(L+L')*dt)*period_prop;

end

% Store the complete period
prefix{end}=period_prop;

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K,prefix_ticks)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('spin_system.bas.formalism must be zeeman-hilb.');
end
if (~isnumeric(R))||(~isnumeric(K))||any(R(:)~=0)||any(K(:)~=0)
    error('R and K must be numeric and zero.');
end
if (~iscell(H))||(~isvector(H))||isempty(H)
    error(['H must be a non-empty cell vector of Hamiltonians '...
           'spanning one rotor period.']);
end
shape=size(H{1});
if (numel(shape)~=2)||(shape(1)~=shape(2))||...
   any(~cellfun(@(drift_ham) isnumeric(drift_ham)&&...
                             isequal(size(drift_ham),shape)&&...
                             (norm(drift_ham-drift_ham','fro')<=...
                              spin_system.tols.liouv_zero*numel(drift_ham)),H))
    error(['H must contain equally sized square numeric matrices, Hermitian '...
           'to within spin_system.tols.liouv_zero per element.']);
end
if (~iscell(parameters.tick_rf))||...
   (~isempty(parameters.tick_rf)&&...
    ((~isvector(parameters.tick_rf))||(numel(parameters.tick_rf)~=numel(H))||...
     any(~cellfun(@(rf_ham) isnumeric(rf_ham)&&isequal(size(rf_ham),shape)&&...
                            ishermitian(rf_ham),parameters.tick_rf))))
    error(['parameters.tick_rf must be an empty cell array or a cell '...
           'vector with one matching Hermitian numeric matrix per tick.']);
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
if (~isnumeric(prefix_ticks))||(~isreal(prefix_ticks))||...
   (~isrow(prefix_ticks))||isempty(prefix_ticks)||(prefix_ticks(1)~=0)||...
   (prefix_ticks(end)~=numel(H))||any(diff(prefix_ticks)<=0)||...
   any(prefix_ticks~=fix(prefix_ticks))
    error(['prefix_ticks must be a strictly increasing row of integer tick '...
           'counts from zero to the end of the period.']);
end
end

