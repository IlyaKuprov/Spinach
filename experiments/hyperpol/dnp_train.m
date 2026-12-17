% Repeated piecewise-constant microwave block for pulsed DNP. Syntax:
%
%           signal=dnp_train(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    spin_system            - spin system in a Liouville-space basis
%
%    parameters.rho0        - initial Liouville-space column vector
%
%    parameters.coil        - detection column vector
%
%    parameters.pulse_ops   - {Ex,Ey} control superoperators
%
%    parameters.amplitudes  - {x,y} Cartesian row vectors in rad/s
%                             with one amplitude per slice in each row
%
%    parameters.slice_durs  - row vector of positive durations (s)
%
%    parameters.nloops      - positive integer number of blocks
%
%    H, R, K                - Hamiltonian, relaxation, and kinetics
%                             superoperators supplied by the context
%
% Outputs:
%
%    signal                 - complex column with nloops+1 entries: coil
%                             overlap before irradiation and after each
%                             complete block
%
% Note: use a static Liouville-space context such as powder or crystal.
%       A single block propagator is reused; the drift and RF pattern
%       must be the same on every repeat. No normalisation is applied.
%
% Talos <talos@spindynamics.org>
%
% <https://spindynamics.org/wiki/index.php?title=dnp_train.m>

function signal=dnp_train(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Compose the drift Liouvillian
L=H+1i*R+1i*K;

% Propagate the identity through one block without storing slice states
P=shaped_pulse_xy(spin_system,L,parameters.pulse_ops,parameters.amplitudes,...
                  parameters.slice_durs,speye(size(L)),'expm-pwc');

% Initial state
rho=parameters.rho0;

% Allocate the signal and detect at the start
signal=zeros(parameters.nloops+1,1,'like',1i);
signal(1)=parameters.coil'*rho;

% Advance one period and detect after every repeat
for n=1:parameters.nloops
    rho=P*rho;
    signal(n+1)=parameters.coil'*rho;
end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~ismember(spin_system.bas.formalism,{'sphten-liouv','zeeman-liouv'})
    error('dnp_train requires a Liouville-space basis.');
end
dim=spin_system.bas.offsets(end);
if ~all(cellfun(@(M)isnumeric(M)&&isequal(size(M),[dim dim]),{H,R,K}))
    error('H, R, and K must be square matrices matching the spin basis.');
end
required_fields={'rho0','coil','pulse_ops','slice_durs','nloops','amplitudes'};
for n=1:numel(required_fields)
    if ~isfield(parameters,required_fields{n})
        error('parameters.%s must be specified.',required_fields{n});
    end
end
if ~isnumeric(parameters.rho0)||~isequal(size(parameters.rho0),[dim 1])||...
   ~isnumeric(parameters.coil)||~isequal(size(parameters.coil),[dim 1])
    error('parameters.rho0 and parameters.coil must be spin basis column vectors.');
end
if ~iscell(parameters.pulse_ops)||...
   ~isequal(size(parameters.pulse_ops),[1 2])||...
   ~all(cellfun(@(M)isnumeric(M)&&isequal(size(M),[dim dim]),...
                parameters.pulse_ops))
    error('parameters.pulse_ops must be {Ex,Ey} with operators matching the spin basis.');
end
if (~ismember(class(parameters.slice_durs),{'double','single'}))||...
   (~isrow(parameters.slice_durs))||(isempty(parameters.slice_durs))||...
   (~isreal(parameters.slice_durs))||(any(~isfinite(parameters.slice_durs)))||...
   (any(parameters.slice_durs<=0))
    error('parameters.slice_durs must be a non-empty row of finite positive reals (single/double).');
end
if (~isnumeric(parameters.nloops))||(~isscalar(parameters.nloops))||...
   (~isreal(parameters.nloops))||(~isfinite(parameters.nloops))||...
   (parameters.nloops~=round(parameters.nloops))||(parameters.nloops<=0)
    error('parameters.nloops must be a finite positive integer scalar.');
end
if ~iscell(parameters.amplitudes)||...
   ~isequal(size(parameters.amplitudes),[1 2])||...
   ~all(cellfun(@(a)isfloat(a)&&isreal(a)&&all(isfinite(a),'all')&&...
                    isequal(size(a),size(parameters.slice_durs)),...
                parameters.amplitudes))
    error(['parameters.amplitudes must contain two finite real rows '...
           'matching parameters.slice_durs.']);
end
end

