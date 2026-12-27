% Coherent single-crystal PISEMA acquisition with finite frequency-switched
% Lee-Goldburg pulses. The sequence rotates the nitrogen magnetisation
% about minus X before the first cycle. To be called from crystal. Syntax:
%
%               fid=pisema_trace(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.spins      - row cell array of nitrogen and proton channels,
%                            in that order, e.g. {'15N','1H'}
%
%    parameters.rf         - nitrogen RF amplitude in Hz; the proton RF
%                            amplitude is sqrt(3/2) times this value
%
%    parameters.rho0       - density matrix before the nitrogen rotation,
%                            same size as H in zeeman-hilb
%
%    parameters.coil       - detection operator, same size as H
%
%    parameters.pulse_time - duration of each segment in seconds
%
%    parameters.npoints    - number of samples, including the initial one
%
%    H                     - static crystal Hamiltonian, rad/s
%
%    R, K                  - relaxation and kinetics must both be zero
%
% Outputs:
%
%    fid                   - complex row vector sampled between cycles;
%                            the dwell time is twice parameters.pulse_time
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=pisema_trace.m>

function fid=pisema_trace(spin_system,parameters,H,R,K)

% Check consistency
grumble(spin_system,parameters,H,R,K);

% Prepare with an instantaneous nitrogen rotation about minus X
theta=pi/2-atan(sqrt(2));
nitrogen_x=operator(spin_system,'Lx',parameters.spins{1});
rho=step(spin_system,-nitrogen_x,parameters.rho0,theta);

% Spin operators for the FSLG drive
nitrogen_y=operator(spin_system,'Ly',parameters.spins{1});
nitrogen_z=operator(spin_system,'Lz',parameters.spins{1});
proton_x=operator(spin_system,'Lx',parameters.spins{2});

% Set the two RF amplitudes and the signed nitrogen offset
drive=2*pi*parameters.rf*(nitrogen_y+sqrt(1.5)*proton_x-...
                          nitrogen_z/sqrt(2));

% Reverse both RF phases and the nitrogen offset on the second segment
P=propagator(spin_system,H-drive,parameters.pulse_time)*...
  propagator(spin_system,H+drive,parameters.pulse_time);

% Allocate the time trace
fid=complex(zeros(1,parameters.npoints));

% Sample the prepared state before the first cycle
fid(1)=hdot(parameters.coil,rho);

% Advance one cycle and sample the proton receiver
for n=2:numel(fid)
    rho=P*rho*P';
    fid(n)=hdot(parameters.coil,rho);
end

end

% Consistency enforcement
function grumble(spin_system,parameters,H,R,K)
if ~strcmp(spin_system.bas.formalism,'zeeman-hilb')
    error('this function is only available for zeeman-hilb formalism.');
end
if (~isnumeric(R))||(~isnumeric(K))||(nnz(R)~=0)||(nnz(K)~=0)
    error('relaxation (R) and kinetics (K) must be zero.');
end
if (~isfield(parameters,'spins'))||(~iscell(parameters.spins))||...
   (~isequal(size(parameters.spins),[1 2]))||...
   (~all(cellfun(@ischar,parameters.spins)))
    error('parameters.spins must be a row cell array of two isotope names.');
end
if isempty(regexp(parameters.spins{1},'^[0-9]+N$','once'))||...
   (~strcmp(parameters.spins{2},'1H'))
    error('parameters.spins must specify nitrogen first and 1H second.');
end
if any(~ismember(parameters.spins,spin_system.comp.isotopes))
    error('parameters.spins contains an isotope absent from the system.');
end
if (~isfield(parameters,'rf'))||(~isfloat(parameters.rf))||...
   (~isreal(parameters.rf))||(~isscalar(parameters.rf))||...
   (~isfinite(parameters.rf))||(parameters.rf<=0)
    error('parameters.rf must be a finite positive scalar.');
end
if (~isfield(parameters,'rho0'))||(~isfloat(parameters.rho0))||...
   (~isequal(size(parameters.rho0),size(H)))||(~allfinite(parameters.rho0))
    error('parameters.rho0 must be a finite matrix the same size as H.');
end
if (~isfield(parameters,'coil'))||(~isfloat(parameters.coil))||...
   (~isequal(size(parameters.coil),size(H)))||(~allfinite(parameters.coil))
    error('parameters.coil must be a finite matrix the same size as H.');
end
if (~isfield(parameters,'pulse_time'))||(~isfloat(parameters.pulse_time))||...
   (~isreal(parameters.pulse_time))||(~isscalar(parameters.pulse_time))||...
   (~isfinite(parameters.pulse_time))||(parameters.pulse_time<=0)
    error('parameters.pulse_time must be a finite positive scalar.');
end
if (~isfield(parameters,'npoints'))||(~isnumeric(parameters.npoints))||...
   (~isreal(parameters.npoints))||(~isscalar(parameters.npoints))||...
   (~isfinite(parameters.npoints))||(parameters.npoints<1)||...
   (mod(parameters.npoints,1)~=0)
    error('parameters.npoints must be a positive integer.');
end
end

