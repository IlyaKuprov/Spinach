% Overtone signal acquisition experiment in the frequency domain. Syntax:
%
%           spectrum=overtone_a(spin_system,parameters,H,R,K)
%
% Parameters:
%
%    parameters.spins           overtone-active nucleus, specified as a
%                               single-element cell array
%
%    parameters.sweep           vector with two elements giving
%                               the spectrum frequency extents
%                               in Hz around the overtone frequency
%
%    parameters.npoints         number of points in the spectrum
%
%    parameters.rho0            initial state
%
%    parameters.coil            detection state
%
%    H     - Hamiltonian matrix, received from context function
%
%    R     - relaxation superoperator, received from context function
%
%    K     - kinetics superoperator, received from context function
%
% Outputs:
%
%    spectrum  - spectrum detected on the specified coil within
%                the requested frequency interval
%
% Note: linear acquisition (default) detects the prepared state
%       and requires non-thermalised relaxation for the inversion.
%       With parameters.mode='saturated', supply thermalised R and
%       parameters.irr_powers in Hz. The steady-state spectrum is
%       independent of the prepared state.
%
% ilya.kuprov@weizmann.ac.il
%
% <https://spindynamics.org/wiki/index.php?title=overtone_a.m>

function spectrum=overtone_a(spin_system,parameters,H,R,K)

% Check consistency
grumble(parameters,H,R,K);

% Get the overtone frequency
ovt_frq=-2*spin(parameters.spins{1})*spin_system.inter.magnet/(2*pi);

% Convert sweep to absolute frequencies
parameters.sweep=double(ovt_frq)-double(parameters.sweep);

% Call slowpass
spectrum=slowpass(spin_system,parameters,H,R,K);

end

% Consistency enforcement
function grumble(parameters,H,R,K)
if (~isnumeric(H))||(~isnumeric(R))||(~isnumeric(K))||...
   (~ismatrix(H))||(~ismatrix(R))||(~ismatrix(K))
    error('H, R and K arguments must be matrices.');
end
if ~isfield(parameters,'spins')
    error('overtone-active nucleus must be specified in parameters.spins variable.');
elseif (~iscell(parameters.spins))||(numel(parameters.spins)~=1)
    error('parameters.spins should be a single-element cell array.');
end
if ~isfield(parameters,'npoints')
    error('number of points should be specified in parameters.npoints variable.');
end
if (~isnumeric(parameters.npoints))||(numel(parameters.npoints)~=1)||...
   (~isreal(parameters.npoints))||(parameters.npoints<1)||(mod(parameters.npoints,1)~=0)
    error('parameters.npoints should be a positive integer.');
end
if ~isfield(parameters,'rho0')
    error('initial state must be specified in parameters.rho0 variable.');
end
if ~isfield(parameters,'coil')
    error('detection state must be specified in parameters.coil variable.');
end
if ~isfield(parameters,'sweep')
    error('spectral range must be specified in parameters.sweep variable.');
end
if (~isnumeric(parameters.sweep))||(~isreal(parameters.sweep))||(numel(parameters.sweep)~=2)
    error('parameters.sweep vector must have two real elements');
end
end

% You would never earn a lot of money if you
% think that money is earned. 
%
% A Russian saying

