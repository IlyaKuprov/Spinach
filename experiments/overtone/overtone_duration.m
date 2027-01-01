% Nearest whole-cycle duration for a cosine overtone pulse. Syntax:
%
%   [duration,omega]=overtone_duration(spin_system,parameters,target)
%
% Parameters:
%
%   spin_system       - Spinach system returned by create
%
%   parameters.spins  - one-element cell array naming the
%                       overtone-active isotope
%
%   parameters.rf_frq - offset from the overtone frequency, Hz
%
%   target            - nominal pulse duration, seconds
%
% Outputs:
%
%   duration          - duration of the nearest whole number of
%                       carrier periods, seconds
%
%   omega             - absolute carrier angular frequency, rad/s
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=overtone_duration.m>

function [duration,omega]=overtone_duration(spin_system,parameters,target)

% Check consistency
grumble(parameters,target);

% Subtract the offset before using the even symmetry of the cosine
ovt_frq=-2*spin(parameters.spins{1})*spin_system.inter.magnet/(2*pi);
frequency=abs(ovt_frq-parameters.rf_frq);
omega=2*pi*frequency;
if ~isfinite(omega)||(omega==0)
    error('overtone:carrier','the carrier frequency must be finite and non-zero.');
end

% Select a stroboscopic endpoint without changing the carrier frequency
cycles=round(target*frequency);
if ~isfinite(cycles)||(cycles<1)
    error('overtone:cycles','the rounded pulse must contain at least one complete carrier cycle.');
end
duration=cycles/frequency;

end

% Consistency enforcement
function grumble(parameters,target)
if ~isfield(parameters,'spins')||~iscell(parameters.spins)||numel(parameters.spins)~=1
    error('parameters.spins must be a single-element cell array.');
end
if ~isfield(parameters,'rf_frq')||~isfloat(parameters.rf_frq)||~isreal(parameters.rf_frq)||...
   ~isscalar(parameters.rf_frq)||~isfinite(parameters.rf_frq)
    error('parameters.rf_frq must be a finite real frequency in Hz.');
end
if ~isfloat(target)||~isreal(target)||~isscalar(target)||~isfinite(target)||(target<=0)
    error('the target duration must be a positive finite real scalar in seconds.');
end
end

