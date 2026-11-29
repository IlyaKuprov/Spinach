% Analytical HOMOGENIZED signal for dilute solute lines in the field
% of a bulk longitudinal solvent grating. The correlation gradient is
% along X; the static ramp is perpendicular to X at the magic angle to
% Z. The receive aperture is uniform along the ramp. Syntax:
%
%                      [fid,sq]=homogenized(parameters)
%
% Parameters:
%
%   t1, t2      - indirect times (column) and echo-centred direct times (row), s
%   solute      - row of equal-intensity solute offsets relative to solvent, Hz
%   solvent     - solvent offset from the rotating frame, Hz
%   ramp        - static frequency slope, Hz/m
%   aperture    - receiver width along the ramp, m
%   distance    - half the correlation grating pitch, m
%   tau_d       - solvent dipolar time, s
%   echo        - time available for build-up before detection, s
%   beta        - mixing pulse flip angle, radians
%   linewidth   - homogeneous Lorentzian full width at half maximum, Hz
%
% Outputs: complex two-dimensional FID (t1-by-t2) and conventional
% single-pulse reference (row), in single-pulse amplitude units.
% Ideal hard pulses; no solvent depletion, diffusion, or transverse
% feedback. See https://doi.org/10.1126/science.272.5258.92.
%
% talos@spindynamics.org

function [fid,sq]=homogenized(parameters)

% Check consistency
grumble(parameters);

% Average direct phase over the rectangular receive aperture
t1=parameters.t1;
t2=parameters.t2;
receive=exp(-pi*parameters.linewidth*t2).*sinc(parameters.aperture*parameters.ramp*t2);
direct=exp(2i*pi*(parameters.solvent+parameters.solute(:))*t2).*receive;
sq=mean(direct,1);

% Mix the two zero-quantum branches and refocus the solute
phase=exp(2i*pi*t1*parameters.solute);
beta=parameters.beta;
mixed=cos(beta/2)^2*conj(phase)-sin(beta/2)^2*phase;
fid=(mixed*direct)/numel(parameters.solute);

% Select the first harmonic of the wound longitudinal solvent field
wave_num=pi/parameters.distance;
winding=2*pi*parameters.ramp*t1;
field=wave_num^2./(3*(wave_num^2+winding.^2));
angle=sin(beta)*field*(parameters.echo+t2)/parameters.tau_d;
fid=fid.*exp(-pi*parameters.linewidth*t1).*besselj(1,angle);

end

% Consistency enforcement
function grumble(parameters)
if ~isnumeric(parameters.t1)||~isreal(parameters.t1)||~iscolumn(parameters.t1)||...
   isempty(parameters.t1)||any(~isfinite(parameters.t1))||any(parameters.t1<0)
    error('t1 must be a column of finite nonnegative times.');
end
if ~isnumeric(parameters.t2)||~isreal(parameters.t2)||~isrow(parameters.t2)||...
   isempty(parameters.t2)||any(~isfinite(parameters.t2))||any(parameters.t2<0)
    error('t2 must be a row of finite nonnegative times.');
end
if ~isnumeric(parameters.solute)||~isreal(parameters.solute)||~isrow(parameters.solute)||...
   isempty(parameters.solute)||any(~isfinite(parameters.solute))
    error('solute must be a row of finite real offsets in Hz.');
end
for value={parameters.solvent,parameters.ramp,parameters.beta,parameters.aperture,...
           parameters.distance,parameters.tau_d,parameters.echo,parameters.linewidth}
    if ~isnumeric(value{1})||~isreal(value{1})||~isscalar(value{1})||~isfinite(value{1})
        error('offset, ramp, angle, aperture, distance, dipolar time, echo, and linewidth must be real finite scalars.');
    end
end
if any([parameters.aperture parameters.distance parameters.tau_d]<=0)||...
   any([parameters.echo parameters.linewidth]<0)
    error('lengths and dipolar time must be positive; echo time and linewidth must be nonnegative.');
end
end


