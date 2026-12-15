% Analytical HOMOGENIZED signal for dilute solute lines in the field
% of a bulk longitudinal solvent grating. The correlation gradient is
% along X; the static ramp is perpendicular to X at the magic angle to
% Z. The receive aperture is uniform along the ramp. Syntax:
%
%    [fid,sq]=homogenized(t1,t2,solute,solvent,linewidth,ramp,aperture,...
%                         distance,tau_d,beta,echo)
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
%
% <https://spindynamics.org/wiki/index.php?title=homogenized.m>

function [fid,sq]=homogenized(t1,t2,solute,solvent,linewidth,ramp,aperture,...
                              distance,tau_d,beta,echo)

% Check consistency
grumble(t1,t2,solute,solvent,linewidth,ramp,aperture,distance,tau_d,beta,echo);

% Average direct phase over the rectangular receive aperture
receive=exp(-pi*linewidth*t2).*sinc(aperture*ramp*t2);
direct=exp(2i*pi*(solvent+solute(:))*t2).*receive;
sq=mean(direct,1);

% Mix the two zero-quantum branches and refocus the solute
phase=exp(2i*pi*t1*solute);
mixed=cos(beta/2)^2*conj(phase)-sin(beta/2)^2*phase;
fid=(mixed*direct)/numel(solute);

% Select the first harmonic of the wound longitudinal solvent field
wave_num=pi/distance;
winding=2*pi*ramp*t1;
field=wave_num^2./(3*(wave_num^2+winding.^2));
angle=sin(beta)*field*(echo+t2)/tau_d;
fid=fid.*exp(-pi*linewidth*t1).*besselj(1,angle);

end

% Consistency enforcement
function grumble(t1,t2,solute,solvent,linewidth,ramp,aperture,distance,tau_d,beta,echo)
if ~isnumeric(t1)||~isreal(t1)||~iscolumn(t1)||...
   isempty(t1)||any(~isfinite(t1))||any(t1<0)
    error('t1 must be a column of finite nonnegative times.');
end
if ~isnumeric(t2)||~isreal(t2)||~isrow(t2)||...
   isempty(t2)||any(~isfinite(t2))||any(t2<0)
    error('t2 must be a row of finite nonnegative times.');
end
if ~isnumeric(solute)||~isreal(solute)||~isrow(solute)||...
   isempty(solute)||any(~isfinite(solute))
    error('solute must be a row of finite real offsets in Hz.');
end
for value={solvent,ramp,beta,aperture,...
           distance,tau_d,echo,linewidth}
    if ~isnumeric(value{1})||~isreal(value{1})||~isscalar(value{1})||~isfinite(value{1})
        error('offset, ramp, angle, aperture, distance, dipolar time, echo, and linewidth must be real finite scalars.');
    end
end
if any([aperture distance tau_d]<=0)||...
   any([echo linewidth]<0)
    error('lengths and dipolar time must be positive; echo time and linewidth must be nonnegative.');
end
end

