% Diffusion encoding tensor of a piecewise linear effective gradient.
% Splitting at RF pulses and supplying the coherence-pathway signs is
% the caller's responsibility. Syntax:
%
%       [b_tensor,q_end]=diff_btensor(isotope,durations,g_left,g_right)
%
% Parameters:
%
%     isotope   - character row vector accepted by spin(), e.g. '1H'
%     durations - N-by-1 column of positive interval lengths, seconds
%     g_left    - N-by-3 matrix of effective XYZ gradients at the left
%                 end of each interval, T/m
%     g_right   - N-by-3 matrix of effective XYZ gradients at the right
%                 end of each interval, T/m; jumps between intervals
%                 are allowed. All three arrays are real doubles.
%
% Outputs:
%
%     b_tensor  - 3-by-3 integral of q(t)*q(t)' in s/m^2; its trace
%                 is the scalar b-value. Divide by 1e6 for s/mm^2.
%     q_end     - final 3-by-1 dephasing vector in rad/m; a balanced
%                 echo has q_end=0. The initial dephasing is zero.
%
% The integral is exact for linear ramps, up to round-off. The tensor
% definition is given in https://doi.org/10.1016/j.neuroimage.2016.02.039
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=diff_btensor.m>

function [b_tensor,q_end]=diff_btensor(isotope,durations,g_left,g_right)

% Check consistency
grumble(isotope,durations,g_left,g_right);

% Start with zero dephasing and use the signed angular magnetogyric ratio
gamma=spin(isotope);
q_end=zeros(3,1);
b_tensor=zeros(3);

% Integrate the quadratic dephasing vector on each interval
for n=1:numel(durations)

    % Find the end-to-end increment and the quadratic Legendre coefficient
    q_step=gamma*durations(n)*(g_left(n,:)+g_right(n,:)).'/2;
    q_curve=gamma*durations(n)*(g_right(n,:)-g_left(n,:)).'/12;

    % The constant coefficient is the interval mean, not the chord midpoint
    q_mean=q_end+q_step/2-q_curve;

    % Integrate the outer product by orthogonality and carry the end value
    b_tensor=b_tensor+durations(n)*(q_mean*q_mean.'+q_step*q_step.'/12+q_curve*q_curve.'/5);
    q_end=q_end+q_step;

end

end

% Consistency enforcement
function grumble(isotope,durations,g_left,g_right)
if ~ischar(isotope)||~isrow(isotope)||isempty(isotope)
    error('isotope must be a non-empty character row vector.');
end
if ~isa(durations,'double')||~isreal(durations)||~iscolumn(durations)||...
   isempty(durations)||any(~isfinite(durations))||any(durations<=0)
    error('durations must be a non-empty column of positive finite real doubles.');
end
if ~isa(g_left,'double')||~isreal(g_left)||~isequal(size(g_left),[numel(durations) 3])||...
   any(~isfinite(g_left),'all')
    error('g_left must be a finite real double matrix with three columns and one row per interval.');
end
if ~isa(g_right,'double')||~isreal(g_right)||~isequal(size(g_right),[numel(durations) 3])||...
   any(~isfinite(g_right),'all')
    error('g_right must be a finite real double matrix with three columns and one row per interval.');
end
end

