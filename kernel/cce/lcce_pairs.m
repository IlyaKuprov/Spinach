% Closed-form secular Carr-Purcell echo from unpolarised proton pairs.
% Syntax:
%
%             echo=lcce_pairs(detuning,dipolar,times,nloops)
%
% Parameters:
%
%     detuning - column of hyperfine differences (rad/s)
%
%     dipolar  - matching column of secular dipolar couplings (rad/s)
%
%     times    - row of nonnegative total echo times (seconds)
%
%     nloops   - positive integer number of equally spaced ideal pi pulses
%
% Outputs:
%
%     echo     - pair-by-time matrix of normalised real echoes
%
% In the two-state flip-flop sector the conditional rotation axes are
% (-D,0,+/-delta)/hypot(D,delta). Composing alternating Hahn cells gives
% a loss proportional to the square of a Chebyshev polynomial U_(n-1).
% The two fully polarised states contribute unity.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=lcce_pairs.m>

function echo=lcce_pairs(detuning,dipolar,times,nloops)

% Check consistency
grumble(detuning,dipolar,times,nloops);

% Zero splittings produce no modulation
freq=hypot(detuning,dipolar);
active=(freq~=0);
echo=ones(numel(freq),numel(times));
x=dipolar(active)./freq(active);
z=detuning(active)./freq(active);

% Quaternion components of one Hahn cell in the flip-flop subspace
angle=freq(active).*(times/(8*nloops));
skew=2*(x.*z).*sin(angle).^2;
along=x.*sin(2*angle);

% Accumulate alternating cells by the second-kind Chebyshev recurrence
previous=zeros(size(along));
current=ones(size(along));
for k=2:nloops
    next=2*along.*current-previous;
    previous=current;
    current=next;
end
echo(active,:)=1-(skew.*current).^2;

end

% Consistency enforcement
function grumble(detuning,dipolar,times,nloops)
if ~isnumeric(detuning)||~isreal(detuning)||~iscolumn(detuning)||...
   any(~isfinite(detuning))||~isnumeric(dipolar)||~isreal(dipolar)||...
   ~isequal(size(dipolar),size(detuning))||any(~isfinite(dipolar))
    error('couplings must be matching finite real columns in rad/s.');
end
if ~isnumeric(times)||~isreal(times)||~isrow(times)||isempty(times)||...
   any(~isfinite(times))||any(times<0)
    error('times must be a nonempty row of finite nonnegative seconds.');
end
if ~isnumeric(nloops)||~isreal(nloops)||~isscalar(nloops)||~isfinite(nloops)||...
   nloops<1||nloops~=fix(nloops)
    error('nloops must be a positive integer.');
end
end

