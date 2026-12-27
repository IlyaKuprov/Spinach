% Propagator of a cosine-modulated overtone pulse. Syntax:
%
%           P=overtone_pulse(spin_system,L,V,omega,duration)
%
% Parameters:
%
%     spin_system - Spinach data structure
%
%     L           - constant square drift generator, rad/s
%
%     V           - matching RF generator multiplying cos(omega*t),
%                   rad/s
%
%     omega       - non-zero real scalar carrier frequency, rad/s
%
%     duration    - positive scalar pulse duration, seconds
%
% Outputs:
%
%     P           - square pulse propagator acting from the left
%
% Note: a period logarithm only specifies evolution at complete
%       periods. The remaining fraction starts at the original
%       carrier phase and uses the quadrature of average.m.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=overtone_pulse.m>

function P=overtone_pulse(spin_system,L,V,omega,duration)

% Check consistency
grumble(L,V,omega,duration);

% Count complete cycles using the even symmetry of the cosine
period=2*pi/abs(omega);
tail=rem(duration,period);

% Use the stroboscopic generator only for complete cycles
if duration>=period
    A=average(spin_system,V/2,L,V/2,abs(omega),'matrix_log');
    P=propagator(spin_system,A,duration-tail);
else
    P=speye(size(L));
end

% Match the sixteen intervals per carrier period in average.m
if tail>0

    % Sample the carrier at interval boundaries and midpoints
    nslices=ceil(16*tail/period);
    dt=tail/nslices;
    amps=cos(omega*linspace(0,tail,2*nslices+1));

    % Accumulate the fourth-order product integral in time order
    for n=1:nslices

        % Evaluate the generator at the three quadrature nodes
        HL=L+amps(2*n-1)*V;
        HM=L+amps(2*n)*V;
        HR=L+amps(2*n+1)*V;

        % Apply the interval propagator
        P=propagator(spin_system,isergen(HL,HM,HR,dt),dt)*P;

    end

end

end

% Consistency enforcement
function grumble(L,V,omega,duration)
if (~isnumeric(L))||(~ismatrix(L))||(size(L,1)~=size(L,2))
    error('L must be a square matrix.');
end
if (~isnumeric(V))||(~isequal(size(L),size(V)))
    error('V must be a matrix of the same size as L.');
end
if (~isnumeric(omega))||(~isreal(omega))||(~isscalar(omega))||...
   (~isfinite(omega))||(omega==0)
    error('omega must be a non-zero finite real scalar.');
end
if (~isnumeric(duration))||(~isreal(duration))||(~isscalar(duration))||...
   (~isfinite(duration))||(duration<=0)
    error('duration must be a positive finite real scalar.');
end
end

