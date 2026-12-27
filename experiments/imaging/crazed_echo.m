% Four-transient refocused CRAZED echo, Fig. 1(b) of
% https://doi.org/10.1063/1.3116107. Syntax:
%
%               shots=imaging(spin_system,@crazed_echo,parameters)
%
% Parameters: in addition to the ddf_sequence sample specification
%
%   echo_times - column of echo build-up times (s)
%   t1         - first evolution time (s)
%   grad_dur   - correlation lobe duration (s); second lobe lasts twice as long
%   enc_grad   - Cartesian gradient amplitude, 1-by-3 in T/m
%   pulse_dur  - duration of each rectangular RF pulse (s)
%   max_step   - maximum nonlinear integration step (s)
%
% Output: one row per echo, one complex column per excitation phase
% (X, Y, -X, -Y). Combine the four complete shots with [1 -1 1 -1]/4.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=crazed_echo.m>

function shots=crazed_echo(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(parameters);

% Keep the mixing and refocusing phases fixed at -Y and X
pulse=parameters.pulse_dur;
delta=parameters.grad_dur;
t1=parameters.t1;
parameters.rf=zeros(8,spin_system.comp.nspins);
parameters.rf(4,:)=-1i*pi/(2*pulse);
parameters.rf(7,:)=pi/pulse;
parameters.gradient=zeros(8,3);
parameters.gradient([2 5],:)=repmat(parameters.enc_grad,2,1);
parameters.acquire=[false(7,1);true];
shots=zeros(numel(parameters.echo_times),4);

% Centre the refocusing pulse between two equal intervals
for n=1:numel(parameters.echo_times)

    % Include relaxation, diffusion, and feedback during both lobes and all pulses
    free_time=(parameters.echo_times(n)-(2*(delta+t1)+pulse))/2;
    parameters.duration=[pulse;delta;t1-(delta+pulse);pulse;2*delta;...
                         2*t1+free_time;pulse;free_time];
    parameters.steps=max(1,ceil(parameters.duration/parameters.max_step));

    % Advance the first pulse phase by a quarter turn per transient
    for k=1:4
        parameters.rf(1,:)=exp(1i*pi*(k-1)/2)*pi/(2*pulse);
        shots(n,k)=ddf_sequence(spin_system,parameters,H,R,K,G,F);
    end

end

end

% Consistency enforcement
function grumble(parameters)
for value={parameters.t1,parameters.grad_dur,parameters.pulse_dur,parameters.max_step}
    if ~isnumeric(value{1})||~isreal(value{1})||~isscalar(value{1})||...
       ~isfinite(value{1})||(value{1}<=0)
        error('t1, grad_dur, pulse_dur, and max_step must be finite positive times.');
    end
end
if ~isnumeric(parameters.enc_grad)||~isreal(parameters.enc_grad)||...
   ~isequal(size(parameters.enc_grad),[1 3])||any(~isfinite(parameters.enc_grad))
    error('enc_grad must be a finite real Cartesian gradient row in T/m.');
end
if ~isnumeric(parameters.echo_times)||~isreal(parameters.echo_times)||...
   ~iscolumn(parameters.echo_times)||isempty(parameters.echo_times)||any(~isfinite(parameters.echo_times))
    error('echo_times must be a non-empty column of finite echo times.');
end
if (parameters.t1<parameters.grad_dur+parameters.pulse_dur)||...
   any(parameters.echo_times<2*(parameters.grad_dur+parameters.t1)+parameters.pulse_dur)
    error('RF pulses and gradient lobes do not fit into the specified delays.');
end
end

