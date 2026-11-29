% Finite-lobe, two-dimensional MAXCRAZED sequence, Fig. 1(c) of
% https://doi.org/10.1063/1.4721637. Syntax:
%
%                fid=imaging(spin_system,@maxcrazed,parameters)
%
% Parameters (in addition to the ddf_sequence sample specification):
%
%    npoints       - [indirect direct] acquisition counts
%    sweep         - [indirect direct] sweep widths in Hz
%    pulse_dur     - rectangular 90-degree X pulse duration (s)
%    grad_dur      - duration of each rectangular gradient lobe (s)
%    enc_grad      - correlation gradient, 1-by-3 in T/m
%    balance_grad  - first of the balanced gradients, 1-by-3 in T/m
%    delay         - row of gaps between the balanced lobes (s)
%    recovery      - matched row of delays from the last lobe to readout (s)
%    max_step      - maximum nonlinear integration substep (s)
%
% Output: complex FID, ordered [indirect time, direct time, delay].
% The first direct point follows recovery. Zero balanced gradients give
% the equal-duration X-CRAZED control.
%
% talos@spindynamics.org

function fid=maxcrazed(spin_system,parameters,H,R,K,G,F)

% Check consistency
grumble(parameters);

% Two X pulses separated by t1 and the first correlation lobe
nt1=parameters.npoints(1);
nt2=parameters.npoints(2);
parameters.rf=zeros(8+nt2,numel(parameters.groups));
parameters.rf([1 4],:)=pi/(2*parameters.pulse_dur);

% Double the correlation lobe and balance the second encoding axis
parameters.gradient=zeros(8+nt2,3);
parameters.gradient([3 5 6 8],:)=[parameters.enc_grad;2*parameters.enc_grad;...
                                  parameters.balance_grad;-parameters.balance_grad];
parameters.acquire=[false(8,1);true(nt2,1)];
fid=zeros(nt1,nt2,numel(parameters.delay));

% Increment the indirect evolution time for each gap
for n=1:numel(parameters.delay)

    for k=1:nt1

        % The first acquired point is at the end of recovery
        parameters.duration=[parameters.pulse_dur;(k-1)/parameters.sweep(1);...
                             parameters.grad_dur;parameters.pulse_dur;...
                             parameters.grad_dur;parameters.grad_dur;...
                             parameters.delay(n);parameters.grad_dur;parameters.recovery(n);...
                             ones(nt2-1,1)/parameters.sweep(2)];
        parameters.steps=max(1,ceil(parameters.duration/parameters.max_step));
        fid(k,:,n)=transpose(ddf_sequence(spin_system,parameters,H,R,K,G,F));

    end

end

end

% Consistency enforcement
function grumble(parameters)
if ~isequal(size(parameters.npoints),[1 2])||~isnumeric(parameters.npoints)||...
   ~isreal(parameters.npoints)||any(~isfinite(parameters.npoints))||...
   any(parameters.npoints<1)||any(mod(parameters.npoints,1))
    error('npoints must contain two positive integer acquisition counts.');
end
if ~isequal(size(parameters.sweep),[1 2])||~isnumeric(parameters.sweep)||...
   ~isreal(parameters.sweep)||any(~isfinite(parameters.sweep))||any(parameters.sweep<=0)
    error('sweep must contain two finite positive bandwidths in Hz.');
end
for value={parameters.pulse_dur,parameters.grad_dur,parameters.max_step}
    if ~isnumeric(value{1})||~isreal(value{1})||~isscalar(value{1})||...
       ~isfinite(value{1})||(value{1}<=0)
        error('pulse_dur, grad_dur, and max_step must be finite positive times.');
    end
end
for value={parameters.enc_grad,parameters.balance_grad}
    if ~isnumeric(value{1})||~isequal(size(value{1}),[1 3])||...
       ~isreal(value{1})||any(~isfinite(value{1}))
        error('enc_grad and balance_grad must be real finite Cartesian gradient rows.');
    end
end
if ~isequal(size(parameters.delay),size(parameters.recovery))||isempty(parameters.delay)
    error('delay and recovery must specify matching non-empty timing series.');
end
for value={parameters.delay,parameters.recovery}
    if ~isnumeric(value{1})||~isrow(value{1})||~isreal(value{1})||...
       any(~isfinite(value{1}))||any(value{1}<0)
        error('delay and recovery must be rows of finite nonnegative times.');
    end
end
end


