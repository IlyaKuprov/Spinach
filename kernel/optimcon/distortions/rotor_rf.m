% Applies sampled complex RF gains to interleaved X/Y control
% rows. Syntax:
%
%                    [w,J]=rotor_rf(w,gain)
%
% Parameters:
%
%    w     - non-empty real [2*nchannels x nticks] waveform of
%            finite floating-point RF amplitudes (rad/s)
%
%    gain  - finite complex [nchannels x nticks] array of
%            dimensionless floating-point gains
%
% Outputs:
%
%    w     - modulated waveform with the original dimensions and units
%
%    J     - sparse real Jacobian acting on the input w(:)
%            in column-major order
%
% Talos <talos@spindynamics.org>
%
% <https://spindynamics.org/wiki/index.php?title=rotor_rf.m>

function [w,J]=rotor_rf(w,gain)

% Check consistency
grumble(w,gain);

% Multiply each complex quadrature pair by its sampled gain
rf=gain.*complex(w(1:2:end,:),w(2:2:end,:));
w(1:2:end,:)=real(rf);
w(2:2:end,:)=imag(rf);

% Assemble one real two-by-two block per complex sample
if nargout>1

    % Use consecutive vector indices for each quadrature pair
    x_idx=(1:2:numel(w)).';
    y_idx=x_idx+1;

    % Extract each gain component only once at Jacobian precision
    gain_real=double(real(gain(:)));
    gain_imag=double(imag(gain(:)));

    % Place the real and imaginary gain components in the Jacobian
    J=sparse([x_idx;y_idx;y_idx;x_idx],[x_idx;y_idx;x_idx;y_idx],...
             [gain_real;gain_real;gain_imag;-gain_imag],numel(w),numel(w));

end

end

% Consistency enforcement
function grumble(w,gain)
if ~isfloat(w)||~ismatrix(w)||isempty(w)||~isreal(w)||any(~isfinite(w),'all')
    error('w must be a nonempty finite real floating-point matrix.');
end
if ~isfloat(gain)||~isequal(2*size(gain,1),size(w,1))||...
   ~isequal(size(gain,2),size(w,2))||~ismatrix(gain)||any(~isfinite(gain),'all')
    error('gain must contain one finite complex gain per quadrature pair and tick.');
end
end

