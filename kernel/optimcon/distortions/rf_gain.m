% Applies a complex, time-dependent RF gain to each transverse channel.
% This can represent a measured or calculated amplitude and phase map
% along a sample trajectory, including magic angle spinning. Syntax:
%
%                       [w,J]=rf_gain(w,gain)
%
% Parameters:
%
%   w     - real RF amplitudes, one time point per column, with rows
%           arranged as X,Y pairs in rad/s on successive channels
%
%   gain  - dimensionless complex gain, one row per X,Y channel pair
%           and one column per time point; w_x+1i*w_y is multiplied
%           by the corresponding gain
%
% Outputs:
%
%   w     - distorted waveform in the same units and layout
%
%   J     - sparse Jacobian with respect to w(:) before distortion
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=rf_gain.m>

function [w,J]=rf_gain(w,gain)

% Check consistency
grumble(w,gain);

% Apply amplitude scaling and quadrature mixing
field=gain.*complex(w(1:2:end,:),w(2:2:end,:));
w(1:2:end,:)=real(field);
w(2:2:end,:)=imag(field);

% Assemble the real two-by-two gain blocks in column-major order
if nargout>1

    % Place the independent rotations and dilations along the diagonal
    x=(1:2:numel(w)).';
    a=real(gain(:));
    b=imag(gain(:));
    J=sparse([x;x;x+1;x+1],[x;x+1;x;x+1],[a;-b;b;a],numel(w),numel(w));

end

end

% Consistency enforcement
function grumble(w,gain)
if (~isfloat(w))||(~isreal(w))||(~ismatrix(w))||isempty(w)||...
   (mod(size(w,1),2)~=0)||any(~isfinite(w),'all')
    error('w must be a finite real matrix with one X,Y row pair per channel.');
end
if (~isfloat(gain))||(~isequal(size(gain),[size(w,1)/2 size(w,2)]))||...
   any(~isfinite(gain),'all')
    error('gain must be a finite matrix with one row per channel and one column per time point.');
end
end


