% Evaluate GRAPE with repeated, tied blocks of Cartesian controls. Syntax:
%
%   [traj_data,fidelity,grad,hess]=grape_repeat(waveform,spin_system)
%
% Parameters:
%
%   waveform     - real normalised Cartesian sample matrix, with one
%                  row per control and one column per block sample
%
%   spin_system  - full-duration control problem initialised by optimcon
%
% Outputs:
%
%   traj_data    - full-duration trajectory data
%
%   fidelity     - row vector with physical fidelity followed by penalties
%
%   grad         - gradient in the shape of waveform, one page per term
%
%   hess         - numel(waveform)-square Hessian, one page per term, in
%                  the column-major order of waveform
%
% Note: request two, three, or four outputs. Hessians have the same
%       limits as in grape_xy.
%
% Note: the block length must divide the full sample count. The full
%       timing grid, power scaling, and penalties are unchanged. Use
%       explicit Cartesian samples without a waveform basis or freeze
%       mask; independent freezes cannot generally be tied across repeats.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=grape_repeat.m>

function [traj_data,fidelity,grad,hess]=grape_repeat(waveform,spin_system)

% Check consistency
grumble(waveform,spin_system,nargout);

% Count controls, samples per block, and repetitions
[nctrls,nsamples]=size(waveform);
nreps=spin_system.control.pulse_ntpts/nsamples;

% Expand the tied controls without changing the timing grid
expanded=repmat(waveform,1,nreps);

% Evaluate the full waveform with the requested derivative order
switch nargout
    case 2
        [traj_data,fidelity]=grape_xy(expanded,spin_system);
    case 3
        [traj_data,fidelity,grad]=grape_xy(expanded,spin_system);
    otherwise
        [traj_data,fidelity,grad,hess]=grape_xy(expanded,spin_system);
end

% Sum each full-time gradient over the tied copies along a separate repeat axis
if nargout>=3
    grad=reshape(grad,nctrls,nsamples,nreps,[]);
    grad=reshape(sum(grad,3),nctrls,nsamples,[]);
end

% Contract both axes of each full-time Hessian
if nargout==4

    % Construct the sparse replication map
    nvars=numel(waveform);
    map=repmat(speye(nvars),nreps,1);

    % Preallocate the Hessians in block coordinates
    pulled=zeros(nvars,nvars,size(hess,3));

    % Apply the chain rule to both Hessian indices of each objective term
    for n=1:size(hess,3)
        pulled(:,:,n)=map'*hess(:,:,n)*map;
    end

    % Return the short Hessian
    hess=pulled;

end

end

% Consistency enforcement
function grumble(waveform,spin_system,n_outputs)
if n_outputs<2
    error('request at least trajectory and fidelity outputs.');
end
if (~isfield(spin_system,'control'))||(~isscalar(spin_system))
    error('call optimcon on the full control problem first.');
end
if ~isnumeric(waveform)||~isreal(waveform)||~ismatrix(waveform)||...
   isempty(waveform)||any(~isfinite(waveform),'all')||...
   size(waveform,1)~=spin_system.control.ncontrols
    error('waveform must contain finite real samples, one row per control.');
end
if mod(spin_system.control.pulse_ntpts,size(waveform,2))~=0
    error('the block length must divide the full waveform length.');
end
if ~isempty(spin_system.control.basis)||~isempty(spin_system.control.freeze)
    error('tied repetition requires explicit samples without a freeze mask.');
end
end

