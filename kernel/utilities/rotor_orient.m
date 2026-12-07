% Anisotropic part of the Hamiltonian of a crystallite on a spinning
% rotor, at each of the specified rotor phases. This is the spinning
% rotor counterpart of orientation.m function. Syntax:
%
%          H=rotor_orient(Q,rotor_axis,euler_angles,rotor_phases)
%
% Parameters:
%
%   Q             - rotational basis as returned by
%                   hamiltonian.m function
%
%   rotor_axis    - spinning axis direction in the laboratory
%                   frame, a non-zero three-element vector
%
%   euler_angles  - three Euler angles (radians) specifying
%                   the orientation of the crystallite in the
%                   rotor frame at rotor phase zero, relative
%                   to the input orientation
%
%   rotor_phases  - an array of rotor phases, radians
%
% Outputs:
%
%   H    - a cell array of the same size as rotor_phases
%          containing the anisotropic part of the Hamil-
%          tonian at each rotor phase
%
% Note: the crystallite is rotated into its orientation in the rotor
%       frame, then turned around the rotor axis by the rotor phase,
%       and then the rotor is tilted into the laboratory frame. This
%       is the 'rotor' frame convention of rotor_stack.m function.
%
% Note: this function may be used in both Hilbert and Liouville
%       space because the H -> [H, ] adjoint map is linear.
%
% Note: unlike orientation.m, the output is not symmetrised because
%       some assumption sets (for example, se_dnp_h+ and se_dnp_h-
%       in assume.m) yield components that are not Hermitian.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=rotor_orient.m>

function H=rotor_orient(Q,rotor_axis,euler_angles,rotor_phases)

% Check consistency
grumble(Q,rotor_axis,euler_angles,rotor_phases);

% Get rotor axis orientation
[rotor_phi,rotor_theta,~]=cart2sph(rotor_axis(1),...
                                   rotor_axis(2),...
                                   rotor_axis(3));
rotor_theta=pi/2-rotor_theta;

% Rotor tilt and crystallite orientation do not depend on the rotor phase
D_tilt=cell(size(Q)); D_cryst=cell(size(Q));
for r=1:numel(Q)
    D_tilt{r}=wigner(r,rotor_phi,rotor_theta,0);
    D_cryst{r}=wigner(r,euler_angles(1),euler_angles(2),euler_angles(3));
end

% Preallocate the output
H=cell(size(rotor_phases));

% Loop over rotor phases
for n=1:numel(rotor_phases)

    % Get started
    H{n}=sparse(0);

    % Loop over the spherical ranks
    for r=1:numel(Q)

        % Crystallite orientation, rotor rotation, rotor tilt
        D=D_tilt{r}*wigner(r,0,0,rotor_phases(n))*D_cryst{r};

        % Update the Hamiltonian
        for k=1:(2*r+1)
            for m=1:(2*r+1)
                if nnz(Q{r}{k,m})>0
                    H{n}=H{n}+D(k,m)*Q{r}{k,m};
                end
            end
        end

    end

end

end

% Consistency enforcement
function grumble(Q,rotor_axis,euler_angles,rotor_phases)
if ~iscell(Q)
    error('Q parameter must be a cell array.');
end
if (~isnumeric(rotor_axis))||(~isreal(rotor_axis))||...
   (numel(rotor_axis)~=3)||any(~isfinite(rotor_axis))||...
   (norm(rotor_axis(:),2)==0)
    error('rotor_axis must be a non-zero three-element real vector.');
end
if (~isnumeric(euler_angles))||(~isreal(euler_angles))||...
   (numel(euler_angles)~=3)||any(~isfinite(euler_angles))
    error('euler_angles must be a three-element real vector.');
end
if (~isnumeric(rotor_phases))||(~isreal(rotor_phases))||...
   any(~isfinite(rotor_phases),'all')
    error('rotor_phases must be an array of finite real numbers.');
end
end

