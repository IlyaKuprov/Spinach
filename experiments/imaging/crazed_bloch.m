% Two hard X pulses, each followed by a finite gradient lobe, then a
% build-up interval. Uses the single-species Bloch reduction on an
% isolated sample with reflecting walls. Syntax:
%
%                  signal=crazed_bloch(spin_system,parameters)
%
% The constructed single-spin system supplies its gyromagnetic ratio,
% inter.magnetisation (A/m), and scalar t1_t2 relaxation rates (1/s).
% Parameters:
%
%   mask           - logical [X Y Z] grid of occupied voxels
%   spacing        - 1-by-3 voxel widths (m)
%   diff           - isotropic diffusivity (m^2/s)
%   gradient_areas - signed areas of the two gradient lobes (T s/m)
%   duration       - 1-by-3 lobe and build-up durations (s)
%   steps          - 1-by-3 integration substep counts
%   positions      - projected voxel centres (m), one column per shot
%
% Output: Mx-i*My (A/m) at each voxel after each shot, in input order.
%
% talos@spindynamics.org
%
% <https://spindynamics.org/wiki/index.php?title=crazed_bloch.m>

function signal=crazed_bloch(spin_system,parameters)

% Check consistency
grumble(spin_system,parameters);

% Prepare isolated magnetostatics and reflecting face diffusion once
npts=size(parameters.mask,1:3);
symbol=ddf_bounded(npts,parameters.spacing);
rate=parameters.diff*voxel_laplacian(parameters.mask,parameters.spacing,'reflecting');
gamma=spin_system.inter.gammas(1);
r1=spin_system.rlx.r1_rates{1};
r2=spin_system.rlx.r2_rates{1};
equilibrium=spin_system.inter.magnetisation*parameters.mask(:);
rhs=@(m)gamma*cross(m,ddf_cartesian(m,npts,symbol),2)+rate*m+...
        [-r2*m(:,1) -r2*m(:,2) r1*(equilibrium-m(:,3))];

% Start each shot from the same longitudinal preparation
signal=zeros(size(parameters.positions));
for n=1:size(parameters.positions,2)

    % Apply the two 90-degree X rotations before their gradient lobes
    magn=[zeros(numel(equilibrium),2) equilibrium];
    for k=1:3

        % Prepare the exact gradient half-step or free evolution
        phase=1;
        if k<=2
            magn(:,2:3)=[-magn(:,3) magn(:,2)];
            phase=exp(-1i*gamma*parameters.gradient_areas(k)*parameters.positions(:,n)/(2*parameters.steps(k)));
        end
        dt=parameters.duration(k)/parameters.steps(k);

        % Split the exact rotation around the midpoint Bloch step
        for j=1:parameters.steps(k)

            % Bracket the Bloch update with equal gradient rotations
            transverse=(magn(:,1)+1i*magn(:,2)).*phase;
            magn(:,1:2)=[real(transverse) imag(transverse)];
            magn=magn+dt*rhs(magn+(dt/2)*rhs(magn));
            transverse=(magn(:,1)+1i*magn(:,2)).*phase;
            magn(:,1:2)=[real(transverse) imag(transverse)];

        end

    end
    signal(:,n)=magn(:,1)-1i*magn(:,2);

end

end

% Consistency enforcement
function grumble(spin_system,parameters)
if (spin_system.comp.nspins~=1)||(spin_system.comp.mults(1)~=2)||~isfield(spin_system.inter,'magnetisation')
    error('the Bloch reduction requires one spin-half site with inter.magnetisation.');
end
if ~isequal(spin_system.rlx.theories,{'t1_t2'})||~isnumeric(spin_system.rlx.r1_rates{1})||...
   ~isscalar(spin_system.rlx.r1_rates{1})||~isnumeric(spin_system.rlx.r2_rates{1})||...
   ~isscalar(spin_system.rlx.r2_rates{1})
    error('the Bloch reduction requires scalar t1_t2 rates for the water resonance.');
end
if ~isa(parameters.positions,'double')||~isreal(parameters.positions)||~ismatrix(parameters.positions)||...
   isempty(parameters.positions)||(size(parameters.positions,1)~=numel(parameters.mask))||...
   any(~isfinite(parameters.positions),'all')
    error('positions must give a real finite coordinate for each voxel and shot.');
end
if ~isnumeric(parameters.diff)||~isreal(parameters.diff)||~isscalar(parameters.diff)||...
   ~isfinite(parameters.diff)||(parameters.diff<0)
    error('diff must be a finite nonnegative diffusivity in square metres per second.');
end
if ~isnumeric(parameters.gradient_areas)||~isreal(parameters.gradient_areas)||...
   ~isequal(size(parameters.gradient_areas),[1 2])||any(~isfinite(parameters.gradient_areas))
    error('gradient_areas must contain two finite real lobe areas.');
end
if ~isnumeric(parameters.duration)||~isreal(parameters.duration)||...
   ~isequal(size(parameters.duration),[1 3])||any(~isfinite(parameters.duration))||any(parameters.duration<=0)
    error('duration must contain three positive finite times.');
end
if ~isnumeric(parameters.steps)||~isreal(parameters.steps)||~isequal(size(parameters.steps),[1 3])||...
   any(~isfinite(parameters.steps))||any(mod(parameters.steps,1))||any(parameters.steps<1)
    error('steps must contain three positive integer substep counts.');
end
end

