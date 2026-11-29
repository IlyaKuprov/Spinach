% Two hard X pulses, each followed by a finite gradient lobe, then a
% build-up interval. Uses the single-species Bloch reduction on an
% isolated sample with reflecting walls. Syntax:
%
%                  signal=crazed_bloch(parameters,positions)
%
% Parameters:
%
%   mask           - logical [X Y Z] grid of occupied voxels
%   spacing        - 1-by-3 voxel widths (m)
%   isotope        - isotope label for the signed gyromagnetic ratio
%   magnetisation  - equilibrium magnetisation density (A/m)
%   diff           - isotropic diffusivity (m^2/s)
%   r1, r2         - longitudinal and transverse relaxation rates (1/s)
%   gradient_areas - signed areas of the two gradient lobes (T s/m)
%   duration       - 1-by-3 lobe and build-up durations (s)
%   steps          - 1-by-3 integration substep counts
%   positions      - projected voxel centres (m), one column per shot
%
% Output: Mx-i*My (A/m) at each voxel after each shot, in input order.
%
% talos@spindynamics.org

function signal=crazed_bloch(parameters,positions)

% Check consistency
grumble(parameters,positions);

% Prepare isolated magnetostatics and reflecting face diffusion once
npts=size(parameters.mask,1:3);
symbol=ddf_bounded(npts,parameters.spacing);
rate=parameters.diff*voxel_laplacian(parameters.mask,parameters.spacing,'reflecting');
gamma=spin(parameters.isotope);
equilibrium=parameters.magnetisation*parameters.mask(:);
rhs=@(m)gamma*cross(m,ddf_cartesian(m,npts,symbol),2)+rate*m+...
        [-parameters.r2*m(:,1) -parameters.r2*m(:,2) parameters.r1*(equilibrium-m(:,3))];

% Start each shot from the same longitudinal preparation
signal=zeros(size(positions));
for n=1:size(positions,2)

    % Apply the two 90-degree X rotations before their gradient lobes
    magn=[zeros(numel(equilibrium),2) equilibrium];
    for k=1:3

        % Prepare the exact gradient half-step or free evolution
        phase=1;
        if k<=2

            magn(:,2:3)=[-magn(:,3) magn(:,2)];
            phase=exp(-1i*gamma*parameters.gradient_areas(k)*positions(:,n)/(2*parameters.steps(k)));

        end
        dt=parameters.duration(k)/parameters.steps(k);

        % Split the exact rotation around the midpoint Bloch step
        for j=1:parameters.steps(k)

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
function grumble(parameters,positions)
if ~isa(positions,'double')||~isreal(positions)||~ismatrix(positions)||isempty(positions)||...
   (size(positions,1)~=numel(parameters.mask))||any(~isfinite(positions),'all')
    error('positions must give a real finite coordinate for each voxel and shot.');
end
for value={parameters.magnetisation,parameters.diff,parameters.r1,parameters.r2}
    if ~isnumeric(value{1})||~isreal(value{1})||~isscalar(value{1})||...
       ~isfinite(value{1})||(value{1}<0)
        error('magnetisation density, diffusivity, and relaxation rates must be finite and nonnegative.');
    end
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


